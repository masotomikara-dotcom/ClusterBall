#include "commands.hpp"
#include "include/cal/calculator.hpp"
#include "include/core/dynamics.hpp"
#include "include/core/simulation_session.hpp"
#include "include/initialization/velocity_initializer.hpp"
#include "include/random/random_engine.hpp"
#include "runtime.hpp"
#include "state_store.hpp"
#include "include/thermodynamics/temperature.hpp"
#include <CLI/CLI.hpp>
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <string>
#include <sys/file.h>
#include <fcntl.h>
#include <unistd.h>
#include <vector>
#include <charconv>

namespace cb::cli {
namespace {
constexpr double LJ_EPSILON = 0.5;
constexpr double LJ_SIGMA = 3.0;
constexpr double LJ_CUTOFF = 8.0;
constexpr double LJ_SKIN = 1.0;
volatile std::sig_atomic_t interrupted = 0;

void handleSignal(int) {
    interrupted = 1;
}
bool parseIdRange(const std::string& value, std::uint64_t& first, std::uint64_t& last) {
    const std::size_t separator = value.find(':');
    if (separator == std::string::npos || separator == 0 || separator + 1 >= value.size()) return false;
    if (value.find(':', separator + 1) != std::string::npos) return false;
    const char* begin = value.data();
    const char* middle = begin + separator;
    const char* end = begin + value.size();
    const auto a = std::from_chars(begin, middle, first);
    const auto b = std::from_chars(middle + 1, end, last);
    return a.ec == std::errc{} && a.ptr == middle &&
           b.ec == std::errc{} && b.ptr == end &&
           first > 0 && first <= last;
}
class StateLock {
public:
    explicit StateLock(const std::filesystem::path& path) {
        fd_ = ::open(path.c_str(), O_CREAT | O_RDWR, 0600);
        if (fd_ < 0) {
            error_ = errno;
            return;
        }
        if (::flock(fd_, LOCK_EX | LOCK_NB) == 0) {
            acquired_ = true;
            return;
        }
        error_ = errno;
    }
    ~StateLock() {
        if (acquired_) ::flock(fd_, LOCK_UN);
        if (fd_ >= 0) ::close(fd_);
    }
    bool acquired() const noexcept {
        return acquired_;
    }
    bool busy() const noexcept {
        return error_ == EWOULDBLOCK || error_ == EAGAIN;
    }
    int error() const noexcept {
        return error_;
    }
private:
    int fd_ = -1;
    int error_ = 0;
    bool acquired_ = false;
};
std::filesystem::path defaultStatePath() {
    const char* overridePath = std::getenv("CLUSTERBALL_STATE_FILE");
    if (overridePath && *overridePath) return overridePath;
    const char* home = std::getenv("HOME");
    return std::filesystem::path(home && *home ? home : ".") / ".clusterball" / "state.bin";
}
bool prepareStore(const StateStore& store) {
    std::string error;
    if (store.prepare(error)) return true;
    std::fprintf(stderr, "%s\n", error.c_str());
    return false;
}
bool loadState(const StateStore& store, PersistedState& state) {
    std::string error;
    if (store.load(state, error)) return true;
    std::fprintf(stderr, "%s\n", error.c_str());
    return false;
}
bool saveState(const StateStore& store, const PersistedState& state) {
    std::string error;
    if (store.save(state, error)) return true;
    std::fprintf(stderr, "%s\n", error.c_str());
    return false;
}
bool acquireMutationLock(const StateStore& store, StateLock& lock) {
    if (lock.acquired()) return true;
    if (lock.busy()) {
        std::fprintf(stderr, "Simulation is running; pause or stop it before changing the system.\n");
    } else {
        std::fprintf(stderr, "Cannot lock state file (errno=%d).\n", lock.error());
    }
    return false;
}
Calculator makeCalculator() {
    return Calculator(LJ_EPSILON, LJ_SIGMA, LJ_CUTOFF, LJ_SKIN);
}
int addAtom(StateStore& store, std::uint16_t Z, std::uint16_t N, double x, double y, double z,
            const std::vector<double>& velocity, double charge, const std::vector<int>& dipole) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (!acquireMutationLock(store, lock)) return 1;
    PersistedState state;
    if (!loadState(store, state)) return 1;
    Calculator calculator = makeCalculator();
    Dynamics dynamics(calculator);
    SimulationSession session(state.system, dynamics);
    const std::uint64_t sequence = session.queueAddAtom(
        Z, N, Vec3{x, y, z},
        velocity.empty() ? Vec3{} : Vec3{velocity[0], velocity[1], velocity[2]},
        charge);
    double pe = std::numeric_limits<double>::quiet_NaN();
    double ke = std::numeric_limits<double>::quiet_NaN();
    if (!session.processPendingCommands(&pe, &ke)) {
        std::fprintf(stderr, "Could not process add command.\n");
        return 1;
    }
    const auto& results = session.getLastCommandResults();
    if (results.empty() || results.back().sequence != sequence || results.back().status != CommandStatus::Applied) {
        std::fprintf(stderr, "Atom add rejected. Check the isotope (Z, N), position and charge.\n");
        return 1;
    }
    const std::uint64_t atomId = results.back().atomId;
    if (!dipole.empty()) {
        AtomData& atoms = state.system.data();
        const auto found = std::find(atoms.id.begin(), atoms.id.end(), atomId);
        if (found == atoms.id.end()) {
            std::fprintf(stderr, "Added atom could not be located.\n");
            return 1;
        }
        const std::size_t index = static_cast<std::size_t>(found - atoms.id.begin());
        atoms.dipX[index] = static_cast<std::int16_t>(dipole[0]);
        atoms.dipY[index] = static_cast<std::int16_t>(dipole[1]);
        atoms.dipZ[index] = static_cast<std::int16_t>(dipole[2]);
    }
    if (state.initialized && !session.retrySynchronization(&pe, &ke)) {
        saveState(store, state);
        std::fprintf(stderr, "Atom was added, but the system could not be synchronized. Remove or correct the conflicting atom, then run retry.\n");
        return 1;
    }
    if (!saveState(store, state)) return 1;
    std::printf("Atom added: id=%llu, Z=%u, N=%u.\n",
                static_cast<unsigned long long>(atomId),
                static_cast<unsigned int>(Z),
                static_cast<unsigned int>(N));
    return 0;
}
int removeAtom(StateStore& store, std::uint64_t firstId, std::uint64_t lastId) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (!acquireMutationLock(store, lock)) return 1;
    PersistedState state;
    if (!loadState(store, state)) return 1;
    const auto atomIds = state.system.data().id;
    std::vector<std::uint64_t> ids;
    for (const std::uint64_t id : atomIds) {
        if (id >= firstId && id <= lastId) ids.push_back(id);
    }
    if (ids.empty()) {
        std::printf("No atoms found in this Id range %llu:%llu.\n",
        static_cast<unsigned long long> (firstId),
        static_cast<unsigned long long> (lastId));
        return 1;
    }
    Calculator calculator = makeCalculator();
    Dynamics dynamics(calculator);
    SimulationSession session(state.system, dynamics);
    for (const std::uint64_t id : ids) session.queueRemoveAtom(id);
    double pe = std::numeric_limits<double>::quiet_NaN();
    double ke = std::numeric_limits<double>::quiet_NaN();
    if (!session.processPendingCommands(&pe, &ke)) {
        std::fprintf(stderr, "Could not process remove command.\n");
        return 1;
    }
    const auto& results = session.getLastCommandResults();
    if (results.size() != ids.size()) {
        std::fprintf(stderr, "Remove command result count mismatch.\n");
        return 1;
    }
    for (const auto& result : results) {
        if (result.status != CommandStatus::Applied) {
            std::fprintf(stderr, "Remove Id: %llu failed\n", static_cast<unsigned long long>(result.atomId));
            return 1;
        }
    }
    if (state.initialized && !session.retrySynchronization(&pe, &ke)) {
        std::fprintf(stderr, "Atoms removed but synchronization failed, try retry after correcting the remaining system");
        return 1;
        }
        if (saveState(store, state)) return 1;
        const std::uint64_t total = lastId - firstId + 1;
        std::printf("Removed: %zu atoms | missing Ids: %llu\n", ids.size(),
        static_cast<unsigned long long>(total - ids.size()));
        return 0;
}
int initializeSystem(StateStore& store, double temperature, std::uint64_t seed) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (!acquireMutationLock(store, lock)) return 1;
    PersistedState state;
    if (!loadState(store, state)) return 1;
    if (state.initialized) {
        std::fprintf(stderr, "System is already initialized.\n");
        return 1;
    }
    RandomEngine random;
    random.seed(seed);
    if (!initializeVelocities(state.system, temperature, random)) {
        std::fprintf(stderr, "Velocity initialization failed. T > 0 requires at least two atoms; all masses must be finite and positive.\n");
        return 1;
    }
    Calculator calculator = makeCalculator();
    Dynamics dynamics(calculator);
    SimulationSession session(state.system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    if (!session.initialize(&pe, &ke)) {
        std::fprintf(stderr, "Dynamics initialization failed. Check atom geometry and overlap.\n");
        return 1;
    }
    state.initialized = true;
    state.seed = seed;
    if (!saveState(store, state)) return 1;
    std::printf("Initialized at T=%.6f K | PE=%.6f kJ/mol | KE=%.6f kJ/mol | seed=%llu.\n",
                calculateTemperature(state.system, ke), pe, ke,
                static_cast<unsigned long long>(seed));
    return 0;
}
int startSimulation(StateStore& store, double dt) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (!lock.acquired()) {
        if (lock.busy()) {
            std::fprintf(stderr, "Simulation is already running.\n");
        } else {
            std::fprintf(stderr, "Cannot lock state file (errno=%d).\n", lock.error());
        }
        return 1;
    }
    PersistedState state;
    if (!loadState(store, state)) return 1;
    if (!state.initialized) {
        std::fprintf(stderr, "Initialize the system first: clusterball init --temperature K.\n");
        return 1;
    }
    Calculator calculator = makeCalculator();
    Dynamics dynamics(calculator);
    SimulationSession session(state.system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    if (!session.initialize(&pe, &ke)) {
        std::fprintf(stderr, "Dynamics initialization failed. Check the persisted system state.\n");
        return 1;
    }
    std::string error;
    if (!store.clearControl(error)) {
        std::fprintf(stderr, "%s\n", error.c_str());
        return 1;
    }
    interrupted = 0;
    std::signal(SIGINT, handleSignal);
    std::signal(SIGTERM, handleSignal);
    session.start();
    std::uint64_t pollCount = 0;
    char control = 0;
    bool checkpointFailed = false;
    std::string checkpointError;
    const RuntimeResult result = runContinuous(
        session, dt,
        [&]() {
            if (interrupted || checkpointFailed) return true;
            ++pollCount;
            if ((pollCount & 255ULL) != 0) return false;
            return store.consumeControl(control);
        },
        [&](double, double) {
            if (!store.save(state, checkpointError)) checkpointFailed = true;
            }, 
            10000, [&] (std::uint64_t steps, double pe, double ke) {
                const auto& atoms = state.system.data();
                const std::size_t shown = state.system.size() < 12 ? state.system.size() : 12;
                using namespace std;
                printf("\033[2J\033[H");
                printf("ClusterBall – Molecular Dynamics\n");
                printf("State: Running\n");
                printf("Steps: %llu\n ", static_cast<unsigned long long>(steps));
                printf("Simulation time: %.6f ps \n", steps * dt);
                printf("Atoms: %zu\n", state.system.size());
                printf("PE: %.8f kJ/mol\n", pe);
                printf("KE: %.8f kJ/mol\n", ke);
                printf("Temperature: %.8f K\n", calculateTemperature(state.system, ke));
                printf("Ctrl + C to interrupt\n");
                printf("%-4s %3s %3s | %6s %6s %6s | %6s %6s %6s\n", "Id", "Z", "N", "x", "y", "z", "vx", "vy", "vz");
                for (std::size_t i = 0; i < shown; ++i) {
                    printf("%02llu %3u %3u | %6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f\n", //6f is long, so change if you want
                    static_cast<unsigned long long>(atoms.id[i]),
                    static_cast<unsigned>(atoms.Z[i]),
                    static_cast<unsigned>(atoms.N[i]),
                    atoms.posX[i], atoms.posY[i], atoms.posZ[i],
                    atoms.velX[i], atoms.velY[i], atoms.velZ[i]);
                }
                if (shown < state.system.size()) {
                    printf("... %zu more atoms\n", state.system.size() - shown);
                }
                printf("Ctrl + C to interrupt\n");
                fflush(stdout);
        });
    session.pause();
    const bool saved = saveState(store, state);
    if (checkpointFailed) {
        std::fprintf(stderr, "Checkpoint failed: %s\n", checkpointError.c_str());
    }
    if (!saved) return 1;
    if (result.failed || checkpointFailed) {
        std::fprintf(stderr, "Simulation paused after an integration or storage failure at %llu completed steps.\n",
                     static_cast<unsigned long long>(result.steps));
        return 1;
    }
    if (control == 'S') {
        std::printf("Simulation stopped after %llu steps.\n", static_cast<unsigned long long>(result.steps));
    } else if (control == 'P') {
        std::printf("Simulation paused after %llu steps.\n", static_cast<unsigned long long>(result.steps));
    } else {
        std::printf("Simulation interrupted after %llu steps.\n", static_cast<unsigned long long>(result.steps));
    }
    return 0;
}
int requestPause(StateStore& store, char command) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (lock.acquired()) {
        std::fprintf(stderr, "Simulation is not running.\n");
        return 1;
    }
    if (!lock.busy()) {
        std::fprintf(stderr, "Cannot inspect simulation lock (errno=%d).\n", lock.error());
        return 1;
    }
    std::string error;
    if (!store.requestControl(command, error)) {
        std::fprintf(stderr, "%s\n", error.c_str());
        return 1;
    }
    std::printf("%s requested.\n", command == 'P' ? "Pause" : "Stop");
    return 0;
}
int stepSimulation(StateStore& store, double dt, std::uint64_t count) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (!acquireMutationLock(store, lock)) return 1;
    PersistedState state;
    if (!loadState(store, state)) return 1;
    if (!state.initialized) {
        std::fprintf(stderr, "Initialize the system before stepping.\n");
        return 1;
    }
    Calculator calculator = makeCalculator();
    Dynamics dynamics(calculator);
    SimulationSession session(state.system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    if (!session.initialize(&pe, &ke)) {
        std::fprintf(stderr, "Dynamics initialization failed.\n");
        return 1;
    }
    session.start();
    std::uint64_t completed = 0;
    for (; completed < count; ++completed) {
        if (!session.advance(dt, &pe, &ke)) break;
    }
    session.pause();
    if (!saveState(store, state)) return 1;
    if (completed != count) {
        std::fprintf(stderr, "Integration failed after %llu of %llu requested steps.\n",
                     static_cast<unsigned long long>(completed),
                     static_cast<unsigned long long>(count));
        return 1;
    }
    std::printf("Advanced %llu steps | PE=%.6f kJ/mol | KE=%.6f kJ/mol.\n",
                static_cast<unsigned long long>(completed), pe, ke);
    return 0;
}
int retrySynchronization(StateStore& store) {
    if (!prepareStore(store)) return 1;
    StateLock lock(store.lockPath());
    if (!acquireMutationLock(store, lock)) return 1;
    PersistedState state;
    if (!loadState(store, state)) return 1;
    if (!state.initialized) {
        std::fprintf(stderr, "System is not initialized. Run clusterball init first.\n");
        return 1;
    }
    Calculator calculator = makeCalculator();
    Dynamics dynamics(calculator);
    SimulationSession session(state.system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    if (!session.retrySynchronization(&pe, &ke)) {
        std::fprintf(stderr, "Synchronization failed. Check positions and overlapping atoms.\n");
        return 1;
    }
    state.initialized = true;
    if (!saveState(store, state)) return 1;
    std::printf("Synchronization restored. PE=%.6f kJ/mol | KE=%.6f kJ/mol.\n", pe, ke);
    return 0;
}
int showState(StateStore& store) {
    if (!prepareStore(store)) return 1;
    PersistedState state;
    if (!loadState(store, state)) return 1;
    std::printf("ClusterBall | Molecular Dynamics\n");
    std::printf("Atoms: %zu | Initialized: %s | Seed: %llu\n",
                state.system.size(),
                state.initialized ? "yes" : "no",
                static_cast<unsigned long long>(state.seed));
    if (state.initialized) {
        Calculator calculator = makeCalculator();
        Dynamics dynamics(calculator);
        SimulationSession session(state.system, dynamics);
        double pe = 0.0;
        double ke = 0.0;
        if (session.initialize(&pe, &ke)) {
            std::printf("PE: %.8f kJ/mol | KE: %.8f kJ/mol | T: %.8f K\n",
                        pe, ke, calculateTemperature(state.system, ke));
        } else {
            std::printf("Energy: unavailable (synchronization error)\n");
        }
    }
    const AtomData& atoms = state.system.data();
    std::printf("ID       Z    N    Mass[u]       X[A]          Y[A]          Z[A]          Vx            Vy            Vz            Charge\n");
    for (std::size_t i = 0; i < state.system.size(); ++i) {
        std::printf("%-4llu %4u %4u %11.6f %13.6f %13.6f %13.6f %13.6f %13.6f %13.6f %11.6f\n",
                    static_cast<unsigned long long>(atoms.id[i]),
                    static_cast<unsigned int>(atoms.Z[i]),
                    static_cast<unsigned int>(atoms.N[i]),
                    atoms.mass[i],
                    atoms.posX[i], atoms.posY[i], atoms.posZ[i],
                    atoms.velX[i], atoms.velY[i], atoms.velZ[i],
                    atoms.charge[i]);
    }
    return 0;
}
}

int run(int argc, char** argv) {
    StateStore store(defaultStatePath());
    CLI::App app{"ClusterBall molecular dynamics command line"};
    app.require_subcommand(1);
    auto add = app.add_subcommand("add", "Add an atom to the persisted system");
    std::uint16_t Z = 1;
    std::uint16_t N = 0;
    double x = 0.0, y = 0.0, z = 0.0;
    std::vector<double> velocity;
    std::vector<int> dipole;
    double charge = 0.0;
    add->add_option("Z", Z, "Atomic number")->required()->check(CLI::Range(1, 118));
    add->add_option("N", N, "Neutron number")->required()->check(CLI::Range(0, 255));
    add->add_option("x", x, "X position in Angstrom")->required();
    add->add_option("y", y, "Y position in Angstrom")->required();
    add->add_option("z", z, "Z position in Angstrom")->required();
    add->add_option("--velocity", velocity, "Initial velocity components Vx Vy Vz")->expected(3);
    add->add_option("--charge", charge, "Net atomic charge in e")->default_val(0.0);
    add->add_option("--dipole", dipole, "Dipole displacement components Dx Dy Dz")->expected(3)->check(CLI::Range(-32768, 32767));
    auto remove = app.add_subcommand("remove", "Remove an atom by Id or Id in range");
    std::uint64_t removeId = 0;
    std::string removeRange;
    remove->add_option("id", removeId)->check(CLI::PositiveNumber);
    remove->add_option("--range", removeRange, "Inclusive Id range, e.g. 3:13");
    auto init = app.add_subcommand("init", "Initialize velocities and calculate the initial state");
    double temperature = 0.0;
    std::uint64_t seed = DEFAULT_RANDOM_SEED;
    init->add_option("--temperature", temperature, "Target temperature in kelvin")->required()->check(CLI::NonNegativeNumber);
    init->add_option("--seed", seed, "Random seed")->default_val(DEFAULT_RANDOM_SEED);
    auto start = app.add_subcommand("start", "Run continuous integration until pause, stop or interrupt");
    double startDt = DEFAULT_TIME_STEP_PS;
    start->add_option("dt", startDt, "Integration timestep in picoseconds")->default_val(DEFAULT_TIME_STEP_PS)->check(CLI::PositiveNumber);
    auto pause = app.add_subcommand("pause", "Request the running simulation to pause");
    auto stop = app.add_subcommand("stop", "Request the running simulation to stop");
    auto step = app.add_subcommand("step", "Advance a fixed number of integration steps");
    double stepDt = DEFAULT_TIME_STEP_PS;
    std::uint64_t stepCount = 1;
    step->add_option("dt", stepDt, "Integration timestep in picoseconds")->required()->check(CLI::PositiveNumber);
    step->add_option("count", stepCount, "Number of steps")->default_val(1)->check(CLI::PositiveNumber);
    auto retry = app.add_subcommand("retry", "Retry dynamics synchronization");
    auto status = app.add_subcommand("status", "Show system state and atom data");
    auto show = app.add_subcommand("show", "Show system state and atom data");
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }
    if (*add) return addAtom(store, Z, N, x, y, z, velocity, charge, dipole);
    if (*remove) {
        if ((removeId != 0) == !removeRange.empty()) {
            std::fprintf(stderr, "Choose remove an atom or --range, not both\n");
            return 1;
        }
        std::uint64_t firstId = removeId;
        std::uint64_t lastId = removeId;
        if (!removeRange.empty() && !parseIdRange(removeRange, firstId, lastId)) {
            std::printf("Invalid Id range, existing Ids: \n");
            PersistedState state;
            if (!loadState(store, state)) return 1;
            const auto& atomIds = state.system.data().id;
            for (const auto id : atomIds) {
                std::printf("%llu, ", static_cast<unsigned long long>(id));
            }
            std::printf("\n");
            return 1;
        }
        return removeAtom(store, firstId, lastId);
    }
    if (*init) return initializeSystem(store, temperature, seed);
    if (*start) return startSimulation(store, startDt);
    if (*pause) return requestPause(store, 'P');
    if (*stop) return requestPause(store, 'S');
    if (*step) return stepSimulation(store, stepDt, stepCount);
    if (*retry) return retrySynchronization(store);
    if (*status || *show) return showState(store);
    return 0;
}
}