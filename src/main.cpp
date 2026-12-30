#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <limits>
#include "include/core/simulation_session.hpp"
#include "include/cal/calculator.hpp"

namespace {
constexpr double GAS_R = 0.00831446261815324;
constexpr double KINETIC_FACTOR = 0.005;
constexpr double TWO_PI = 6.28318530717958647692;
constexpr uint64_t DEFAULT_SEED = 0xCB202612ULL;
struct Rng {
    uint64_t state[4]{};
};
struct NormalRng {
    Rng engine;
    bool hasSpare = false;
    double spare = 0.0;
};
uint64_t rotateLeft(uint64_t value, int shift) {
    return (value << shift) | (value >> (64 - shift));
}
uint64_t splitMix64(uint64_t& seed) {
    uint64_t value = (seed += 0x9E3779B97F4A7C15ULL);
    value = (value ^ (value >> 30)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31);
}
void seedRng(Rng& rng, uint64_t seed) {
    for (uint64_t& value : rng.state) value = splitMix64(seed);
}
uint64_t nextRandom(Rng& rng) {
    const uint64_t result = rotateLeft(rng.state[1] * 5ULL, 7) * 9ULL;
    const uint64_t temp = rng.state[1] << 17;
    rng.state[2] ^= rng.state[0];
    rng.state[3] ^= rng.state[1];
    rng.state[1] ^= rng.state[2];
    rng.state[0] ^= rng.state[3];
    rng.state[2] ^= temp;
    rng.state[3] = rotateLeft(rng.state[3], 45);
    return result;
}
double uniformOpen(Rng& rng) {
    return (static_cast<double>(nextRandom(rng) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
double normalSample(NormalRng& rng) {
    if (rng.hasSpare) {
        rng.hasSpare = false;
        return rng.spare;
    }
    const double u1 = uniformOpen(rng.engine);
    const double u2 = uniformOpen(rng.engine);
    const double radius = std::sqrt(-2.0 * std::log(u1));
    const double angle = TWO_PI * u2;
    rng.spare = radius * std::sin(angle);
    rng.hasSpare = true;
    return radius * std::cos(angle);
}
bool parseDouble(const char* text, double& value) {
    if (!text || !*text) return false;
    errno = 0;
    char* end = nullptr;
    const double parsed = std::strtod(text, &end);
    if (errno == ERANGE || end == text || *end != '\0' || !std::isfinite(parsed)) return false;
    value = parsed;
    return true;
}
bool parseUnsigned(const char* text, uint64_t& value) {
    if (!text || !*text || *text == '-') return false;
    errno = 0;
    char* end = nullptr;
    const unsigned long long parsed = std::strtoull(text, &end, 10);
    if (errno == ERANGE || end == text || *end != '\0') return false;
    value = static_cast<uint64_t>(parsed);
    return true;
}
bool parseAtomicNumber(const char* text, uint16_t& value) {
    uint64_t parsed = 0;
    if (!parseUnsigned(text, parsed) || parsed < 1 || parsed > 118) return false;
    value = static_cast<uint16_t>(parsed);
    return true;
}
bool parseNeutronNumber(const char* text, uint16_t& value) {
    uint64_t parsed = 0;
    if (!parseUnsigned(text, parsed) || parsed > 255) return false;
    value = static_cast<uint16_t>(parsed);
    return true;
}
std::size_t tokenize(char* line, char* tokens[], std::size_t capacity) {
    std::size_t count = 0;
    char* save = nullptr;
    char* token = ::strtok_r(line, " \t\r\n", &save);
    while (token) {
        if (count == capacity) return capacity + 1;
        tokens[count++] = token;
        token = ::strtok_r(nullptr, " \t\r\n", &save);
    }
    return count;
}
bool initializeVelocities(cb::System& system, double temperature, Rng& rng) {
    if (!std::isfinite(temperature) || temperature < 0.0) return false;
    const std::size_t n = system.size();
    if (n == 0) return false;
    cb::AtomData& atoms = system.data();
    if (atoms.mass.size() != n || atoms.velX.size() != n || atoms.velY.size() != n || atoms.velZ.size() != n) return false;
    if (temperature == 0.0) {
        for (std::size_t i = 0; i < n; ++i) {
            atoms.velX[i] = 0.0;
            atoms.velY[i] = 0.0;
            atoms.velZ[i] = 0.0;
        }
        return true;
    }
    if (n < 2) return false;
    double totalMass = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.mass[i]) || atoms.mass[i] <= 0.0) return false;
        totalMass += atoms.mass[i];
        if (!std::isfinite(totalMass)) return false;
    }
    NormalRng normal{rng, false, 0.0};
    for (std::size_t i = 0; i < n; ++i) {
        const double sigma = std::sqrt((GAS_R * temperature) / (2.0 * KINETIC_FACTOR * atoms.mass[i]));
        if (!std::isfinite(sigma) || sigma <= 0.0) return false;
        atoms.velX[i] = sigma * normalSample(normal);
        atoms.velY[i] = sigma * normalSample(normal);
        atoms.velZ[i] = sigma * normalSample(normal);
    }
    rng = normal.engine;
    double momentumX = 0.0;
    double momentumY = 0.0;
    double momentumZ = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        momentumX += atoms.mass[i] * atoms.velX[i];
        momentumY += atoms.mass[i] * atoms.velY[i];
        momentumZ += atoms.mass[i] * atoms.velZ[i];
    }
    if (!std::isfinite(momentumX) || !std::isfinite(momentumY) || !std::isfinite(momentumZ)) return false;
    const double centerX = momentumX / totalMass;
    const double centerY = momentumY / totalMass;
    const double centerZ = momentumZ / totalMass;
    double kineticEnergy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        atoms.velX[i] -= centerX;
        atoms.velY[i] -= centerY;
        atoms.velZ[i] -= centerZ;
        const double v2 = atoms.velX[i] * atoms.velX[i] + atoms.velY[i] * atoms.velY[i] + atoms.velZ[i] * atoms.velZ[i];
        kineticEnergy += KINETIC_FACTOR * atoms.mass[i] * v2;
    }
    const double degreesOfFreedom = 3.0 * static_cast<double>(n) - 3.0;
    const double targetEnergy = 0.5 * degreesOfFreedom * GAS_R * temperature;
    if (!std::isfinite(kineticEnergy) || kineticEnergy <= 0.0 || !std::isfinite(targetEnergy) || targetEnergy <= 0.0) return false;
    const double scale = std::sqrt(targetEnergy / kineticEnergy);
    if (!std::isfinite(scale) || scale <= 0.0) return false;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.velX[i] * scale) || !std::isfinite(atoms.velY[i] * scale) || !std::isfinite(atoms.velZ[i] * scale)) return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        atoms.velX[i] *= scale;
        atoms.velY[i] *= scale;
        atoms.velZ[i] *= scale;
    }
    return true;
}
double calculateTemperature(const cb::System& system, double kineticEnergy) {
    const std::size_t n = system.size();
    if (n < 2 || !std::isfinite(kineticEnergy)) return std::numeric_limits<double>::quiet_NaN();
    const double degreesOfFreedom = 3.0 * static_cast<double>(n) - 3.0;
    return 2.0 * kineticEnergy / (degreesOfFreedom * GAS_R);
}
const char* stateName(cb::SessionState state) {
    switch (state) {
        case cb::SessionState::Uninitialized: return "Uninitialized";
        case cb::SessionState::Ready: return "Ready";
        case cb::SessionState::Running: return "Running";
        case cb::SessionState::Paused: return "Paused";
        case cb::SessionState::SynchronizationError: return "SynchronizationError";
    }
    return "Unknown";
}
void setCommandStatus(const cb::SimulationSession& session, char* status, std::size_t capacity) {
    const auto& results = session.getLastCommandResults();
    if (results.empty()) {
        std::snprintf(status, capacity, "No command result.");
        return;
    }
    const cb::CommandResult& result = results.back();
    if (result.status == cb::CommandStatus::Applied && result.type == cb::CommandType::AddAtom) {
        std::snprintf(status, capacity, "Atom added: id=%llu, sequence=%llu.", static_cast<unsigned long long>(result.atomId), static_cast<unsigned long long>(result.sequence));
    } else if (result.status == cb::CommandStatus::Applied) {
        std::snprintf(status, capacity, "Atom removed: id=%llu.", static_cast<unsigned long long>(result.atomId));
    } else if (result.status == cb::CommandStatus::NotFound) {
        std::snprintf(status, capacity, "Remove rejected: atom %llu not found.", static_cast<unsigned long long>(result.atomId));
    } else {
        std::snprintf(status, capacity, "Command rejected: sequence=%llu.", static_cast<unsigned long long>(result.sequence));
    }
}
void render(const cb::System& system, const cb::SimulationSession& session, double potentialEnergy, double kineticEnergy, uint64_t seed, uint64_t selectedId, const char* status) {
    const cb::AtomData& atoms = system.data();
    std::printf("\033[2J\033[H");
    std::printf("ClusterBall | Molecular Dynamics\n");
    std::printf("State: %s | Step: %llu | Atoms: %zu | Pending: %zu\n", stateName(session.getState()), static_cast<unsigned long long>(session.getStepCount()), system.size(), session.pendingCommandCount());
    std::printf("Seed: %llu\n", static_cast<unsigned long long>(seed));
    if (std::isfinite(potentialEnergy)) std::printf("PE: % .8f kJ/mol | ", potentialEnergy);
    else std::printf("PE:       -- kJ/mol | ");
    if (std::isfinite(kineticEnergy)) std::printf("KE: % .8f kJ/mol | ", kineticEnergy);
    else std::printf("KE:       -- kJ/mol | ");
    const double temperature = calculateTemperature(system, kineticEnergy);
    if (std::isfinite(temperature)) std::printf("T: %.4f K\n", temperature);
    else std::printf("T: --\n");
    std::printf("\n");
    std::printf("Sel  ID          Z       N        X(A)          Y(A)          Z(A)          Vx            Vy            Vz\n");
    std::printf("---------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t i = 0; i < system.size(); ++i) {
        std::printf("%c    %-10llu %-5u %-5u %12.6f %13.6f %13.6f %13.6f %13.6f %13.6f %13.6f\n",
            atoms.id[i] == selectedId ? '*' : ' ',
            static_cast<unsigned long long>(atoms.id[i]),
            static_cast<unsigned>(atoms.Z[i]),
            static_cast<unsigned>(atoms.N[i]),
            atoms.mass[i],
            atoms.posX[i], atoms.posY[i], atoms.posZ[i],
            atoms.velX[i], atoms.velY[i], atoms.velZ[i]);
    }
    std::printf("\n");
    std::printf("Commands:\n");
    std::printf(" add Z N x y z [vx vy vz] | remove id | select id | init T\n");
    std::printf(" seed N | start | pause | step dt [count] | retry | show | help | quit\n");
    std::printf("T initializes velocities; no thermostat is active. Use at least 2 atoms for T > 0.\n");
    std::printf("\nStatus: %s\n", status);
}
}
int main() {
    cb::System system;
    cb::Calculator calculator(0.5, 3.0, 8.0, 1.0);
    cb::Dynamics dynamics(calculator);
    cb::SimulationSession session(system, dynamics);
    double potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    double kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    Rng rng{};
    uint64_t seed = DEFAULT_SEED;
    seedRng(rng, seed);
    uint64_t selectedId = 0;
    bool running = true;
    char line[512];
    char status[192] = "Ready. Add atoms, then initialize with a temperature.";
    while (running) {
        render(system, session, potentialEnergy, kineticEnergy, seed, selectedId, status);
        std::printf("\n> ");
        std::fflush(stdout);
        if (!std::fgets(line, sizeof(line), stdin)) break;
        if (!std::strchr(line, '\n') && !std::feof(stdin)) {
            int ch = 0;
            while ((ch = std::getchar()) != '\n' && ch != EOF) {}
            std::snprintf(status, sizeof(status), "Input line too long.");
            continue;
        }
        char* args[10]{};
        const std::size_t argc = tokenize(line, args, 10);
        if (argc == 0) continue;
        if (argc > 10) {
            std::snprintf(status, sizeof(status), "Too many arguments.");
            continue;
        }
        if (std::strcmp(args[0], "quit") == 0) {
            session.pause();
            if (session.pendingCommandCount() > 0) session.processPendingCommands(&potentialEnergy, &kineticEnergy);
            running = false;
        } else if (std::strcmp(args[0], "help") == 0 || std::strcmp(args[0], "show") == 0) {
            std::snprintf(status, sizeof(status), "Commands are listed above.");
        } else if (std::strcmp(args[0], "seed") == 0) {
            uint64_t value = 0;
            if (argc != 2 || !parseUnsigned(args[1], value)) {
                std::snprintf(status, sizeof(status), "Usage: seed N");
            } else if (session.getState() != cb::SessionState::Uninitialized) {
                std::snprintf(status, sizeof(status), "Seed can only be changed before initialization.");
            } else {
                seed = value;
                seedRng(rng, seed);
                std::snprintf(status, sizeof(status), "Random seed set to %llu.", static_cast<unsigned long long>(seed));
            }
        } else if (std::strcmp(args[0], "add") == 0) {
            uint16_t Z = 0;
            uint16_t N = 0;
            double x = 0.0, y = 0.0, z = 0.0;
            cb::Vec3 velocity{};
            bool valid = (argc == 6 || argc == 9) &&
                parseAtomicNumber(args[1], Z) &&
                parseNeutronNumber(args[2], N) &&
                parseDouble(args[3], x) &&
                parseDouble(args[4], y) &&
                parseDouble(args[5], z);
            if (valid && argc == 9) {
                valid = parseDouble(args[6], velocity.x) &&
                    parseDouble(args[7], velocity.y) &&
                    parseDouble(args[8], velocity.z);
            }
            if (!valid) {
                std::snprintf(status, sizeof(status), "Usage: add Z N x y z [vx vy vz]");
            } else {
                const uint64_t sequence = session.queueAddAtom(Z, N, {x, y, z}, velocity);
                if (session.getState() == cb::SessionState::Running) {
                    std::snprintf(status, sizeof(status), "Atom queued: sequence=%llu. It will be applied on the next step.", static_cast<unsigned long long>(sequence));
                } else if (!session.processPendingCommands(&potentialEnergy, &kineticEnergy)) {
                    std::snprintf(status, sizeof(status), "Add queued, but synchronization failed. Use retry.");
                } else {
                    setCommandStatus(session, status, sizeof(status));
                }
            }
        } else if (std::strcmp(args[0], "remove") == 0) {
            uint64_t id = 0;
            if (argc != 2 || !parseUnsigned(args[1], id) || id == 0) {
                std::snprintf(status, sizeof(status), "Usage: remove id");
            } else {
                session.queueRemoveAtom(id);
                if (session.getState() == cb::SessionState::Running) {
                    std::snprintf(status, sizeof(status), "Remove queued. It will be applied on the next step.");
                } else if (!session.processPendingCommands(&potentialEnergy, &kineticEnergy)) {
                    std::snprintf(status, sizeof(status), "Remove queued, but synchronization failed. Use retry.");
                } else {
                    setCommandStatus(session, status, sizeof(status));
                    if (selectedId == id) selectedId = 0;
                }
            }
        } else if (std::strcmp(args[0], "select") == 0) {
            uint64_t id = 0;
            bool found = false;
            if (argc == 2 && parseUnsigned(args[1], id)) {
                const cb::AtomData& atoms = system.data();
                for (std::size_t i = 0; i < system.size(); ++i) {
                    if (atoms.id[i] == id) {
                        found = true;
                        break;
                    }
                }
            }
            if (!found) {
                std::snprintf(status, sizeof(status), "Atom not found. Usage: select id");
            } else {
                selectedId = id;
                std::snprintf(status, sizeof(status), "Selected atom %llu.", static_cast<unsigned long long>(id));
            }
        } else if (std::strcmp(args[0], "init") == 0) {
            double temperature = 0.0;
            if (argc != 2 || !parseDouble(args[1], temperature) || temperature < 0.0) {
                std::snprintf(status, sizeof(status), "Usage: init T, where T >= 0.");
            } else if (session.getState() != cb::SessionState::Uninitialized) {
                std::snprintf(status, sizeof(status), "Session is already initialized.");
            } else if (!session.processPendingCommands(&potentialEnergy, &kineticEnergy)) {
                std::snprintf(status, sizeof(status), "Could not apply pending commands.");
            } else if (system.size() == 0) {
                std::snprintf(status, sizeof(status), "Add at least one atom before initialization.");
            } else if (!initializeVelocities(system, temperature, rng)) {
                std::snprintf(status, sizeof(status), "Velocity initialization failed. T > 0 requires at least 2 atoms.");
            } else if (!session.initialize(&potentialEnergy, &kineticEnergy)) {
                std::snprintf(status, sizeof(status), "Dynamics initialization failed. Check geometry, then use retry if appropriate.");
            } else {
                std::snprintf(status, sizeof(status), "Initialized at %.4f K. PE=%.8f, KE=%.8f kJ/mol.", temperature, potentialEnergy, kineticEnergy);
            }
        } else if (std::strcmp(args[0], "start") == 0) {
            if (argc != 1) {
                std::snprintf(status, sizeof(status), "Usage: start");
            } else {
                session.start();
                std::snprintf(status, sizeof(status), session.getState() == cb::SessionState::Running ? "Simulation started." : "Cannot start from the current state.");
            }
        } else if (std::strcmp(args[0], "pause") == 0 || std::strcmp(args[0], "stop") == 0) {
            session.pause();
            if (session.pendingCommandCount() > 0) {
                if (!session.processPendingCommands(&potentialEnergy, &kineticEnergy)) {
                    std::snprintf(status, sizeof(status), "Paused, but synchronization failed. Use retry.");
                } else {
                    setCommandStatus(session, status, sizeof(status));
                }
            } else {
                std::snprintf(status, sizeof(status), "Simulation paused.");
            }
        } else if (std::strcmp(args[0], "step") == 0) {
            double dt = 0.0;
            uint64_t count = 1;
            bool valid = (argc == 2 || argc == 3) && parseDouble(args[1], dt) && dt > 0.0;
            if (valid && argc == 3) valid = parseUnsigned(args[2], count) && count > 0;
            if (!valid) {
                std::snprintf(status, sizeof(status), "Usage: step dt [count], with dt > 0 and count > 0.");
            } else if (session.getState() != cb::SessionState::Running) {
                std::snprintf(status, sizeof(status), "Start the simulation before stepping.");
            } else {
                uint64_t completed = 0;
                for (; completed < count; ++completed) {
                    if (!session.advance(dt, &potentialEnergy, &kineticEnergy)) break;
                }
                if (completed == count) {
                    std::snprintf(status, sizeof(status), "Advanced %llu steps with dt=%.8g ps.", static_cast<unsigned long long>(completed), dt);
                } else {
                    std::snprintf(status, sizeof(status), "Step failed after %llu steps. State: %s.", static_cast<unsigned long long>(completed), stateName(session.getState()));
                }
            }
        } else if (std::strcmp(args[0], "retry") == 0) {
            if (session.getState() != cb::SessionState::SynchronizationError) {
                std::snprintf(status, sizeof(status), "No synchronization error to retry.");
            } else if (!session.retrySynchronization(&potentialEnergy, &kineticEnergy)) {
                std::snprintf(status, sizeof(status), "Synchronization retry failed.");
            } else {
                std::snprintf(status, sizeof(status), "Synchronization restored. Session is paused.");
            }
        } else {
            std::snprintf(status, sizeof(status), "Unknown command. Enter help.");
        }
    }
    session.stop();
    return 0;
}