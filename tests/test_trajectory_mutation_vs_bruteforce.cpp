#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <unordered_map>
#include "include/core/simulation_session.hpp"
#include "include/cal/calculator.hpp"
using namespace cb;

constexpr double EPSILON = 0.5;
constexpr double SIGMA = 3.0;
constexpr double RCUT = 8.0;
constexpr double RSKIN = 0.5;
constexpr double DT = 0.001;
constexpr int STEPS = 10000;
constexpr double TOL = 1e-9;
struct Force {
    double x;
    double y;
    double z;
};
bool closeEnough(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) &&
        std::abs(a-b) <= TOL * std::max({1.0, std::abs(a), std::abs(b)});
}
bool bruteForce(const System& system, double& energy, std::unordered_map<uint64_t, Force>& forces) {
    const AtomData& d = system.data();
    const std::size_t n = system.size();
    energy = 0.0;
    forces.clear();
    for (std::size_t i = 0; i < n; ++i) {
        forces.emplace(d.id[i], Force{0.0, 0.0, 0.0});
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dx = d.posX[i] - d.posX[j];
            const double dy = d.posY[i] - d.posY[j];
            const double dz = d.posZ[i] - d.posZ[j];
            const double r2 = dx*dx + dy*dy + dz*dz;
            if (!std::isfinite(r2) || r2 <= 0.0) return false;
            if (r2 > RCUT*RCUT) continue;
            const double r = std::sqrt(r2);
            const double sr2 = (SIGMA/r) * (SIGMA/r);
            const double sr6 = sr2*sr2*sr2;
            const double pairEnergy = 4.0*EPSILON*(sr6*sr6-sr6);
            const double magnitude = (24.0*EPSILON/r)*(2.0*sr6*sr6-sr6);
            const Force f{magnitude*dx/r, magnitude*dy/r, magnitude*dz/r};
            if (!std::isfinite(pairEnergy) || !std::isfinite(f.x) ||
                !std::isfinite(f.y) || !std::isfinite(f.z)) return false;
            energy += pairEnergy;
            Force& fi = forces.at(d.id[i]);
            Force& fj = forces.at(d.id[j]);
            fi.x += f.x;
            fi.y += f.y;
            fi.z += f.z;
            fj.x -= f.x;
            fj.y -= f.y;
            fj.z -= f.z;
        }
    }
    return std::isfinite(energy);
}
double referenceKineticEnergy(const System& system) {
    const AtomData& d = system.data();
    double energy = 0.0;
    for (std::size_t i = 0; i < system.size(); ++i) {
        const double v2 = d.velX[i]*d.velX[i] + d.velY[i]*d.velY[i] + d.velZ[i]*d.velZ[i];
        energy += 0.005*d.mass[i]*v2;
    }
    return energy;
}
bool compareResults(const System& system, double pe, double ke, double& energyError, double& forceError, double& kineticError) {
    const AtomData& d = system.data();
    std::unordered_map<uint64_t, Force> referenceForces;
    double referenceEnergy = 0.0;
    if (!bruteForce(system, referenceEnergy, referenceForces)) return false;
    energyError = std::abs(pe-referenceEnergy);
    kineticError = std::abs(ke-referenceKineticEnergy(system));
    forceError = 0.0;
    if (!closeEnough(pe, referenceEnergy) || !closeEnough(ke, referenceKineticEnergy(system))) return false;
    for (std::size_t i = 0; i < system.size(); ++i) {
        const auto it = referenceForces.find(d.id[i]);
        if (it == referenceForces.end()) return false;
        const Force& ref = it->second;
        const double ex = std::abs(d.forceX[i]-ref.x);
        const double ey = std::abs(d.forceY[i]-ref.y);
        const double ez = std::abs(d.forceZ[i]-ref.z);
        forceError = std::max({forceError, ex, ey, ez});
        if (!closeEnough(d.forceX[i], ref.x) ||
            !closeEnough(d.forceY[i], ref.y) ||
            !closeEnough(d.forceZ[i], ref.z)) return false;
    }
    return true;
}
bool checkCommand(const SimulationSession& session, uint64_t sequence, CommandType type, uint64_t atomId) {
    const auto& results = session.getLastCommandResults();
    if (results.size() != 1) return false;
    return results[0].sequence == sequence &&
        results[0].type == type &&
        results[0].status == CommandStatus::Applied &&
        results[0].atomId == atomId;
}
int main() {
    System system;
    system.addAtom(1, 1.008, {0.0, 0.0, 0.0}, {0.0, 0.04, 0.0});
    system.addAtom(1, 1.008, {3.5, 0.0, 0.0}, {0.0, 0.04, 0.0});
    system.addAtom(1, 1.008, {20.0, 0.0, 0.0}, {0.0, -0.04, 0.0});
    system.addAtom(1, 1.008, {23.5, 0.0, 0.0}, {0.0, -0.04, 0.0});
    Calculator calculator(EPSILON, SIGMA, RCUT, RSKIN);
    Dynamics dynamics(calculator);
    SimulationSession session(system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    if (!session.initialize(&pe, &ke)) {
        std::printf("[FAIL] Initialization\n");
        return 1;
    }
    session.start();
    uint64_t sequence = 0;
    double maxEnergyError = 0.0;
    double maxForceError = 0.0;
    double maxKineticError = 0.0;
    for (int step = 1; step <= STEPS; ++step) {
        bool checkMutation = false;
        CommandType expectedType = CommandType::AddAtom;
        uint64_t expectedAtomId = 0;
        if (step == 2001) {
            sequence = session.queueAddAtom(1, 1.008, {40.0, 0.0, 0.0}, {0.0, 0.04, 0.0});
            expectedType = CommandType::AddAtom;
            expectedAtomId = 5;
            checkMutation = true;
        } else if (step == 4001) {
            sequence = session.queueAddAtom(1, 1.008, {43.5, 0.0, 0.0}, {0.0, 0.04, 0.0});
            expectedType = CommandType::AddAtom;
            expectedAtomId = 6;
            checkMutation = true;
        } else if (step == 6001) {
            sequence = session.queueRemoveAtom(5);
            expectedType = CommandType::RemoveAtom;
            expectedAtomId = 5;
            checkMutation = true;
        } else if (step == 8001) {
            sequence = session.queueRemoveAtom(2);
            expectedType = CommandType::RemoveAtom;
            expectedAtomId = 2;
            checkMutation = true;
        }
        const uint64_t rebuildsBeforeStep = calculator.getNeighborRebuildCount();
        if (!session.advance(DT, &pe, &ke)) {
            std::printf("[FAIL] Dynamics at step %d, state=%u\n", step, static_cast<unsigned>(session.getState()));
            return 2;
        }
        if (checkMutation && calculator.getNeighborRebuildCount() <= rebuildsBeforeStep) {
            std::printf("[FAIL] NeighborList was not rebuilt after mutation at step %d\n", step);
            return 3;
        }
        if (checkMutation && !checkCommand(session, sequence, expectedType, expectedAtomId)) {
            std::printf("[FAIL] Mutation result at step %d\n", step);
            return 3;
        }
        double energyError = 0.0;
        double forceError = 0.0;
        double kineticError = 0.0;
        if (!compareResults(system, pe, ke, energyError, forceError, kineticError)) {
            std::printf("[FAIL] Brute-force mismatch at step %d\n", step);
            std::printf("Energy error: %.12e\n", energyError);
            std::printf("Force error: %.12e\n", forceError);
            std::printf("Kinetic error: %.12e\n", kineticError);
            return 4;
        }
        maxEnergyError = std::max(maxEnergyError, energyError);
        maxForceError = std::max(maxForceError, forceError);
        maxKineticError = std::max(maxKineticError, kineticError);
    }
    const uint64_t rebuildCount = calculator.getNeighborRebuildCount();
    const bool passed = session.getStepCount() == STEPS &&
        session.getState() == SessionState::Running &&
        system.size() == 4 &&
        rebuildCount >= 5;
    std::printf("Trajectory steps: %llu\n", static_cast<unsigned long long>(session.getStepCount()));
    std::printf("Final atom count: %zu\n", system.size());
    std::printf("Neighbor rebuilds: %llu\n", static_cast<unsigned long long>(rebuildCount));
    std::printf("Maximum energy error: %.12e\n", maxEnergyError);
    std::printf("Maximum force error: %.12e\n", maxForceError);
    std::printf("Maximum kinetic error: %.12e\n", maxKineticError);
    std::printf("[ %s ] Long trajectory with interleaved mutations\n", passed ? "PASS" : "FAIL");
    return passed ? 0 : 5;
}