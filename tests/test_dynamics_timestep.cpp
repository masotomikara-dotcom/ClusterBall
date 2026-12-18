#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include "include/core/atom.hpp"
#include "include/core/system.hpp"
#include "include/core/dynamics.hpp"
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"
using namespace cb;
constexpr double EPSILON = 0.5;
constexpr double SIGMA = 3.0;
constexpr double RCUT = 8.0;
constexpr double RSKIN = 1.0;
constexpr double TOTAL_TIME = 10.0;
constexpr double SAMPLE_INTERVAL = 0.001;

struct RunResult {
    std::vector<double> separation;
    std::vector<double> relativeVelocity;
    double maxEnergyError = 0.0;
    double finalEnergy = 0.0;
};

bool runSimulation(double dt, RunResult* result) {
    if (result == nullptr || !std::isfinite(dt) || dt <= 0.0) return false;
    const int steps = static_cast<int>(std::lround(TOTAL_TIME / dt));
    const int sampleEvery = static_cast<int>(std::lround(SAMPLE_INTERVAL / dt));
    if (steps <= 0 || sampleEvery <= 0 || std::fabs(steps * dt - TOTAL_TIME) > 1e-10) return false;
    if (std::fabs(sampleEvery * dt - SAMPLE_INTERVAL) > 1e-10) return false;
    std::vector<Atom> atoms;
    atoms.emplace_back(1, 1, 1.008, Vec3{-1.75, 0.0, 0.0}, Vec3{0.0, 0.0, 0.0});
    atoms.emplace_back(2, 1, 1.008, Vec3{1.75, 0.0, 0.0}, Vec3{0.0, 0.0, 0.0});
    System system(atoms);
    Calculator calculator(EPSILON, SIGMA, RCUT, RSKIN);
    Dynamics dynamics(calculator);
    double potentialEnergy = 0.0;
    double kineticEnergy = 0.0;
    if (!dynamics.initialize(system, &potentialEnergy, &kineticEnergy)) return false;
    const AtomData& initial = system.data();
    const double initialR = std::fabs(initial.posX[1] - initial.posX[0]);
    const double initialEnergy = lennardJones(initialR, EPSILON, SIGMA)
        + 0.005 * (initial.mass[0] * initial.velX[0] * initial.velX[0]
        + initial.mass[1] * initial.velX[1] * initial.velX[1]);
    if (!std::isfinite(initialEnergy) || std::fabs(initialEnergy) < 1e-14) return false;
    result->separation.clear();
    result->relativeVelocity.clear();
    result->maxEnergyError = 0.0;
    result->finalEnergy = initialEnergy;
    result->separation.reserve(static_cast<std::size_t>(steps / sampleEvery + 1));
    result->relativeVelocity.reserve(static_cast<std::size_t>(steps / sampleEvery + 1));
    result->separation.push_back(initialR);
    result->relativeVelocity.push_back(initial.velX[1] - initial.velX[0]);
    for (int step = 1; step <= steps; ++step) {
        if (!dynamics.step(system, dt, &potentialEnergy, &kineticEnergy)) return false;
        const AtomData& data = system.data();
        const double r = std::fabs(data.posX[1] - data.posX[0]);
        const double relativeVelocity = data.velX[1] - data.velX[0];
        const double energy = lennardJones(r, EPSILON, SIGMA)
            + 0.005 * (data.mass[0] * data.velX[0] * data.velX[0]
            + data.mass[1] * data.velX[1] * data.velX[1]);
        if (!std::isfinite(r) || !std::isfinite(relativeVelocity) || !std::isfinite(energy)) return false;
        const double energyError = std::fabs((energy - initialEnergy) / initialEnergy);
        result->maxEnergyError = std::max(result->maxEnergyError, energyError);
        result->finalEnergy = energy;
        if (step % sampleEvery == 0) {
            result->separation.push_back(r);
            result->relativeVelocity.push_back(relativeVelocity);
        }
    }
    return true;
}

bool compareTrajectory(const RunResult& run, const RunResult& reference, double* positionError, double* velocityError) {
    if (positionError == nullptr || velocityError == nullptr) return false;
    if (run.separation.size() != reference.separation.size()) return false;
    if (run.relativeVelocity.size() != reference.relativeVelocity.size()) return false;
    *positionError = 0.0;
    *velocityError = 0.0;
    for (std::size_t i = 0; i < run.separation.size(); ++i) {
        *positionError = std::max(*positionError, std::fabs(run.separation[i] - reference.separation[i]));
        *velocityError = std::max(*velocityError, std::fabs(run.relativeVelocity[i] - reference.relativeVelocity[i]));
    }
    return true;
}

int main() {
    RunResult coarse;
    RunResult medium;
    RunResult fine;
    const bool coarseOK = runSimulation(0.001, &coarse);
    const bool mediumOK = runSimulation(0.0005, &medium);
    const bool fineOK = runSimulation(0.00025, &fine);
    if (!coarseOK || !mediumOK || !fineOK) {
        std::printf("[FAIL] One or more simulations failed\n");
        return 1;
    }
    double coarsePositionError = 0.0;
    double mediumPositionError = 0.0;
    double coarseVelocityError = 0.0;
    double mediumVelocityError = 0.0;
    if (!compareTrajectory(coarse, fine, &coarsePositionError, &coarseVelocityError)
        || !compareTrajectory(medium, fine, &mediumPositionError, &mediumVelocityError)) {
        std::printf("[FAIL] Trajectory sample count mismatch\n");
        return 1;
    }
    const double positionRatio = coarsePositionError / std::max(mediumPositionError, 1e-30);
    const double velocityRatio = coarseVelocityError / std::max(mediumVelocityError, 1e-30);
    std::printf("Timestep convergence test\n");
    std::printf("Total simulation time: %.3f ps\n\n", TOTAL_TIME);
    std::printf("dt = 0.00100 ps\n");
    std::printf("  Max energy error: %.9e\n", coarse.maxEnergyError);
    std::printf("  Final energy:     %.12f kJ/mol\n", coarse.finalEnergy);
    std::printf("  Position error:   %.9e A\n", coarsePositionError);
    std::printf("  Velocity error:   %.9e A/ps\n\n", coarseVelocityError);
    std::printf("dt = 0.00050 ps\n");
    std::printf("  Max energy error: %.9e\n", medium.maxEnergyError);
    std::printf("  Final energy:     %.12f kJ/mol\n", medium.finalEnergy);
    std::printf("  Position error:   %.9e A\n", mediumPositionError);
    std::printf("  Velocity error:   %.9e A/ps\n\n", mediumVelocityError);
    std::printf("dt = 0.00025 ps\n");
    std::printf("  Max energy error: %.9e\n", fine.maxEnergyError);
    std::printf("  Final energy:     %.12f kJ/mol\n\n", fine.finalEnergy);
    std::printf("Convergence ratios (coarse error / medium error):\n");
    std::printf("  Position: %.6f\n", positionRatio);
    std::printf("  Velocity: %.6f\n", velocityRatio);
    const bool positionConverges = coarsePositionError > mediumPositionError
        && mediumPositionError > 0.0
        && positionRatio >= 2.0 && positionRatio <= 6.0;
    const bool velocityConverges = coarseVelocityError > mediumVelocityError
        && mediumVelocityError > 0.0
        && velocityRatio >= 2.0 && velocityRatio <= 6.0;
    if (positionConverges && velocityConverges) {
        std::printf("\n[PASS] Trajectory converges approximately at second order\n");
        return 0;
    }
    std::printf("\n[FAIL] Expected second-order convergence was not observed\n");
    return 1;
}