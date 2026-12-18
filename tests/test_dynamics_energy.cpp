#include <cstdio>
#include <cmath>
#include <cstddef>
#include "include/core/atom.hpp"
#include "include/core/system.hpp"
#include "include/core/dynamics.hpp"
#include "include/cal/calculator.hpp"
using namespace cb;

constexpr double EPSILON = 0.5;
constexpr double SIGMA = 3.0;
constexpr double RCUT = 8.0;
constexpr double RSKIN = 1.0;
constexpr double DT = 0.001;
constexpr int STEPS = 10000;
constexpr double MAX_REL_ERROR = 1e-4;
constexpr double MAX_MEAN_REL_ERROR = 5e-5;
constexpr double MAX_DRIFT_PER_PS = 1e-5;
double referenceLJ(double r) {
    const double sr2 = (SIGMA / r) * (SIGMA / r);
    const double sr6 = sr2 * sr2 * sr2;
    return 4.0 * EPSILON * (sr6 * sr6 - sr6);
}
double referenceKineticEnergy(const AtomData& atoms) {
    double energy = 0.0;
    for (std::size_t i = 0; i < atoms.mass.size(); ++i) {
        const double vx = atoms.velX[i];
        const double vy = atoms.velY[i];
        const double vz = atoms.velZ[i];
        energy += 0.005 * atoms.mass[i] * (vx * vx + vy * vy + vz * vz);
    }
    return energy;
}
bool testEnergyConservation() {
    System system;
    system.addAtom(Atom(1, 1, 1.008, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0.0));
    system.addAtom(Atom(2, 1, 1.008, {3.5, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0.0));
    Calculator calculator(EPSILON, SIGMA, RCUT, RSKIN);
    Dynamics dynamics(calculator);
    double pe = 0.0;
    double ke = 0.0;
    if (!dynamics.initialize(system, &pe, &ke)) {
        std::printf("Dynamics initialization failed\n");
        return false;
    }
    const AtomData& initialAtoms = system.data();
    const double initialReferencePE = referenceLJ(3.5);
    const double initialReferenceKE = referenceKineticEnergy(initialAtoms);
    const double initialEnergy = initialReferencePE + initialReferenceKE;
    if (!std::isfinite(initialEnergy) || std::abs(initialEnergy) < 1e-12) return false;
    if (std::abs(pe - initialReferencePE) > 1e-10) return false;
    if (std::abs(ke - initialReferenceKE) > 1e-10) return false;
    double maxAbsError = 0.0;
    double sumAbsError = 0.0;
    double sumTime = 0.0;
    double sumError = 0.0;
    double sumTimeSquared = 0.0;
    double sumTimeError = 0.0;
    double finalError = 0.0;
    for (int step = 1; step <= STEPS; ++step) {
        if (!dynamics.step(system, DT, &pe, &ke)) {
            std::printf("Dynamics failed at step %d\n", step);
            return false;
        }
        const AtomData& atoms = system.data();
        const double r = std::abs(atoms.posX[1] - atoms.posX[0]);
        if (!std::isfinite(r) || r <= 0.0) return false;
        const double referencePE = referenceLJ(r);
        const double referenceKE = referenceKineticEnergy(atoms);
        const double totalEnergy = referencePE + referenceKE;
        if (!std::isfinite(totalEnergy) || !std::isfinite(pe) || !std::isfinite(ke)) return false;
        if (std::abs(pe - referencePE) > 1e-9) return false;
        if (std::abs(ke - referenceKE) > 1e-10) return false;
        const double relativeError = (totalEnergy - initialEnergy) / std::abs(initialEnergy);
        const double absError = std::abs(relativeError);
        const double time = step * DT;
        if (absError > maxAbsError) maxAbsError = absError;
        sumAbsError += absError;
        sumTime += time;
        sumError += relativeError;
        sumTimeSquared += time * time;
        sumTimeError += time * relativeError;
        finalError = relativeError;
    }
    const double count = static_cast<double>(STEPS);
    const double meanAbsError = sumAbsError / count;
    const double denominator = count * sumTimeSquared - sumTime * sumTime;
    if (denominator <= 0.0) return false;
    const double driftSlope = (count * sumTimeError - sumTime * sumError) / denominator;
    const bool passed = maxAbsError < MAX_REL_ERROR
        && meanAbsError < MAX_MEAN_REL_ERROR
        && std::abs(driftSlope) < MAX_DRIFT_PER_PS
        && dynamics.getStepCount() == static_cast<std::uint64_t>(STEPS);
    std::printf("Initial energy: %.12f kJ/mol\n", initialEnergy);
    std::printf("Final energy:   %.12f kJ/mol\n", initialEnergy + finalError * std::abs(initialEnergy));
    std::printf("Max relative error:  %.6e (%.3f ppm)\n", maxAbsError, maxAbsError * 1e6);
    std::printf("Mean relative error: %.6e (%.3f ppm)\n", meanAbsError, meanAbsError * 1e6);
    std::printf("Final relative error: %.6e (%.3f ppm)\n", finalError, finalError * 1e6);
    std::printf("Energy drift slope:  %.6e /ps (%.3f ppm/ps)\n", driftSlope, driftSlope * 1e6);
    std::printf("Steps: %llu\n", static_cast<unsigned long long>(dynamics.getStepCount()));
    return passed;
}
int main() {
    const bool passed = testEnergyConservation();
    std::printf("\n[%s] Dynamics energy conservation\n", passed ? "PASS" : "FAIL");
    return passed ? 0 : 1;
}