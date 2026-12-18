#include <cstdio>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <vector>
#include "tests/builders/system_builder.hpp"
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"
using namespace cb;

constexpr double EPSILON = 0.5;
constexpr double SIGMA = 3.0;
constexpr double RCUT = 8.0;
constexpr double RSKIN = 1.0;
constexpr double TOL = 1e-9;
bool closeEnough(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) && std::abs(a-b) <= TOL*std::max({1.0,std::abs(a),std::abs(b)});
}
bool bruteForce(const System& system, double& energy, std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz) {
    const auto& d = system.data();
    const std::size_t n = system.size();
    energy = 0.0;
    fx.assign(n,0.0);
    fy.assign(n,0.0);
    fz.assign(n,0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i+1; j < n; ++j) {
            const double dx = d.posX[i]-d.posX[j];
            const double dy = d.posY[i]-d.posY[j];
            const double dz = d.posZ[i]-d.posZ[j];
            const double r2 = dx*dx+dy*dy+dz*dz;
            if (!std::isfinite(r2) || r2 <= 0.0) return false;
            if (r2 > RCUT*RCUT) continue;
            const double r = std::sqrt(r2);
            energy += lennardJones(r,EPSILON,SIGMA);
            double x,y,z;
            lennardJonesForce3D(dx,dy,dz,EPSILON,SIGMA,&x,&y,&z);
            fx[i] += x;
            fy[i] += y;
            fz[i] += z;
            fx[j] -= x;
            fy[j] -= y;
            fz[j] -= z;
        }
    }
    return std::isfinite(energy);
}
bool compareResults(const System& system, double calculatorEnergy) {
    const auto& d = system.data();
    std::vector<double> fx,fy,fz;
    double referenceEnergy;
    if (!bruteForce(system,referenceEnergy,fx,fy,fz)) return false;
    if (!closeEnough(calculatorEnergy,referenceEnergy)) return false;
    for (std::size_t i = 0; i < system.size(); ++i) {
        if (!closeEnough(d.forceX[i],fx[i])) return false;
        if (!closeEnough(d.forceY[i],fy[i])) return false;
        if (!closeEnough(d.forceZ[i],fz[i])) return false;
    }
    return true;
}
int main() {
    cb::test::TestConfig config;
    config.atomCount = 500;
    config.Z = 1;
    config.seed = 0;
    config.boxSize = 40.0;
    config.minDistance = 2.8;
    cb::test::SystemBuilder builder(config);
    System system = builder.build();
    Calculator calculator(EPSILON,SIGMA,RCUT,RSKIN);
    std::size_t movingAtom = 0;
    for (std::size_t i = 1; i < system.size(); ++i) {
        if (system.data().posX[i] > system.data().posX[movingAtom]) movingAtom = i;
    }
    bool multiStepPass = true;
    double energy = 0.0;
    for (int step = 1; step <= 100; ++step) {
        for (std::size_t i = 0; i < system.size(); ++i) system.data().posX[i] += 0.006;
        system.data().posX[movingAtom] += 0.01;
        if (!calculator.calculate(system,&energy)) {
            std::printf("Calculator failed at step %d\n",step);
            multiStepPass = false;
            break;
        }
        if (!compareResults(system,energy)) {
            std::printf("Brute-force comparison failed at step %d\n",step);
            multiStepPass = false;
            break;
        }
        const std::uint64_t expectedCount = 1+(step-1)/32;
        const std::uint64_t actualCount = calculator.getNeighborRebuildCount();
        if (actualCount != expectedCount) {
            std::printf("Unexpected rebuild count at step %d: got %llu, expected %llu\n",step,static_cast<unsigned long long>(actualCount),static_cast<unsigned long long>(expectedCount));
            multiStepPass = false;
            break;
        }
    }
    std::printf("500 atoms / 100 steps: %s\n",multiStepPass ? "PASS" : "FAIL");
    std::printf("500-atom rebuild count: %llu\n",static_cast<unsigned long long>(calculator.getNeighborRebuildCount()));
    System pairSystem;
    pairSystem.addAtom(Atom(1,1,1.008,Vec3{0,0,0},Vec3{0,0,0},0));
    pairSystem.addAtom(Atom(2,1,1.008,Vec3{9.2,0,0},Vec3{0,0,0},0));
    Calculator pairCalculator(EPSILON,SIGMA,RCUT,RSKIN);
    bool pairPass = true;
    bool enteredCutoff = false;
    for (int step = 1; step <= 100; ++step) {
        pairSystem.data().posX[1] -= 0.025;
        if (!pairCalculator.calculate(pairSystem,&energy)) {
            std::printf("Pair calculator failed at step %d\n",step);
            pairPass = false;
            break;
        }
        if (!compareResults(pairSystem,energy)) {
            std::printf("Pair brute-force comparison failed at step %d\n",step);
            pairPass = false;
            break;
        }
        const std::uint64_t expectedCount = 1+(step-1)/20;
        const std::uint64_t actualCount = pairCalculator.getNeighborRebuildCount();
        if (actualCount != expectedCount) {
            std::printf("Unexpected pair rebuild count at step %d: got %llu, expected %llu\n",step,static_cast<unsigned long long>(actualCount),static_cast<unsigned long long>(expectedCount));
            pairPass = false;
            break;
        }
        if (pairSystem.data().posX[1] <= RCUT) enteredCutoff = true;
    }
    std::printf("Pair enters cutoff after rebuild: %s\n",pairPass && enteredCutoff ? "PASS" : "FAIL");
    std::printf("Pair rebuild count: %llu\n",static_cast<unsigned long long>(pairCalculator.getNeighborRebuildCount()));
    return (multiStepPass && pairPass && enteredCutoff) ? 0 : 1;
}