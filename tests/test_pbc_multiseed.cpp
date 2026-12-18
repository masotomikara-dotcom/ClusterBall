#include <cstdio>
#include <cmath>
#include <cstddef>
#include <random>
#include <set>
#include <utility>
#include <vector>
#include <stdexcept>
#include "include/core/system.hpp"
#include "include/core/boundary_conditions.hpp"
#include "include/cal/neighbor_list.hpp"
using namespace cb;
using Pair=std::pair<std::size_t,std::size_t>;
constexpr double RCUT=6.0;
constexpr double SKIN=1.0;
constexpr double RLIST=RCUT+SKIN;
constexpr int STEPS=250;

Pair makePair(std::size_t i,std::size_t j) {
    return i<j ? Pair{i,j} : Pair{j,i};
}
double distance2(const Vec3& a,const Vec3& b,const Boundary& boundary) {
    const Vec3 d=BoundaryConditions::minimumImage(
        {a.x-b.x,a.y-b.y,a.z-b.z},boundary
    );
    return d.x*d.x+d.y*d.y+d.z*d.z;
}
std::set<Pair> bruteForce(const System& system,double radius) {
    if (!std::isfinite(radius)||radius<0.0) throw std::invalid_argument("Invalid radius");
    const double radius2=radius*radius;
    if (!std::isfinite(radius2)) throw std::invalid_argument("Radius overflow");
    const auto& data=system.data();
    const Boundary& boundary=system.getBoundary();
    std::set<Pair> result;
    for (std::size_t i=0;i<system.size();++i) {
        const Vec3 a{data.posX[i],data.posY[i],data.posZ[i]};
        for (std::size_t j=i+1;j<system.size();++j) {
            const Vec3 b{data.posX[j],data.posY[j],data.posZ[j]};
            if (distance2(a,b,boundary)<=radius2) result.emplace(i,j);
        }
    }
    return result;
}
std::set<Pair> collectPairs(const NeighborList& list) {
    std::set<Pair> result;
    for (const auto& p:list.getPairs()) result.insert(makePair(p.i,p.j));
    return result;
}
bool checkCutoffCoverage(const System& system,const NeighborList& list) {
    const auto actual=collectPairs(list);
    const auto& data=system.data();
    const Boundary& boundary=system.getBoundary();
    const double cutoff2=RCUT*RCUT;
    for (std::size_t i=0;i<system.size();++i) {
        const Vec3 a{data.posX[i],data.posY[i],data.posZ[i]};
        for (std::size_t j=i+1;j<system.size();++j) {
            const Vec3 b{data.posX[j],data.posY[j],data.posZ[j]};
            if (distance2(a,b,boundary)<=cutoff2&&!actual.count({i,j})) return false;
        }
    }
    return true;
}
bool runScenario(std::size_t count,unsigned seed,double density) {
    const double box=std::cbrt(static_cast<double>(count)/density);
    if (!(RLIST<0.5*box)) return false;
    const Boundary boundary{BoundaryMode::Periodic,{box,box,box}};
    System system(boundary);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> pos(0.0,box);
    std::uniform_real_distribution<double> vel(-0.008,0.008);
    std::vector<Vec3> velocity(count);
    for (std::size_t i=0;i<count;++i) {
        system.addAtom(Atom(i,1,1.008,{pos(rng),pos(rng),pos(rng)}));
        velocity[i]={vel(rng),vel(rng),vel(rng)};
    }
    NeighborList list(RCUT,SKIN);
    list.build(system);
    if (collectPairs(list)!=bruteForce(system,RLIST)) {
        std::printf("[FAIL] Initial list N=%zu seed=%u density=%.5f\n",count,seed,density);
        return false;
    }
    std::size_t rebuilds=0;
    for (int step=1;step<=STEPS;++step) {
        auto& data=system.data();
        for (std::size_t i=0;i<count;++i) {
            const double wave=0.003*std::sin(0.04*step+0.2*i);
            const Vec3 p=BoundaryConditions::wrap({
                data.posX[i]+velocity[i].x+wave,
                data.posY[i]+velocity[i].y,
                data.posZ[i]+velocity[i].z
            },boundary);
            data.posX[i]=p.x;
            data.posY[i]=p.y;
            data.posZ[i]=p.z;
        }
        if (list.needsRebuild(system)) {
            list.build(system);
            ++rebuilds;
            if (collectPairs(list)!=bruteForce(system,RLIST)) {
                std::printf("[FAIL] Rebuild mismatch N=%zu seed=%u step=%d\n",count,seed,step);
                return false;
            }
        }
        if (!checkCutoffCoverage(system,list)) {
            std::printf("[FAIL] Cutoff coverage N=%zu seed=%u step=%d\n",count,seed,step);
            return false;
        }
    }
    std::printf("[PASS] N=%zu seed=%u density=%.5f rebuilds=%zu\n",count,seed,density,rebuilds);
    return true;
}
int main() {
    const std::size_t counts[]={32,64,128,256};
    const unsigned seeds[]={0,1,7,42,123,999};
    const double densities[]={0.003,0.006,0.01};
    std::size_t passed=0,failed=0,skipped=0;
    for (std::size_t count:counts) {
        for (unsigned seed:seeds) {
            for (double density:densities) {
                const double box=std::cbrt(static_cast<double>(count)/density);
                if (!(RLIST<0.5*box)) {
                    ++skipped;
                    std::printf("[SKIP] N=%zu seed=%u density=%.5f\n",count,seed,density);
                    continue;
                }
                if (runScenario(count,seed,density)) ++passed;
                else ++failed;
            }
        }
    }
    std::printf("\nPBC multiseed: %zu PASS, %zu FAIL, %zu SKIP\n",passed,failed,skipped);
    std::printf("Total tested steps: %zu\n",passed*STEPS);
    return failed==0&&passed>0 ? 0 : 1;
}