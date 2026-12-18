#include <cstdio>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <set>
#include <utility>
#include <vector>
#include <stdexcept>
#include "include/core/boundary_conditions.hpp"
#include "include/cal/neighbor_list.hpp"
using namespace cb;
using Pair=std::pair<std::size_t,std::size_t>;

constexpr double RCUT=4.5;
constexpr double SKIN=1.0;
constexpr double RLIST=RCUT+SKIN;
constexpr int STEPS=3000;
constexpr std::size_t ATOM_COUNT=96;
Pair normalizePair(std::size_t i,std::size_t j) {
    return i<j ? Pair{i,j} : Pair{j,i};
}
double distanceSquared(const Vec3& a,const Vec3& b,const Boundary& boundary) {
    const Vec3 d=BoundaryConditions::minimumImage(
        {a.x-b.x,a.y-b.y,a.z-b.z},boundary
    );
    return d.x*d.x+d.y*d.y+d.z*d.z;
}
std::set<Pair> bruteForce(const System& system,double radius) {
    if (!std::isfinite(radius)||radius<0.0) {
        throw std::invalid_argument("Invalid bruteForce radius");
    }
    const double radius2=radius*radius;
    if (!std::isfinite(radius2)) {
        throw std::invalid_argument("Squared radius overflow");
    }
    const auto& data=system.data();
    const Boundary& boundary=system.getBoundary();
    std::set<Pair> result;
    for (std::size_t i=0;i<system.size();++i) {
        const Vec3 a{data.posX[i],data.posY[i],data.posZ[i]};
        for (std::size_t j=i+1;j<system.size();++j) {
            const Vec3 b{data.posX[j],data.posY[j],data.posZ[j]};
            if (distanceSquared(a,b,boundary)<=radius2) result.emplace(i,j);
        }
    }
    return result;
}
std::set<Pair> collectPairs(const NeighborList& list) {
    std::set<Pair> result;
    for (const auto& pair:list.getPairs()) {
        result.insert(normalizePair(pair.i,pair.j));
    }
    return result;
}
bool validPairList(const NeighborList& list,std::size_t atomCount) {
    const auto& pairs=list.getPairs();
    const auto unique=collectPairs(list);
    if (unique.size()!=pairs.size()) return false;
    for (const auto& pair:pairs) {
        if (pair.i>=atomCount||pair.j>=atomCount||pair.i==pair.j) return false;
    }
    return true;
}
bool listMatchesBruteForce(const System& system,const NeighborList& list,double radius) {
    return collectPairs(list)==bruteForce(system,radius);
}
bool coversCutoffPairs(const System& system,const NeighborList& list,double cutoff) {
    const auto listed=collectPairs(list);
    const auto& data=system.data();
    const Boundary& boundary=system.getBoundary();
    const double cutoff2=cutoff*cutoff;
    for (std::size_t i=0;i<system.size();++i) {
        const Vec3 a{data.posX[i],data.posY[i],data.posZ[i]};
        for (std::size_t j=i+1;j<system.size();++j) {
            const Vec3 b{data.posX[j],data.posY[j],data.posZ[j]};
            if (distanceSquared(a,b,boundary)<=cutoff2&&!listed.count({i,j})) {
                std::printf("Missing pair: %zu %zu\n",i,j);
                return false;
            }
        }
    }
    return true;
}
void report(const char* name,bool result,int& passed,int& failed) {
    std::printf("[%s] %s\n",result ? "PASS" : "FAIL",name);
    if (result) ++passed;
    else ++failed;
}
int main() {
    int passed=0,failed=0;
    constexpr double BOX=30.0;
    constexpr unsigned SEED=42;
    const Boundary boundary{BoundaryMode::Periodic,{BOX,BOX,BOX}};
    System system(boundary);
    std::mt19937 rng(SEED);
    std::uniform_real_distribution<double> position(0.0,BOX);
    std::vector<Vec3> velocity(ATOM_COUNT);
    for (std::size_t i=0;i<ATOM_COUNT;++i) {
        const Vec3 p{position(rng),position(rng),position(rng)};
        if (i%4==0) velocity[i]={0.018,0.0,0.0};
        else if (i%4==1) velocity[i]={-0.018,0.0,0.0};
        else if (i%4==2) velocity[i]={0.0,0.014,0.0};
        else velocity[i]={0.0,-0.014,0.0};
        system.addAtom(Atom(i,1,1.008,p));
    }
    NeighborList list(RCUT,SKIN);
    list.build(system);
    if (!listMatchesBruteForce(system,list,RLIST)) {
        std::printf("[FAIL] Initial list differs from brute force\n");
        return 1;
    }
    if (!validPairList(list,system.size())) {
        std::printf("[FAIL] Initial pair list is invalid\n");
        return 1;
    }
    std::size_t rebuildEvents=0;
    bool trajectoryValid=true;
    for (int step=1;step<=STEPS;++step) {
        auto& data=system.data();
        for (std::size_t i=0;i<ATOM_COUNT;++i) {
            const double phase0=0.035*(step-1)+0.37*i;
            const double phase1=0.035*step+0.37*i;
            const double oscillationX=0.02*(std::sin(phase1)-std::sin(phase0));
            const double oscillationY=0.015*(std::cos(phase1)-std::cos(phase0));
            const double dx=0.006+velocity[i].x+oscillationX;
            const double dy=velocity[i].y+oscillationY;
            const double dz=velocity[i].z;
            const Vec3 wrapped=BoundaryConditions::wrap(
                {data.posX[i]+dx,data.posY[i]+dy,data.posZ[i]+dz},boundary
            );
            data.posX[i]=wrapped.x;
            data.posY[i]=wrapped.y;
            data.posZ[i]=wrapped.z;
        }
        if (list.needsRebuild(system)) {
            list.build(system);
            ++rebuildEvents;
            if (!listMatchesBruteForce(system,list,RLIST)) {
                std::printf("[FAIL] Rebuilt list mismatch at step %d\n",step);
                trajectoryValid=false;
                break;
            }
        }
        if (!validPairList(list,system.size())) {
            std::printf("[FAIL] Invalid pair list at step %d\n",step);
            trajectoryValid=false;
            break;
        }
        if (!coversCutoffPairs(system,list,RCUT)) {
            std::printf("[FAIL] Cutoff coverage failed at step %d\n",step);
            trajectoryValid=false;
            break;
        }
    }
    report("3000-step PBC trajectory coverage",trajectoryValid,passed,failed);
    report("NeighborList rebuilt during trajectory",rebuildEvents>0,passed,failed);
    std::printf("Atoms: %zu\n",system.size());
    std::printf("Steps: %d\n",STEPS);
    std::printf("Rebuild events after initial build: %zu\n",rebuildEvents);
    std::printf("NeighborList reported rebuild count: %llu\n",
        static_cast<unsigned long long>(list.getRebuildCount()));
    std::printf("\nPBC multistep: %d PASS, %d FAIL\n",passed,failed);
    return failed==0 ? 0 : 1;
}