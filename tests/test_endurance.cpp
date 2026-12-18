#include <cstdio>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <chrono>
#include <random>
#include <set>
#include <utility>
#include "include/core/system.hpp"
#include "include/core/boundary_conditions.hpp"
#include "include/cal/neighbor_list.hpp"
using namespace cb;
using Pair=std::pair<std::size_t,std::size_t>;
constexpr std::size_t ATOM_COUNT=2000;
constexpr double BOX=75.0;
constexpr double RCUT=6.0;
constexpr double SKIN=1.0;
constexpr int CHECK_INTERVAL=1000;

Pair makePair(std::size_t i,std::size_t j) {
    return i<j ? Pair{i,j} : Pair{j,i};
}
double distance2(const Vec3& a,const Vec3& b,const Boundary& boundary) {
    const Vec3 d=BoundaryConditions::minimumImage(
        {a.x-b.x,a.y-b.y,a.z-b.z},boundary
    );
    return d.x*d.x+d.y*d.y+d.z*d.z;
}
bool checkCoverage(const System& system,const NeighborList& list) {
    std::set<Pair> pairs;
    for (const auto& p:list.getPairs()) pairs.insert(makePair(p.i,p.j));
    const auto& data=system.data();
    const Boundary& boundary=system.getBoundary();
    const double cutoff2=RCUT*RCUT;
    for (std::size_t i=0;i<system.size();++i) {
        const Vec3 a{data.posX[i],data.posY[i],data.posZ[i]};
        for (std::size_t j=i+1;j<system.size();++j) {
            const Vec3 b{data.posX[j],data.posY[j],data.posZ[j]};
            if (distance2(a,b,boundary)<=cutoff2&&!pairs.count({i,j})) {
                std::printf("[FAIL] Missing pair %zu %zu\n",i,j);
                return false;
            }
        }
    }
    return true;
}
int main(int argc,char** argv) {
    unsigned long durationSeconds=1800;
    if (argc>1) {
        char* end=nullptr;
        const unsigned long parsed=std::strtoul(argv[1],&end,10);
        if (end==argv[1]||*end!='\0'||parsed==0||parsed>86400) {
            std::printf("Usage: test_endurance [seconds: 1..86400]\n");
            return 1;
        }
        durationSeconds=parsed;
    }
    const Boundary boundary{BoundaryMode::Periodic,{BOX,BOX,BOX}};
    System system(boundary);
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> position(0.0,BOX);
    for (std::size_t i=0;i<ATOM_COUNT;++i) {
        system.addAtom(Atom(i,1,1.008,{
            position(rng),position(rng),position(rng)
        }));
    }
    NeighborList list(RCUT,SKIN);
    list.build(system);
    const auto start=std::chrono::steady_clock::now();
    auto lastReport=start;
    std::uint64_t steps=0;
    std::uint64_t rebuilds=0;
    std::uint64_t checks=0;
    bool valid=true;
    while (std::chrono::steady_clock::now()-start<
        std::chrono::seconds(durationSeconds)) {
        auto& data=system.data();
        for (std::size_t i=0;i<ATOM_COUNT;++i) {
            const double vx=(i%2==0 ? 0.001 : -0.001);
            const double vy=(i%3==0 ? 0.0007 : -0.0007);
            const double vz=(i%5==0 ? 0.0005 : -0.0005);
            const Vec3 p=BoundaryConditions::wrap({
                data.posX[i]+vx,
                data.posY[i]+vy,
                data.posZ[i]+vz
            },boundary);
            data.posX[i]=p.x;
            data.posY[i]=p.y;
            data.posZ[i]=p.z;
        }
        if (list.needsRebuild(system)) {
            list.build(system);
            ++rebuilds;
        }
        ++steps;
        if (steps%CHECK_INTERVAL==0) {
            if (!checkCoverage(system,list)) {
                valid=false;
                break;
            }
            ++checks;
        }
        const auto now=std::chrono::steady_clock::now();
        if (now-lastReport>=std::chrono::seconds(60)) {
            const double elapsed=std::chrono::duration<double>(now-start).count();
            const double rate=elapsed>0.0 ? steps/elapsed : 0.0;
            std::printf("Elapsed %.1f s | Steps %llu | Rebuilds %llu | Steps/s %.2f\n",
                elapsed,
                static_cast<unsigned long long>(steps),
                static_cast<unsigned long long>(rebuilds),
                rate);
            lastReport=now;
        }
    }
    if (valid&&!checkCoverage(system,list)) valid=false;
    const double elapsed=std::chrono::duration<double>(
        std::chrono::steady_clock::now()-start
    ).count();
    const double stepsPerSecond=elapsed>0.0 ? steps/elapsed : 0.0;
    std::printf("\nEndurance result: %s\n",valid ? "PASS" : "FAIL");
    std::printf("Atoms: %zu\n",system.size());
    std::printf("Elapsed: %.3f s\n",elapsed);
    std::printf("Steps: %llu\n",static_cast<unsigned long long>(steps));
    std::printf("Steps/s: %.2f\n",stepsPerSecond);
    std::printf("Rebuilds: %llu\n",static_cast<unsigned long long>(rebuilds));
    std::printf("Coverage checks: %llu\n",static_cast<unsigned long long>(checks));
    return valid ? 0 : 1;
}