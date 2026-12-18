#include <cstdio>
#include <cmath>
#include <cstddef>
#include <chrono>
#include <random>
#include <algorithm>
#include "include/core/system.hpp"
#include "include/cal/neighbor_list.hpp"
using namespace cb;

int main() {
    constexpr double RCUT=8.0;
    constexpr double SKIN=1.0;
    constexpr double DENSITY=0.005;
    constexpr int REPEATS=5;
    const std::size_t counts[]={500,1000,2000,3000,4000};
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> unit(0.0,1.0);
    std::printf("ClusterBall PBC NeighborList benchmark\n");
    std::printf("Cutoff: %.2f A | Skin: %.2f A | Repeats: %d\n",RCUT,SKIN,REPEATS);
    std::printf("N\tBox(A)\tPairs\tBuild(ms)\tBuilds/s\n");
    for (std::size_t count:counts) {
        const double box=std::cbrt(static_cast<double>(count)/DENSITY);
        if (!(RCUT+SKIN<0.5*box)) {
            std::printf("SKIP N=%zu: box too small\n",count);
            continue;
        }
        const Boundary boundary{BoundaryMode::Periodic,{box,box,box}};
        System system(boundary);
        for (std::size_t i=0;i<count;++i) {
            system.addAtom(Atom(i,1,1.008,{
                unit(rng)*box,unit(rng)*box,unit(rng)*box
            }));
        }
        NeighborList list(RCUT,SKIN);
        list.build(system);
        const auto start=std::chrono::steady_clock::now();
        for (int repeat=0;repeat<REPEATS;++repeat) list.build(system);
        const auto stop=std::chrono::steady_clock::now();
        const double elapsed=std::chrono::duration<double,std::milli>(stop-start).count();
        const double averageMs=elapsed/REPEATS;
        const double buildsPerSecond=1000.0/averageMs;
        std::printf("%zu\t%.2f\t%zu\t%.3f\t%.2f\n",
            count,box,list.getPairs().size(),averageMs,buildsPerSecond);
    }
    return 0;
}