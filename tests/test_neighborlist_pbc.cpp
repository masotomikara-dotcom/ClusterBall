#include <cstdio>
#include <cmath>
#include <cstddef>
#include <set>
#include <utility>
#include <stdexcept>
#include "include/core/boundary_conditions.hpp"
#include "include/cal/neighbor_list.hpp"
using namespace cb;
using Pair=std::pair<std::size_t,std::size_t>;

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
void report(const char* name,bool result,int& passed,int& failed) {
    std::printf("[%s] %s\n",result ? "PASS" : "FAIL",name);
    if (result) ++passed;
    else ++failed;
}
int main() {
    int passed=0,failed=0;
    constexpr double RCUT=3.0;
    constexpr double SKIN=1.0;
    constexpr double RLIST=RCUT+SKIN;
    const Boundary boundary{BoundaryMode::Periodic,{20.0,20.0,20.0}};
    System system(boundary);
    const Vec3 positions[]={
        {0.5,5.0,5.0},{19.0,5.0,5.0},
        {10.0,0.5,10.0},{10.0,19.0,10.0},
        {15.0,15.0,0.5},{15.0,15.0,19.0},
        {0.5,0.5,0.5},{19.0,19.0,19.0},
        {5.0,5.0,5.0},{8.9,5.0,5.0},
        {5.0,12.0,5.0},{9.1,12.0,5.0}
    };
    for (std::size_t i=0;i<sizeof(positions)/sizeof(positions[0]);++i) {
        system.addAtom(Atom(i,1,1.008,positions[i]));
    }
    NeighborList list(RCUT,SKIN);
    list.build(system);
    const std::set<Pair> expected=bruteForce(system,RLIST);
    const std::set<Pair> actual=collectPairs(list);
    report("NeighborList matches brute-force PBC",actual==expected,passed,failed);
    report("Pair crossing X boundary",actual.count({0,1})==1,passed,failed);
    report("Pair crossing Y boundary",actual.count({2,3})==1,passed,failed);
    report("Pair crossing Z boundary",actual.count({4,5})==1,passed,failed);
    report("Pair crossing three boundaries",actual.count({6,7})==1,passed,failed);
    report("Pair inside list radius but outside cutoff",actual.count({8,9})==1,passed,failed);
    report("Pair outside list radius",actual.count({10,11})==0,passed,failed);
    bool valid=true;
    for (const auto& pair:list.getPairs()) {
        if (pair.i>=system.size()||pair.j>=system.size()||pair.i==pair.j) {
            valid=false;
            break;
        }
    }
    report("Pair indices valid",valid,passed,failed);
    report("No duplicate pairs",actual.size()==list.getPairs().size(),passed,failed);
    std::printf("\nNeighborList PBC: %d PASS, %d FAIL\n",passed,failed);
    return failed==0 ? 0 : 1;
}