#include <cstdio>
#include <cmath>
#include <algorithm>
#include "include/core/system.hpp"
#include "include/core/boundary_conditions.hpp"
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"
using namespace cb;

constexpr double EPSILON=0.5;
constexpr double SIGMA=3.0;
constexpr double RCUT=8.0;
constexpr double SKIN=1.0;
constexpr double TOL=1e-8;
bool close(double a,double b) {
    return std::abs(a-b)<=TOL*std::max({1.0,std::abs(a),std::abs(b)});
}
void report(const char* name,bool result,int& passed,int& failed) {
    std::printf("[%s] %s\n",result ? "PASS" : "FAIL",name);
    if (result) ++passed;
    else ++failed;
}
int main() {
    int passed=0,failed=0;
    const Boundary boundary{BoundaryMode::Periodic,{20.0,20.0,20.0}};
    System system(boundary);
    system.addAtom(Atom(0,1,1.008,{0.5,10.0,10.0}));
    system.addAtom(Atom(1,1,1.008,{17.0,10.0,10.0}));
    Calculator calculator(EPSILON,SIGMA,RCUT,SKIN);
    double energy=0.0;
    if (!calculator.calculate(system,&energy)) {
        std::printf("[FAIL] Calculator rejected PBC or calculation failed\n");
        return 1;
    }
    const auto& data=system.data();
    const Vec3 delta=BoundaryConditions::minimumImage(
        {data.posX[0]-data.posX[1],data.posY[0]-data.posY[1],data.posZ[0]-data.posZ[1]},boundary
    );
    const double r=std::sqrt(delta.x*delta.x+delta.y*delta.y+delta.z*delta.z);
    const double expectedEnergy=lennardJones(r,EPSILON,SIGMA);
    report("Minimum-image distance is 3.5 A",close(r,3.5),passed,failed);
    report("Calculator energy matches LJ reference",close(energy,expectedEnergy),passed,failed);
    const double fx=data.forceX[0]+data.forceX[1];
    const double fy=data.forceY[0]+data.forceY[1];
    const double fz=data.forceZ[0]+data.forceZ[1];
    report("Total force X conserved",close(fx,0.0),passed,failed);
    report("Total force Y conserved",close(fy,0.0),passed,failed);
    report("Total force Z conserved",close(fz,0.0),passed,failed);
    report("Pair force nonzero",std::abs(data.forceX[0])>1e-10,passed,failed);
    report("Pair forces antisymmetric",close(data.forceX[0],-data.forceX[1]),passed,failed);
    std::printf("Distance: %.12f A\n",r);
    std::printf("Energy: %.12f kJ/mol\n",energy);
    std::printf("Force 0: %.12f %.12f %.12f\n",data.forceX[0],data.forceY[0],data.forceZ[0]);
    std::printf("Force 1: %.12f %.12f %.12f\n",data.forceX[1],data.forceY[1],data.forceZ[1]);
    std::printf("\nCalculator PBC: %d PASS, %d FAIL\n",passed,failed);
    return failed==0 ? 0 : 1;
}