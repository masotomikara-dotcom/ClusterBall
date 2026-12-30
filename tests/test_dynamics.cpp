//epsilon 0.0 is in purpose
#include <cstdio>
#include <cmath>
#include <vector>
#include "include/core/atom.hpp"
#include "include/core/system.hpp"
#include "include/core/dynamics.hpp"
#include "include/cal/calculator.hpp"
using namespace cb;
constexpr double TOL = 1e-10;

bool near(double a,double b,double tol=TOL) {
    return std::abs(a-b) <= tol;
}
bool same(const std::vector<double>& a,const std::vector<double>& b) {
    if (a.size()!=b.size()) return false;
    for (std::size_t i=0;i<a.size();++i) if (a[i]!=b[i]) return false;
    return true;
}
void report(const char* name,bool passed,int& pass,int& fail) {
    std::printf("[%s] %s\n",passed?"PASS":"FAIL",name);
    passed?++pass:++fail;
}
System makeSystem(double x1,double x2,double v1,double v2) {
    System system;
    system.addAtom(Atom(1,1,0,{x1,0.0,0.0},{v1,0.0,0.0},0.0));
    system.addAtom(Atom(2,1,0,{x2,0.0,0.0},{v2,0.0,0.0},0.0));
    return system;
}
bool testSuccessfulStep() {
    System system=makeSystem(0.0,4.0,0.1,-0.1);
    Calculator calculator(0.0,3.0,8.0,1.0);
    Dynamics dynamics(calculator);
    double pe=0.0,ke=0.0;
    if (!dynamics.initialize(system,&pe,&ke)) return false;
    if (!near(pe,0.0) || !near(ke,0.000100782503191)) return false;
    if (!dynamics.step(system,0.5,&pe,&ke)) return false;
    const AtomData& a=system.data();
    return near(a.posX[0],0.05)
        && near(a.posX[1],3.95)
        && near(a.velX[0],0.1)
        && near(a.velX[1],-0.1)
        && near(pe,0.0)
        && near(ke,0.000100782503191)
        && dynamics.getStepCount()==1;
}
bool testRestoreAfterCalculatorFailure() {
    System system=makeSystem(0.0,2.0,1.0,-1.0);
    Calculator calculator(0.0,3.0,8.0,1.0);
    Dynamics dynamics(calculator);
    double pe=0.0,ke=0.0;
    if (!dynamics.initialize(system,&pe,&ke)) return false;
    const AtomData& before=system.data();
    const std::vector<double> px=before.posX;
    const std::vector<double> py=before.posY;
    const std::vector<double> pz=before.posZ;
    const std::vector<double> fx=before.forceX;
    const std::vector<double> fy=before.forceY;
    const std::vector<double> fz=before.forceZ;
    if (dynamics.step(system,1.0,&pe,&ke)) return false;
    const AtomData& after=system.data();
    return same(after.posX,px)
        && same(after.posY,py)
        && same(after.posZ,pz)
        && same(after.forceX,fx)
        && same(after.forceY,fy)
        && same(after.forceZ,fz)
        && dynamics.getStepCount()==0;
}
bool testNeighborListAfterRestore() {
    System system=makeSystem(0.0,2.0,1.0,-1.0);
    Calculator calculator(0.0,3.0,8.0,1.0);
    Dynamics dynamics(calculator);
    double pe=0.0,ke=0.0;
    if (!dynamics.initialize(system,&pe,&ke)) return false;
    if (dynamics.step(system,1.0,&pe,&ke)) return false;
    AtomData& atoms=system.data();
    atoms.velX[0]=0.1;
    atoms.velX[1]=-0.1;
    if (!dynamics.step(system,0.1,&pe,&ke)) return false;
    return near(atoms.posX[0],0.01)
        && near(atoms.posX[1],1.99)
        && dynamics.getStepCount()==1
        && std::isfinite(pe)
        && std::isfinite(ke);
}
int main() {
    int pass=0,fail=0;
    report("Velocity Verlet successful step",testSuccessfulStep(),pass,fail);
    report("Calculator failure restores System state",testRestoreAfterCalculatorFailure(),pass,fail);
    report("NeighborList remains usable after restore",testNeighborListAfterRestore(),pass,fail);
    std::printf("\nDynamics tests: %d PASS, %d FAIL\n",pass,fail);
    return fail==0?0:1;
}