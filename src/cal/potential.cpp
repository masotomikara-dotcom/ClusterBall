#include <include/cal/potential.hpp>
#include <stdio.h>
#include <math.h>
namespace cb{
double lennardJones(double r,double epsilon,double sigma) {
    if (!isfinite(r) || !isfinite(epsilon) || !isfinite(sigma) || r<=0.0 || epsilon<0.0 || sigma<=0.0) return NAN;
    const double sr2=(sigma/r)*(sigma/r);
    const double sr6=sr2*sr2*sr2;
    return 4.0*epsilon*(sr6*sr6-sr6);
}
double lennardJonesForce(double r,double epsilon,double sigma) {
    if (!isfinite(r) || !isfinite(epsilon) || !isfinite(sigma) || r<=0.0 || epsilon<0.0 || sigma<=0.0) return NAN;
    const double sr2=(sigma/r)*(sigma/r);
    const double sr6=sr2*sr2*sr2;
    return (24.0*epsilon/r)*(2.0*sr6*sr6-sr6);
}
void lennardJonesForce3D(double dx,double dy,double dz,double epsilon,double sigma,double* fx,double* fy,double* fz) {
    const double r=sqrt(dx*dx+dy*dy+dz*dz);
    const double f=lennardJonesForce(r,epsilon,sigma);
    if (!isfinite(f)) {
        *fx=*fy=*fz=NAN;
        return;
    }
    *fx=f*dx/r;
    *fy=f*dy/r;
    *fz=f*dz/r;
}
}