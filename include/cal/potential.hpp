#ifndef CLUSTERBALL_POTENTIAL_HPP
#define CLUSTERBALL_POTENTIAL_HPP
namespace cb {
double lennardJones(double r,double epsilon,double sigma);
double lennardJonesForce(double r,double epsilon,double sigma);
void lennardJonesForce3D(double dx,double dy,double dz,double epsilon,double sigma,double* fx,double* fy,double* fz);
}
#endif