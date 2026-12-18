#include <cstdio>
#include <cmath>
#include "include/core/boundary_conditions.hpp"
using namespace cb;
constexpr double TOL=1e-10;

bool close(double a,double b) {
    return std::abs(a-b)<=TOL;
}
bool closeVec(const Vec3& a,const Vec3& b) {
    return close(a.x,b.x)&&close(a.y,b.y)&&close(a.z,b.z);
}
void report(const char* name,bool result,int& passed,int& failed) {
    std::printf("[%s] %s\n",result ? "PASS" : "FAIL",name);
    if (result) ++passed;
    else ++failed;
}
int main() {
    int passed=0,failed=0;
    const Boundary periodic{BoundaryMode::Periodic,{10.0,12.0,14.0}};
    const Boundary isolated{};
    report("MIC ordinary displacement",
        closeVec(BoundaryConditions::minimumImage({2.0,3.0,4.0},periodic),{2.0,3.0,4.0}),passed,failed);
    report("MIC X boundary crossing",
        closeVec(BoundaryConditions::minimumImage({9.0,0.0,0.0},periodic),{-1.0,0.0,0.0}),passed,failed);
    report("MIC negative X boundary crossing",
        closeVec(BoundaryConditions::minimumImage({-9.0,0.0,0.0},periodic),{1.0,0.0,0.0}),passed,failed);
    report("MIC Y boundary crossing",
        closeVec(BoundaryConditions::minimumImage({0.0,11.0,0.0},periodic),{0.0,-1.0,0.0}),passed,failed);
    report("MIC Z boundary crossing",
        closeVec(BoundaryConditions::minimumImage({0.0,0.0,13.0},periodic),{0.0,0.0,-1.0}),passed,failed);
    report("MIC multi-axis crossing",
        closeVec(BoundaryConditions::minimumImage({9.0,-11.0,13.0},periodic),{-1.0,1.0,-1.0}),passed,failed);
    report("MIC multiple box lengths",
        closeVec(BoundaryConditions::minimumImage({31.0,-25.0,43.0},periodic),{1.0,-1.0,1.0}),passed,failed);
    {
        const Vec3 r=BoundaryConditions::minimumImage({5.0,6.0,7.0},periodic);
        report("MIC half-box magnitude",
            close(std::abs(r.x),5.0)&&close(std::abs(r.y),6.0)&&close(std::abs(r.z),7.0),passed,failed);
    }
    report("MIC isolated unchanged",
        closeVec(BoundaryConditions::minimumImage({31.0,-25.0,43.0},isolated),{31.0,-25.0,43.0}),passed,failed);
    report("Wrap position inside box",
        closeVec(BoundaryConditions::wrap({2.0,3.0,4.0},periodic),{2.0,3.0,4.0}),passed,failed);
    report("Wrap exact upper boundary",
        closeVec(BoundaryConditions::wrap({10.0,12.0,14.0},periodic),{0.0,0.0,0.0}),passed,failed);
    report("Wrap negative coordinates",
        closeVec(BoundaryConditions::wrap({-1.0,-13.0,-15.0},periodic),{9.0,11.0,13.0}),passed,failed);
    report("Wrap multiple box lengths",
        closeVec(BoundaryConditions::wrap({31.0,-25.0,43.0},periodic),{1.0,11.0,1.0}),passed,failed);
    report("Wrap isolated unchanged",
        closeVec(BoundaryConditions::wrap({-31.0,25.0,43.0},isolated),{-31.0,25.0,43.0}),passed,failed);
    std::printf("\nBoundaryConditions: %d PASS, %d FAIL\n",passed,failed);
    return failed==0 ? 0 : 1;
}