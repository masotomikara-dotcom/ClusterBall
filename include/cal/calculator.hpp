#pragma once
#include <cstdint>
#include"include/core/system.hpp"
#include"include/cal/neighbor_list.hpp"
namespace cb {
class Calculator {
public:
    Calculator(double epsilon, double sigma, double rCut, double rSkin);
    bool calculate(System& system, double* totalEnergy); //const;
    std::uint64_t getNeighborRebuildCount() const noexcept;
private:
    double epsilon;
    double sigma;
    double sigma2;
    bool validParams;
    NeighborList neighborList;
};
}