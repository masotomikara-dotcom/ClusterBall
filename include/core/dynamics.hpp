#pragma once
#include "include/cal/calculator.hpp"
#include "include/core/system.hpp"
#include <cstdint>
#include <vector>
namespace cb {
class Dynamics {
public:
    explicit Dynamics(Calculator& calculator);
    bool initialize(System& system, double* potentialEnergy, double* kineticEnergy);
    bool synchronizeAfterMutation(System& system, double* potentialEnergy, double* kineticEnergy);
    bool step(System& system, double dt, double* potentialEnergy, double* kineticEnergy);
    void reset() noexcept;
    std::uint64_t getStepCount() const noexcept;
    void rollback(System& system);
private:
    Calculator& calculator_;
    System* initializedSystem_ = nullptr;
    std::size_t atomCount_ = 0;
    std::uint64_t structureVersion_ = 0;
    std::uint64_t stepCount_ = 0;
    bool ready_ = false;
    std::vector<double> posX_, posY_, posZ_;
    std::vector<double> forceX_, forceY_, forceZ_;
    std::vector<double> velocityX_, velocityY_, velocityZ_;
    bool validateState(const System& system) const;
    bool calculateKineticEnergy(const System& system, double* energy) const;
    void clearForces(System& system) noexcept;
    void saveState(const System& system);
    void restoreState(System& system);
};
}