#pragma once
#include "include/core/command_queue.hpp"
#include "include/core/dynamics.hpp"
#include <cstdint>
#include <limits>
#include <vector>
namespace cb {
enum class SessionState : uint8_t {
    Uninitialized,
    Ready,
    Running,
    Paused,
    SynchronizationError
};
class SimulationSession {
public:
    SimulationSession(System& system, Dynamics& dynamics);
    bool initialize(double* potentialEnergy, double* kineticEnergy);
    uint64_t queueAddAtom(uint16_t Z, double mass, const Vec3& position, const Vec3& velocity = {}, double charge = 0.0);
    uint64_t queueRemoveAtom(uint64_t atomId);
    bool processPendingCommands(double* potentialEnergy, double* kineticEnergy);
    bool retrySynchronization(double* potentialEnergy, double* kineticEnergy);
    bool advance(double dt, double* potentialEnergy, double* kineticEnergy);
    void start() noexcept;
    void pause() noexcept;
    void stop() noexcept;
    SessionState getState() const noexcept;
    uint64_t getStepCount() const noexcept;
    const std::vector<CommandResult>& getLastCommandResults() const noexcept;
    size_t pendingCommandCount() const;
private:
    System& system_;
    Dynamics& dynamics_;
    CommandQueue commands_;
    SessionState state_ = SessionState::Uninitialized;
    bool initialized_ = false;
    double potentialEnergy_ = std::numeric_limits<double>::quiet_NaN();
    double kineticEnergy_ = std::numeric_limits<double>::quiet_NaN();
    std::vector<CommandResult> lastCommandResults_;
    bool executeCommands();
    bool synchronize(double* potentialEnergy, double* kineticEnergy);
};
}