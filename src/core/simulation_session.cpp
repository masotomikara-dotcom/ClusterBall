#include "include/core/simulation_session.hpp"
#include <limits>
#include <utility>
namespace cb {
SimulationSession::SimulationSession(System& system, Dynamics& dynamics) : system_(system), dynamics_(dynamics) {}
bool SimulationSession::executeCommands() {
    CommandBatchResult result = commands_.executePending(system_);
    const bool changed = result.changed;
    lastCommandResults_ = std::move(result.commands);
    return changed;
}
bool SimulationSession::synchronize(double* potentialEnergy, double* kineticEnergy) {
    double pe = std::numeric_limits<double>::quiet_NaN();
    double ke = std::numeric_limits<double>::quiet_NaN();
    if (!dynamics_.synchronizeAfterMutation(system_, &pe, &ke)) {
        state_ = SessionState::SynchronizationError;
        return false;
    }
    potentialEnergy_ = pe;
    kineticEnergy_ = ke;
    *potentialEnergy = pe;
    *kineticEnergy = ke;
    if (state_ == SessionState::SynchronizationError) state_ = SessionState::Paused;
    return true;
}
bool SimulationSession::initialize(double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    *kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    if (initialized_) return false;
    executeCommands();
    double pe = 0.0;
    double ke = 0.0;
    if (!dynamics_.initialize(system_, &pe, &ke)) {
        state_ = SessionState::SynchronizationError;
        return false;
    }
    initialized_ = true;
    state_ = SessionState::Ready;
    potentialEnergy_ = pe;
    kineticEnergy_ = ke;
    *potentialEnergy = pe;
    *kineticEnergy = ke;
    return true;
}
uint64_t SimulationSession::queueAddAtom(uint16_t Z, double mass, const Vec3& position, const Vec3& velocity, double charge) {
    return commands_.enqueueAddAtom(Z, mass, position, velocity, charge);
}
uint64_t SimulationSession::queueRemoveAtom(uint64_t atomId) {
    return commands_.enqueueRemoveAtom(atomId);
}
bool SimulationSession::processPendingCommands(double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = potentialEnergy_;
    *kineticEnergy = kineticEnergy_;
    if (state_ == SessionState::Uninitialized) {
        executeCommands();
        return true;
    }
    const bool changed = executeCommands();
    if (!changed) return state_ != SessionState::SynchronizationError;
    if (!initialized_) return true;
    return synchronize(potentialEnergy, kineticEnergy);
}
bool SimulationSession::retrySynchronization(double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    *kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    executeCommands();
    double pe = 0.0;
    double ke = 0.0;
    const bool success = initialized_
        ? dynamics_.synchronizeAfterMutation(system_, &pe, &ke)
        : dynamics_.initialize(system_, &pe, &ke);
    if (!success) {
        state_ = SessionState::SynchronizationError;
        return false;
    }
    initialized_ = true;
    state_ = SessionState::Paused;
    potentialEnergy_ = pe;
    kineticEnergy_ = ke;
    *potentialEnergy = pe;
    *kineticEnergy = ke;
    return true;
}
bool SimulationSession::advance(double dt, double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    *kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    if (state_ != SessionState::Running || !initialized_) return false;
    if (!processPendingCommands(potentialEnergy, kineticEnergy)) return false;
    if (state_ != SessionState::Running) return false;
    if (!dynamics_.step(system_, dt, potentialEnergy, kineticEnergy)) {
        state_ = SessionState::Paused;
        return false;
    }
    potentialEnergy_ = *potentialEnergy;
    kineticEnergy_ = *kineticEnergy;
    return true;
}
void SimulationSession::start() noexcept {
    if (state_ == SessionState::Ready || state_ == SessionState::Paused) state_ = SessionState::Running;
}
void SimulationSession::pause() noexcept {
    if (state_ == SessionState::Running) state_ = SessionState::Paused;
}
void SimulationSession::stop() noexcept {
    pause();
}
SessionState SimulationSession::getState() const noexcept {
    return state_;
}
uint64_t SimulationSession::getStepCount() const noexcept {
    return dynamics_.getStepCount();
}
const std::vector<CommandResult>& SimulationSession::getLastCommandResults() const noexcept {
    return lastCommandResults_;
}
size_t SimulationSession::pendingCommandCount() const {
    return commands_.pendingCount();
}
}