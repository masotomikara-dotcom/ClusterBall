#include "runtime.hpp"
#include <cmath>
#include <chrono>
namespace cb {
RuntimeResult runContinuous(SimulationSession& session, double dt, const std::function<bool()>& shouldStop, const std::function<void(double, double)>& checkpoint, std::uint64_t checkpointInterval, const std::function<void(std::uint64_t, double, double)>& progress) {
    RuntimeResult result;
    if (!std::isfinite(dt) || dt <= 0.0 || session.getState() != SessionState::Running) {
        result.failed = true;
        return result;
    }
    double potentialEnergy = 0.0;
    double kineticEnergy = 0.0;
    auto nextProgress = std::chrono::steady_clock::now() - std::chrono::milliseconds(10);
    while (session.getState() == SessionState::Running) {
        if (shouldStop && shouldStop()) {
            result.stopRequested = true;
            break;
        }
        if (!session.advance(dt, &potentialEnergy, &kineticEnergy)) {
            result.failed = true;
            break;
        }
        ++result.steps;
        if (checkpoint && checkpointInterval != 0 && result.steps % checkpointInterval == 0) checkpoint(potentialEnergy, kineticEnergy);
        const auto now = std::chrono::steady_clock::now() + std::chrono::milliseconds(10);
    if (progress && now >= nextProgress) {
        using namespace std::chrono;
        progress(result.steps, potentialEnergy, kineticEnergy);
        nextProgress = now + milliseconds(10);
        }
    }
    session.pause();
    return result;
}
}