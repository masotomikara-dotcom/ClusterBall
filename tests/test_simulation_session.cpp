#include <cstdio>
#include "include/core/simulation_session.hpp"
#include "include/cal/calculator.hpp"
using namespace cb;
int main() {
    System system;
    system.addAtom(1, 1.008, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}); 
    system.addAtom(1, 1.008, {4.0, 0.0, 0.0}, {0.0, 0.0, 0.0});
    Calculator calculator(0.5, 3.0, 8.0, 1.0);
    Dynamics dynamics(calculator);
    SimulationSession session(system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    if (!session.initialize(&pe, &ke) || session.getState() != SessionState::Ready) return 1;
    session.start();
    const uint64_t addSequence = session.queueAddAtom(1, 1.008, {9.0, 0.0, 0.0}, {0.0, 0.0, 0.0});
    if (addSequence != 1 || !session.advance(0.001, &pe, &ke)) return 2;
    if (system.size() != 3 || system.data().id[2] != 3 || session.getStepCount() != 1) return 3;
    session.queueRemoveAtom(2);
    if (!session.advance(0.001, &pe, &ke)) return 4;
    if (system.size() != 2 || system.data().id[0] != 1 || system.data().id[1] != 3 || session.getStepCount() != 2) return 5;
    session.stop();
    if (session.getState() != SessionState::Paused) return 6;
    const AtomData& data = system.data();
    const Vec3 overlapPosition{data.posX[0], data.posY[0], data.posZ[0]};
    const uint64_t badAddSequence = session.queueAddAtom(1, 1.008, overlapPosition);
    if (badAddSequence != 3) return 7;
    if (session.processPendingCommands(&pe, &ke)) return 8;
    if (session.getState() != SessionState::SynchronizationError || system.size() != 3 || system.data().id[2] != 4) return 9;
    session.queueRemoveAtom(4);
    if (!session.retrySynchronization(&pe, &ke)) return 10;
    if (session.getState() != SessionState::Paused || system.size() != 2) return 11;
    session.start();
    if (!session.advance(0.001, &pe, &ke)) return 12;
    if (session.getStepCount() != 3 || session.getState() != SessionState::Running) return 13;
    std::printf("[PASS] SimulationSession command boundary and recovery\n");
    return 0;
}