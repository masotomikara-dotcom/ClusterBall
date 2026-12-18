#include "include/core/command_queue.hpp"
#include <limits>
#include <stdexcept>
namespace cb {
uint64_t CommandQueue::enqueue(Command command) {
    std::lock_guard<std::mutex> lock(mutex_);
    if (sequenceExhausted_) throw std::overflow_error("Command sequence exhausted");
    command.sequence = nextSequence_;
    pending_.push_back(command);
    const uint64_t sequence = nextSequence_;
    if (nextSequence_ == std::numeric_limits<uint64_t>::max()) sequenceExhausted_ = true;
    else ++nextSequence_;
    return sequence;
}
uint64_t CommandQueue::enqueueAddAtom(uint16_t Z, double mass, const Vec3& position, const Vec3& velocity, double charge) {
    Command command;
    command.type = CommandType::AddAtom;
    command.Z = Z;
    command.mass = mass;
    command.position = position;
    command.velocity = velocity;
    command.charge = charge;
    return enqueue(command);
}
uint64_t CommandQueue::enqueueRemoveAtom(uint64_t atomId) {
    Command command;
    command.type = CommandType::RemoveAtom;
    command.atomId = atomId;
    return enqueue(command);
}
CommandBatchResult CommandQueue::executePending(System& system) {
    CommandBatchResult result;
    std::deque<Command> batch;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        result.commands.reserve(pending_.size());
        batch.swap(pending_);
    }
    for (const Command& command : batch) {
        CommandResult commandResult;
        commandResult.sequence = command.sequence;
        commandResult.type = command.type;
        if (command.type == CommandType::AddAtom) {
            try {
                commandResult.atomId = system.addAtom(command.Z, command.mass, command.position, command.velocity, command.charge);
                commandResult.status = CommandStatus::Applied;
                result.changed = true;
            } catch (...) {
                commandResult.status = CommandStatus::Rejected;
                result.failed = true;
            }
        } else {
            if (system.removeAtom(command.atomId)) {
                commandResult.status = CommandStatus::Applied;
                commandResult.atomId = command.atomId;
                result.changed = true;
            } else {
                commandResult.status = CommandStatus::NotFound;
                commandResult.atomId = command.atomId;
                result.failed = true;
            }
        }
        result.commands.push_back(commandResult);
    }
    return result;
}
size_t CommandQueue::pendingCount() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return pending_.size();
}
}