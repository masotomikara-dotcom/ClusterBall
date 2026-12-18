#pragma once
#include "include/core/system.hpp"
#include <cstddef>
#include <cstdint>
#include <deque>
#include <mutex>
#include <vector>
namespace cb {
enum class CommandType : uint8_t {
    AddAtom,
    RemoveAtom
};
enum class CommandStatus : uint8_t {
    Applied,
    NotFound,
    Rejected
};
struct CommandResult {
    uint64_t sequence = 0;
    CommandType type = CommandType::AddAtom;
    CommandStatus status = CommandStatus::Rejected;
    uint64_t atomId = 0;
};
struct CommandBatchResult {
    std::vector<CommandResult> commands;
    bool changed = false;
    bool failed = false;
};
class CommandQueue {
public:
    uint64_t enqueueAddAtom(uint16_t Z, double mass, const Vec3& position, const Vec3& velocity = {}, double charge = 0.0);
    uint64_t enqueueRemoveAtom(uint64_t atomId);
    CommandBatchResult executePending(System& system);
    size_t pendingCount() const;
private:
    struct Command {
        uint64_t sequence = 0;
        CommandType type = CommandType::AddAtom;
        uint64_t atomId = 0;
        uint16_t Z = 0;
        double mass = 0.0;
        Vec3 position{};
        Vec3 velocity{};
        double charge = 0.0;
    };
    mutable std::mutex mutex_;
    std::deque<Command> pending_;
    uint64_t nextSequence_ = 1;
    bool sequenceExhausted_ = false;
    uint64_t enqueue(Command command);
};
}