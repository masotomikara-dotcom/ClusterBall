#include "include/random/random_engine.hpp"
#include <cmath>

namespace cb {
namespace {
constexpr double TWO_PI = 6.28318530717958647692;
std::uint64_t rotateLeft(std::uint64_t value, int shift) noexcept {
    return (value << shift) | (value >> (64 - shift));
}
std::uint64_t splitMix64(std::uint64_t& seed) noexcept {
    std::uint64_t value = (seed += 0x9E3779B97F4A7C15ULL);
    value = (value ^ (value >> 30)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31);
}
}
void RandomEngine::seed(std::uint64_t value) noexcept {
    for (std::uint64_t& state : state_) state = splitMix64(value);
}
std::uint64_t RandomEngine::next() noexcept {
    const std::uint64_t result = rotateLeft(state_[1] * 5ULL, 7) * 9ULL;
    const std::uint64_t temp = state_[1] << 17;
    state_[2] ^= state_[0];
    state_[3] ^= state_[1];
    state_[1] ^= state_[2];
    state_[0] ^= state_[3];
    state_[2] ^= temp;
    state_[3] = rotateLeft(state_[3], 45);
    return result;
}
double RandomEngine::uniformOpen() noexcept {
    return (static_cast<double>(next() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
NormalSampler::NormalSampler(const RandomEngine& source) noexcept : engine_(source) {}
double NormalSampler::sample() noexcept {
    if (hasSpare_) {
        hasSpare_ = false;
        return spare_;
    }
    const double u1 = engine_.uniformOpen();
    const double u2 = engine_.uniformOpen();
    const double radius = std::sqrt(-2.0 * std::log(u1));
    const double angle = TWO_PI * u2;
    spare_ = radius * std::sin(angle);
    hasSpare_ = true;
    return radius * std::cos(angle);
}
void NormalSampler::commit(RandomEngine& target) const noexcept {
    target = engine_;
}
}