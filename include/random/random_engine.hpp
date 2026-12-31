#pragma once
#include <cstdint>

namespace cb {
constexpr std::uint64_t DEFAULT_RANDOM_SEED = 0xCB202612ULL;
class RandomEngine {
public:
    void seed(std::uint64_t value) noexcept;
    std::uint64_t next() noexcept;
    double uniformOpen() noexcept;
private:
    std::uint64_t state_[4]{};
};
class NormalSampler {
public:
    explicit NormalSampler(const RandomEngine& source) noexcept;
    double sample() noexcept;
    void commit(RandomEngine& target) const noexcept;
private:
    RandomEngine engine_;
    bool hasSpare_ = false;
    double spare_ = 0.0;
};
}