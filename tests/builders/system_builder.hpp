#pragma once

#include "tests/config/test_config.hpp"
#include "include/core/system.hpp"

namespace cb::test {

class SystemBuilder {
public:
    explicit SystemBuilder(const TestConfig& config);
    System build() const;
private:
    TestConfig config_;
};
}