#pragma once
#include <cstdint>

namespace cb {
enum class MassSource : uint8_t {
    Evaluated,
    Estimated,
    SemiEmpirical
};
struct ElementData {
    uint8_t Z = 0;
    uint8_t N = 0;
    uint16_t A = 0;
    double mass = 0.0; // u
    double uncertainty = 0.0; // u
    MassSource source = MassSource::Evaluated;
    bool hasMass = false;
    bool hasUncertainty = false;
};
class ElementDatabase {
public:
    ElementDatabase() = default;
    bool get(uint8_t Z, uint8_t N, ElementData& out) const;
};
} // namespace cb