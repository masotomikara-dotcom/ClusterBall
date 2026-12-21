#include "include/core/element_database.hpp"
#include "include/core/semf.hpp"
#include <algorithm>
#include <iterator>
#include <utility>

namespace cb {
namespace {
const ElementData ELEMENTS[] = {
#include "element_database_data.inc"
};
}
bool ElementDatabase::get(uint8_t Z, uint8_t N, ElementData& out) const {
    out = {};
    const auto key = std::make_pair(Z, N);
    const auto it = std::lower_bound(
        std::begin(ELEMENTS),
        std::end(ELEMENTS),
        key,
        [](const ElementData& item, const auto& value) {
            if (item.Z != value.first) return item.Z < value.first;
            return item.N < value.second;
        }
    );
    if (it == std::end(ELEMENTS) || it->Z != Z || it->N != N) return false;
    out = *it;
    if (out.hasMass) return true;
    double estimatedMass = 0.0;
    if (calculateSEMF(Z, N, estimatedMass)) {
        out.mass = estimatedMass;
        out.hasMass = true;
        out.hasUncertainty = false;
        out.uncertainty = 0.0;
        out.source = MassSource::SemiEmpirical;
    }
    return true;
}
} // namespace cb