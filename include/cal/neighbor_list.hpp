#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>
#include "include/core/system.hpp"
namespace cb {
struct NeighborPair {
    std::uint32_t i;
    std::uint32_t j;
};
class NeighborList {
public:
    NeighborList(double rCut, double rSkin);
    void build(const System& system);
    bool needsRebuild(const System& system) const;
    const std::vector<NeighborPair>& getPairs() const;
    std::uint64_t getRebuildCount() const noexcept;
    double getCutoff() const;
    double getSkin() const;
private:
    double rCut_;
    double rSkin_;
    double listRadius_;
    double listRadius2_;
    std::vector<NeighborPair> pairs_;
    std::vector<double> refX_, refY_, refZ_;
    std::size_t atomCount_ = 0;
    std::uint64_t structureVersion_ = 0;
    std::uint64_t rebuildCount_ = 0;
    bool built_ = false;
    void buildBruteForce(const System& system);
    void saveReferencePositions(const System& system);
};
}