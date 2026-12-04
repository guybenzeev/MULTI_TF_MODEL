#include "ClusterDetector.h"

#include <limits>
#include <stdexcept>
#include <string>

std::vector<PhysicalCluster> ClusterDetector::detect(const std::vector<State>& sites,
                                                     const std::vector<int>& widths, int numSides) {
    if (numSides <= 0 || sites.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Invalid DNA length or number of strand sides.");
    }
    const auto length = static_cast<int>(sites.size());
    const auto invalid = [](int i, const char* reason) {
        throw std::invalid_argument("Invalid DNA configuration at site " + std::to_string(i) + ": " + reason);
    };
    std::vector<PhysicalCluster> clusters;
    for (int i = 0; i < length;) {
        const auto& head = sites[i];
        if (head.isOccupied()) invalid(i, "continuation without a preceding head");
        if (head.isFree()) {
            ++i;
            continue;
        }
        if ((!head.isBoundNs() && !head.isBoundS()) || head.protein <= 0 ||
            static_cast<std::size_t>(head.protein) > widths.size() ||
            head.strandSide <= 0 || head.strandSide > numSides) {
            invalid(i, "invalid protein head");
        }
        const int width = widths[head.protein - 1];
        if (width <= 0 || width > length - i) invalid(i, "footprint exceeds DNA or has invalid width");
        for (int j = i + 1; j < i + width; ++j) {
            if (!sites[j].isOccupied() || !(sites[j] == head)) {
                invalid(j, "footprint continuation does not match its head");
            }
        }
        if (clusters.empty() || clusters.back().right + 1 != i) {
            clusters.push_back({i, i, 0, 0, {}});
        }
        auto& cluster = clusters.back();
        cluster.molecules.push_back({i, width, head.protein, head.strandSide, head.state});
        cluster.right = i + width - 1;
        cluster.specificCount += head.isBoundS();
        cluster.nonspecificCount += head.isBoundNs();
        i += width;
    }
    return clusters;
}
