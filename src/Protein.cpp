#include "Protein.h"
#include "SubChain.h"

bool Protein::checkForSpaceToBind(
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId
) const {
    if (nodeId < 0 || width_ <= 0 || static_cast<std::size_t>(nodeId) > chain.size() ||
        static_cast<std::size_t>(width_) > chain.size() - static_cast<std::size_t>(nodeId)) {
        return false;
    }
    for (int i = nodeId; i < nodeId + width_; ++i) {
        if (!chain[static_cast<std::size_t>(i)]->getCurrentState().isFree()) {
            return false;
        }
    }

    return true;
}
