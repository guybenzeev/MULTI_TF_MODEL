#include "CoopTF.h"
#include "SubChain.h"
#include <cmath>

double CoopTF::slideRate(
    const State& currentState,
    const Edit& edit,
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId
) const {
    int n = static_cast<int>(chain.size());

    if (!currentState.isBoundNs()) {
        return 0.0;
    }

    if (edit.type == EditType::SLIDE_RIGHT) {
        if (nodeId + width_ >= n) {
            return 0.0;
        }

        if (!(chain[nodeId + width_]->getCurrentState().isFree())) {
            return 0.0;
        }
        
        return sliding_rate_;
    }

    if (edit.type == EditType::SLIDE_LEFT) {
        if (nodeId - 1 < 0) {
            return 0.0;
        }

        if (!(chain[nodeId - 1]->getCurrentState().isFree())) {
            return 0.0;
        }

        return sliding_rate_;
    }

    return 0.0;
}

static bool hasRightNeighbor(const std::vector<std::unique_ptr<SubChain>>& chain, int nodeId, int width, int degree) {
    int n = static_cast<int>(chain.size());
    if (nodeId + width + degree - 1 >= n) {
        return false;
    }
    return !chain[nodeId + width + degree - 1]->getCurrentState().isFree();
}

static bool hasLeftNeighbor(const std::vector<std::unique_ptr<SubChain>>& chain, int nodeId, int width, int degree) {
    int n = static_cast<int>(chain.size());
    if (nodeId - degree < 0) {
        return false;
    }
    return !chain[nodeId - degree]->getCurrentState().isFree();
}

double CoopTF::rateCoef(
    const State& currentState,
    const Edit& edit,
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId
) const {
    switch (edit.type) {
        case EditType::BIND_NS:
        case EditType::UNBIND_NS: {
            int m =
                hasRightNeighbor(chain, nodeId, width_, 1) +
                hasLeftNeighbor(chain, nodeId, width_, 1);

            if (edit.type == EditType::BIND_NS) {
                return std::pow(w, theta_b * m);
            }

            return std::pow(w, -(1.0 - theta_b) * m);
        }

        case EditType::SLIDE_RIGHT: {
            int n_broken =
                hasLeftNeighbor(chain, nodeId, width_, 1);

            int n_formed =
                hasRightNeighbor(chain, nodeId, width_, 2);

            return std::pow(
                w,
                theta_s * n_formed -
                (1.0 - theta_s) * n_broken
            );
        }

        case EditType::SLIDE_LEFT: {
            int n_broken =
                hasRightNeighbor(chain, nodeId, width_, 1);

            int n_formed =
                hasLeftNeighbor(chain, nodeId, width_, 2);

            return std::pow(
                w,
                theta_s * n_formed -
                (1.0 - theta_s) * n_broken
            );
        }

        default:
            return 1.0;
    }
}

double CoopTF::computeRate(
    const State& currentState,
    const Edit& edit,
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId,
    const std::vector<float>& sequence
) const {
    if (sequence.empty()) {
        throw std::invalid_argument("CoopTF requires a per-site sequence.");
    }
    switch (edit.type) {
        case EditType::SLIDE_RIGHT:
        case EditType::SLIDE_LEFT:
            return rateCoef(currentState, edit, chain, nodeId) * slideRate(currentState, edit, chain, nodeId);

        case EditType::BIND_NS:
            if (noOnBinding) {
                return 0.0;
            }
            if (!checkForSpaceToBind(chain, nodeId)) {
                return 0.0;
            }
            return rateCoef(currentState, edit, chain, nodeId) * bind_ns_rate_;

        case EditType::BIND_S: {
            const float rate = sequence.at(nodeId);
            if (!std::isfinite(rate) || rate < 0.0f) {
                throw std::invalid_argument("CoopTF specific binding rates must be finite and nonnegative.");
            }
            return rate;
        }

        case EditType::UNBIND_NS:
            return rateCoef(currentState, edit, chain, nodeId) * unbind_ns_rate_;

        case EditType::UNBIND_S:
            return unbind_s_rate_;

        case EditType::SWITCH_SIDE:
            return switch_side_rate_;

        default:
            return 0.0;
    }
}
