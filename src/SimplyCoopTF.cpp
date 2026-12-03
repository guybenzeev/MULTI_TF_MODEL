#include "SimplyCoopTF.h"
#include "SubChain.h"

double SimplyCoopTF::slideRate(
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

double SimplyCoopTF::rateCoef(
    const State& currentState,
    const Edit& edit,
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId
) const {
    double coef = 1.0;
    if (edit.type == EditType::BIND_NS) {
        if (hasRightNeighbor(chain, nodeId, width_, 1)) {
            coef *= coop_bind_ns_coeff_;
        }
        if (hasLeftNeighbor(chain, nodeId, width_, 1)) {
            coef *= coop_bind_ns_coeff_;
        }

        return coef;
    }

     if (edit.type == EditType::UNBIND_NS) {
        if (hasRightNeighbor(chain, nodeId, width_, 1)) {
            coef *= coop_unbind_ns_coeff_;
        }
        if (hasLeftNeighbor(chain, nodeId, width_, 1)) {
            coef *= coop_unbind_ns_coeff_;
        }

        return coef;
    }
    
     if (edit.type == EditType::SLIDE_RIGHT) {
        if (hasLeftNeighbor(chain, nodeId, width_, 1)) {
            coef *= coop_slide_out_coeff_;
        }
        if( hasRightNeighbor(chain, nodeId, width_, 2)) {
            coef *= coop_slide_in_coeff_;
        }

        return coef;
    } 
     if (edit.type == EditType::SLIDE_LEFT) {
        if (hasRightNeighbor(chain, nodeId, width_, 1)) {
            coef *= coop_slide_out_coeff_;
        }
        if( hasLeftNeighbor(chain, nodeId, width_, 2)) {
            coef *= coop_slide_in_coeff_;
        }
        return coef;
    } 

    return 1.0;
}

double SimplyCoopTF::computeRate(
    const State& currentState,
    const Edit& edit,
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId,
    const std::vector<float>&
) const {
    switch (edit.type) {
        case EditType::SLIDE_RIGHT:
        case EditType::SLIDE_LEFT:
            return rateCoef(currentState, edit, chain, nodeId) * slideRate(currentState, edit, chain, nodeId);

        case EditType::BIND_NS:
            if (!checkForSpaceToBind(chain, nodeId)) {
                return 0.0;
            }
            return rateCoef(currentState, edit, chain, nodeId) * bind_ns_rate_;

        case EditType::BIND_S:
            return bind_s_rate_;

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
