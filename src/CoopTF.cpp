#include "CoopTF.h"
#include "SubChain.h"
#include <cmath>

CoopTF::CoopTF(CoopTFParameters parameters)
    : Protein(parameters.interactionRadius, parameters.width), parameters_(parameters) {
    for (double rate : {parameters_.bindNsRate, parameters_.unbindNsRate, parameters_.unbindSRate,
                        parameters_.slideRate, parameters_.switchRate, parameters_.bindSRate.value_or(0.0)}) {
        if (!std::isfinite(rate) || rate < 0) {
            throw std::invalid_argument("CoopTF rates must be finite and nonnegative.");
        }
    }
    if (!(0 <= parameters_.thetaB && parameters_.thetaB <= 1 &&
          0 <= parameters_.thetaS && parameters_.thetaS <= 1) ||
        !std::isfinite(parameters_.w) || parameters_.w <= 0) {
        throw std::invalid_argument("CoopTF requires theta_b and theta_s in [0, 1] and finite w > 0.");
    }
    if (width_ <= 0 || transition_dependency_radius_ < 2) {
        throw std::invalid_argument("CoopTF requires positive width and interaction radius of at least 2.");
    }
}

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
        if (width_ >= n - nodeId) {
            return 0.0;
        }

        if (!(chain[nodeId + width_]->getCurrentState().isFree())) {
            return 0.0;
        }
        
        return parameters_.slideRate;
    }

    if (edit.type == EditType::SLIDE_LEFT) {
        if (nodeId - 1 < 0) {
            return 0.0;
        }

        if (!(chain[nodeId - 1]->getCurrentState().isFree())) {
            return 0.0;
        }

        return parameters_.slideRate;
    }

    return 0.0;
}

static bool hasRightNeighbor(const std::vector<std::unique_ptr<SubChain>>& chain, int nodeId, int width, int degree) {
    int n = static_cast<int>(chain.size());
    if (static_cast<long long>(width) + degree - 1 >= n - nodeId) {
        return false;
    }
    return !chain[nodeId + width + degree - 1]->getCurrentState().isFree();
}

static bool hasLeftNeighbor(const std::vector<std::unique_ptr<SubChain>>& chain, int nodeId, int degree) {
    if (nodeId - degree < 0) {
        return false;
    }
    return !chain[nodeId - degree]->getCurrentState().isFree();
}

double CoopTF::rateCoef(
    const State&,
    const Edit& edit,
    const std::vector<std::unique_ptr<SubChain>>& chain,
    int nodeId
) const {
    switch (edit.type) {
        case EditType::BIND_NS:
        case EditType::UNBIND_NS: {
            int m =
                hasRightNeighbor(chain, nodeId, width_, 1) +
                hasLeftNeighbor(chain, nodeId, 1);

            if (edit.type == EditType::BIND_NS) {
                return std::pow(parameters_.w, parameters_.thetaB * m);
            }

            return std::pow(parameters_.w, -(1.0 - parameters_.thetaB) * m);
        }

        case EditType::SLIDE_RIGHT: {
            int n_broken =
                hasLeftNeighbor(chain, nodeId, 1);

            int n_formed =
                hasRightNeighbor(chain, nodeId, width_, 2);

            return std::pow(
                parameters_.w,
                parameters_.thetaS * n_formed -
                (1.0 - parameters_.thetaS) * n_broken
            );
        }

        case EditType::SLIDE_LEFT: {
            int n_broken =
                hasRightNeighbor(chain, nodeId, width_, 1);

            int n_formed =
                hasLeftNeighbor(chain, nodeId, 2);

            return std::pow(
                parameters_.w,
                parameters_.thetaS * n_formed -
                (1.0 - parameters_.thetaS) * n_broken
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
    if (sequence.empty() && requiresSequence()) {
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
            return rateCoef(currentState, edit, chain, nodeId) * parameters_.bindNsRate;

        case EditType::BIND_S: {
            const double rate = sequence.empty() ? *parameters_.bindSRate : sequence.at(nodeId);
            if (!std::isfinite(rate) || rate < 0.0f) {
                throw std::invalid_argument("CoopTF specific binding rates must be finite and nonnegative.");
            }
            return rate;
        }

        case EditType::UNBIND_NS:
            return rateCoef(currentState, edit, chain, nodeId) * parameters_.unbindNsRate;

        case EditType::UNBIND_S:
            return parameters_.unbindSRate;

        case EditType::SWITCH_SIDE:
            return parameters_.switchRate;

        default:
            return 0.0;
    }
}
