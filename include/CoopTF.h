#pragma once

#include <memory>
#include <vector>

#include "Protein.h"

/**
 * @file CoopTF.h
 * @brief Declares the first built-in protein kinetic model.
 */

/**
 * @class CoopTF
 * @brief Three-site protein with the Protein A transition-rate constants.
 */
class   CoopTF : public Protein {
private: 
    const double sliding_rate_ = 2;    /**< Left/right sliding rate. */
    const double switch_side_rate_ = 0.1; /**< Strand-side switching rate. */
    const double bind_ns_rate_ = 0.1;    /**< Non-specific binding rate. */
    const double unbind_ns_rate_ = 1;  /**< Non-specific unbinding rate. */
    const double unbind_s_rate_ = 0.1;  /**< Specific unbinding rate. */

    const double theta_b = 1.0; /**< Non-specific cooperative binding coefficient. */
    const double theta_s = 0.5; /**< Non-specific cooperative unbinding coefficient. */
    const double w = 1.0; /**< Cooperation constant. */

protected:
    /**
     * @brief Computes a sliding transition rate.
     * @param currentState State at the protein head.
     * @param edit Proposed left or right slide.
     * @param chain Complete strand configuration.
     * @param nodeId Zero-based protein-head index.
     * @return Sliding rate, or zero when movement is blocked.
     */
    double slideRate(
        const State& currentState,
        const Edit& edit,
        const std::vector<std::unique_ptr<SubChain>>& chain,
        int nodeId
    ) const;

    double rateCoef(
        const State& currentState,
        const Edit& edit,
        const std::vector<std::unique_ptr<SubChain>>& chain,
        int nodeId
    ) const;

public:
    /** @brief Constructs CoopTF with radius 2 and width 1. */
    CoopTF()
        : Protein(2, 1)
    {
        if (transition_dependency_radius_ < 2) {
            throw std::invalid_argument("CoopTF requires a transition dependency radius of at least 2.");
        }
    }

    std::unique_ptr<Protein> clone() const override {
        return cloneModel<CoopTF>();
    }

    bool requiresSequence() const override { return true; }

    /** @copydoc Protein::computeRate */
    double computeRate(
        const State& currentState,
        const Edit& edit,
        const std::vector<std::unique_ptr<SubChain>>& chain,
        int nodeId,
        const std::vector<float>& sequence = {}
    ) const override;
};
