#pragma once

#include <memory>
#include <vector>

#include "Protein.h"

/**
 * @file SimplyCoopTF.h
 * @brief Declares the first built-in protein kinetic model.
 */

/**
 * @class SimplyCoopTF
 * @brief Three-site protein with the Protein A transition-rate constants.
 */
class SimplyCoopTF : public Protein {
private: 
    const double sliding_rate_ = 0.5;    /**< Left/right sliding rate. */
    const double switch_side_rate_ = 0.1; /**< Strand-side switching rate. */
    const double bind_ns_rate_ = 0.03;    /**< Non-specific binding rate. */
    const double bind_s_rate_ = 0;     /**< Specific binding rate. */
    const double unbind_ns_rate_ = 0.3;  /**< Non-specific unbinding rate. */
    const double unbind_s_rate_ = 0.05;  /**< Specific unbinding rate. */

    const double coop_bind_ns_coeff_ = 1.0; /**< Non-specific cooperative binding coefficient. */
    const double coop_unbind_ns_coeff_ = 0.5; /**< Non-specific cooperative unbinding coefficient. */
    const double coop_slide_in_coeff_ = 2.0; /**< Specific cooperative sliding in coefficient. */
    const double coop_slide_out_coeff_ = 1.0; /**< Specific cooperative sliding out coefficient. */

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
    /** @brief Constructs SimplyCoopTF with radius 1 and width 1. */
    SimplyCoopTF()
        : Protein(2, 1)
    {
        if (transition_dependency_radius_ < 2) {
            throw std::invalid_argument("SimplyCoopTF requires a transition dependency radius of at least 2.");
        }
        if(coop_bind_ns_coeff_/coop_unbind_ns_coeff_ != coop_slide_in_coeff_/coop_slide_out_coeff_){
            throw std::invalid_argument("SimplyCoopTF requires that the ratio of coop_bind_ns_coeff to coop_unbind_ns_coeff is equal to the ratio of coop_slide_in_coeff to coop_slide_out_coeff.");
        }
    }

    std::unique_ptr<Protein> clone() const override {
        return cloneModel<SimplyCoopTF>();
    }

    /** @copydoc Protein::computeRate */
    double computeRate(
        const State& currentState,
        const Edit& edit,
        const std::vector<std::unique_ptr<SubChain>>& chain,
        int nodeId,
        const std::vector<float>& sequence = {}
    ) const override;
};
