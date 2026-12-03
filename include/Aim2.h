#pragma once

#include <memory>
#include <vector>

#include "Protein.h"

/**
 * @file Aim2.h
 * @brief Declares the Aim2 protein kinetic model.
 */

/**
 * @class Aim2
 * @brief Five-site protein with the Aim2 transition-rate constants.
 */
class Aim2 : public Protein {
private: 
    const double sliding_rate_ = 0.0;    /**< Left/right sliding rate. */
    const double switch_side_rate_ = 0.1; /**< Strand-side switching rate. */
    const double bind_ns_rate_ = 0.03;    /**< Non-specific binding rate. */
    const double bind_s_rate_ = 0.0;     /**< Specific binding rate. */
    const double unbind_ns_rate_ = 0.29;  /**< Non-specific unbinding rate. */
    const double unbind_s_rate_ = 0.0;  /**< Specific unbinding rate. */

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


public:
    /** @brief Constructs Aim2 with radius 1 and width 4. */
    Aim2()
        : Protein(1, 4)
    {}

    std::unique_ptr<Protein> clone() const override {
        return cloneModel<Aim2>();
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
