#pragma once

#include <memory>
#include <optional>
#include <vector>

#include "Protein.h"

struct CoopTFParameters {
    double bindNsRate = 0.1;
    double unbindNsRate = 1.0;
    std::optional<double> bindSRate;
    double unbindSRate = 0.1;
    double slideRate = 2.0;
    double switchRate = 0.1;
    double thetaB = 1.0;
    double thetaS = 0.5;
    double w = 1.0;
    int width = 1;
    int interactionRadius = 2;
};

/**
 * @file CoopTF.h
 * @brief Declares the first built-in protein kinetic model.
 */

/**
 * @class CoopTF
 * @brief Cooperative protein model with configurable geometry and rates.
 */
class   CoopTF : public Protein {
private: 
    const CoopTFParameters parameters_;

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
    /** @brief Uses the sequence for specific binding when supplied, or a configured fallback. */
    explicit CoopTF(CoopTFParameters parameters = {});

    std::unique_ptr<Protein> clone() const override {
        return cloneModel<CoopTF>();
    }

    bool requiresSequence() const override { return !parameters_.bindSRate.has_value(); }
    const CoopTFParameters& getParameters() const { return parameters_; }

    /** @copydoc Protein::computeRate */
    double computeRate(
        const State& currentState,
        const Edit& edit,
        const std::vector<std::unique_ptr<SubChain>>& chain,
        int nodeId,
        const std::vector<float>& sequence = {}
    ) const override;
};
