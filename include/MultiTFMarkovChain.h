#pragma once

#include <cstddef>
#include <vector>
#include <memory>
#include <random>
#include <string>

#include "Edit.h"
#include "SubChain.h"
#include "SubChainTopo.h"
#include "FenwickTree.h"

/**
 * @file MultiTFMarkovChain.h
 * @brief Declares the multi-protein continuous-time Markov-chain simulator.
 */

/**
 * @class MultiTFMarkovChain
 * @brief Multi-protein continuous-time Markov chain on a DNA strand.
 *
 * This class models a strand of DNA with multiple proteins by running
 * trajectories through a continuous-time Markov chain (CTMC). It stores the
 * current configuration, the applied edits, and their event times. A
 * Gillespie-style algorithm selects events, while local rate updates and a
 * Fenwick tree avoid rescanning the full rate vector after every edit.
 *
 * The referenced topology must outlive the chain.
 */
class MultiTFMarkovChain {
public:
    /**
     * @brief Constructs a chain whose sites are initially free.
     * @param length Number of sites in the modeled DNA strand.
     * @param topo Topology defining candidate edits and transition rates.
     * @param sequence Per-site values. May be omitted for models that do not use them.
     */
    MultiTFMarkovChain(int length, const SubChainTopo& topo, std::vector<float> sequence = {});

    /**
     * @brief Constructs a chain whose sites are initially specified by states.
     * @param length Number of sites in the modeled DNA strand.
     * @param topo Topology defining candidate edits and transition rates.
     * @param initialStates Initial states for each site in the strand.
     * @param sequence Per-site values. May be omitted for models that do not use them.
     */
    MultiTFMarkovChain(int length, const SubChainTopo& topo,
                       const std::vector<State>& initialStates, std::vector<float> sequence = {});

    /** @brief Releases all owned sub-chains. */
    ~MultiTFMarkovChain();

    /**
     * @brief Runs a new stochastic trajectory up to a time limit.
     *
     * Existing event history and simulation time are reset before the run.
     *
     * @param runTime Simulation time limit.
     * @throws std::runtime_error If no transition can be selected.
     */
    void runSimulation(double runTime);

    /**
     * @brief Runs repeated cycles of binding followed by complete dissociation.
     * @param onBindingTime Time with new binding enabled in each cycle.
     * @param iterations Number of cycles to run in one trajectory.
     */
    void runOffBindingTest(float onBindingTime, int iterations);

    /** @brief Runs independent off-binding cycles using up to numThreads workers. */
    void parallelOffBindingTest(float onBindingTime, int iterations, int numThreads);

    /**
     * @brief Writes the current trajectory history to CSV.
     * @param filename Output path.
     * @param runTime Requested simulation time, recorded as CSV metadata.
     * @throws std::runtime_error If the output file cannot be opened.
     */
    void writeToCSV(const std::string& filename, double runTime) const;

    /**
     * @brief Writes occupancy, run metadata, and off-binding cycle markers to CSV.
     *
     * The first row records the initial occupancy at time zero. Each remaining
     * row records the occupancy immediately after the edit at the given time.
     *
     * @param filename Output path.
     * @throws std::runtime_error If the output file cannot be opened.
     */
    void exportOccupancy(const std::string& filename) const;

    int getNumIterations() const {
        return static_cast<int>(pastEvents_.size());
    }

private:
    void validateSequence() const;

    /** @brief Resets the clock and history from the current chain state. */
    void resetTrajectory();

    /** @brief Appends a single off-binding cycle to the current trajectory. */
    void runOffBindingCycle(float onBindingTime);

    /** @brief Selects, applies, and records an event at the current time. */
    void applyNextEvent();

    /**
     * @struct PastEvent
     * @brief Associates an applied edit with its zero-based strand position.
     */
    struct PastEvent {
        int index; /**< Head-site index at which the edit fired. */
        Edit edit; /**< Applied transition. */
    };

    /** Non-owning topology reference. */
    const SubChainTopo& topo_;

    /** Number of sites in the modeled strand. */
    int length_;

    /** Optional per-site values used by protein rate models. */
    const std::vector<float> sequence;

    /** Owned local states in strand order. */
    std::vector<std::unique_ptr<SubChain>> currentChain_;

    /** Initial and post-edit numbers of bound protein molecules. */
    std::vector<int> pastOccupancy_;

    struct OccupancyMarker {
        std::size_t eventCount;
        double time;
        const char* phase;
    };

    std::vector<OccupancyMarker> occupancyMarkers_;
    double onBindingTime_ = 0.0;
    bool offBindingRun_ = false;

    /** Current trajectory time. */
    double currentTime_;

    /** Applied events in chronological order. */
    std::vector<PastEvent> pastEvents_;

    /** Event times aligned by index with pastEvents_. */
    std::vector<double> pastTimes_;

    /** Total exit rate of each sub-chain. */
    std::vector<double> subChainExitRates_;

    /** Sum of all values in subChainExitRates_. */
    double totalExitRate_;

    /** Random-number engine used for event and holding-time sampling. */
    std::mt19937 rng_;

    /** Zero-based sub-chain selected for the current event. */
    int selectedSubChainIndex_;

    /** Cumulative-rate index used for logarithmic event selection. */
    FenwickTree ratesTree_ = FenwickTree(0);

    /**
     * @brief Samples an exponentially distributed holding time.
     * @return Time until the next transition.
     * @throws std::runtime_error If the total exit rate is not positive.
     */
    double findHoldingTime();

    /**
     * @brief Selects a sub-chain from the cumulative rate tree.
     * @param threshold Global cumulative threshold; converted to a local threshold.
     * @return Zero-based selected index, or -1 when the threshold is out of range.
     */
    int selectSubChainFromTree(double& threshold);

    /**
     * @brief Initializes the per-site rates and cumulative-rate tree.
     */
    void initializeExitRates();

    /**
     * @brief Recomputes rates in the neighborhood affected by an edit.
     * @param editHeadIndex Zero-based head index after the edit.
     * @param proteinWidth Footprint of the edited protein.
     */
    void updateExitRates(int editHeadIndex, int proteinWidth);

    /**
     * @brief Applies an edit to every affected footprint site.
     * @param nextEdit Selected edit.
     */
    void applyEdit(Edit& nextEdit);

    /** @return Number of bound protein heads in the current chain. */
    int countBoundMolecules() const;
};
