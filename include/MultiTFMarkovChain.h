#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>
#include <memory>
#include <optional>
#include <random>
#include <string>

#include "Edit.h"
#include "SubChain.h"
#include "SubChainTopo.h"
#include "FenwickTree.h"
#include "TrajectoryData.h"
#include "ClusterWashoutDiagnostic.h"
#include "ClusterTrackingResult.h"

class ClusterWashoutRecorder;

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
     * @param mode Controls whether to retain event histories when no prefix is supplied.
     * @param numFullTrajectories Optional number of leading cycles to record in full.
     * @param clusters Independent, optional washout cluster recorder settings.
     */
    void runOffBindingTest(float onBindingTime, int iterations,
                           RecordingMode mode = RecordingMode::FULL_TRAJECTORY,
                           std::optional<int> numFullTrajectories = {},
                           const ClusterTrackingConfig& clusters = {});

    /** @brief Runs independent off-binding cycles using up to numThreads workers. */
    void parallelOffBindingTest(float onBindingTime, int iterations, int numThreads,
                                RecordingMode mode = RecordingMode::FULL_TRAJECTORY,
                                std::optional<int> numFullTrajectories = {},
                                const ClusterTrackingConfig& clusters = {});

    /** Serial, checked diagnostic; leaves the chain at the final observed configuration. */
    ClusterWashoutResult clusterWashoutTest(float onBindingTime, std::ostream& out,
                                            std::optional<int> maxEvents = {},
                                            const ClusterSizeSelection& selection = {},
                                            bool verbose = true);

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
        return static_cast<int>(getNumEvents());
    }

    std::size_t getNumEvents() const { return history_->events.size(); }
    /** Applied events in the current run, including events outside the retained trajectory. */
    std::size_t getNumAppliedEvents() const { return appliedEvents_; }
    /** Team size used by the most recent successful washout run, or zero for no cycles. */
    int getNumWashoutWorkers() const { return washoutWorkers_; }
    int getLength() const { return length_; }
    int getNumSides() const { return topo_.getNumSides(); }
    int getNumProteins() const { return topo_.getNumProteins(); }
    double getRuntime() const { return offBindingRun_ ? currentTime_ : observationTime_; }
    double getRecordedRuntime() const {
        return offBindingRun_ ? (history_->markers.empty() ? 0.0 : history_->markers.back().time)
                              : observationTime_;
    }
    double getCurrentTime() const { return currentTime_; }
    bool isOffBindingRun() const { return offBindingRun_; }
    double getOnBindingTime() const { return onBindingTime_; }
    std::vector<int> getProteinWidths() const;
    const std::vector<int>& getInitialState() const { requireTrajectory(); return history_->initialState; }
    std::vector<int> getCurrentState() const;
    std::vector<PhysicalCluster> detectClusters() const;
    const std::vector<PastEvent>& getEvents() const { requireTrajectory(); return history_->events; }
    const std::vector<double>& getEventTimes() const { requireTrajectory(); return history_->times; }
    const std::vector<int>& getOccupancy() const { requireTrajectory(); return history_->occupancy; }
    const std::vector<OccupancyMarker>& getOccupancyMarkers() const { requireTrajectory(); return history_->markers; }
    std::shared_ptr<const TrajectoryData> getTrajectoryData() const { return history_; }
    /** Returns the compact duration buffer, or null before a completed off-binding run. */
    std::shared_ptr<const std::vector<double>> getWashoutDurations() const { return washoutDurations_; }
    /** Null when tracking was disabled. Kept snapshots remain valid across runs. */
    std::shared_ptr<const ClusterTrackingResult> getClusterTrackingResults() const { return clusterResults_; }
    std::size_t getNumFullTrajectories() const { return history_->markers.size() / 2; }
    std::size_t getNumSimulatedIterations() const { return washoutDurations_ ? washoutDurations_->size() : 0; }
    void requireTrajectory() const;
    void setSeed(std::uint32_t seed) { rng_.seed(seed); }

    /** Clears the recorded trajectory and clock, retaining the current configuration. */
    void resetTrajectory();

private:
    MultiTFMarkovChain(int length, const SubChainTopo& topo, std::vector<float> sequence, bool record);
    MultiTFMarkovChain(int length, const SubChainTopo& topo, const std::vector<State>& initialStates,
                       std::vector<float> sequence, bool record);
    void validateSequence() const;
    void clearTrajectory();
    void captureInitialState();

    /** @brief Simulates one off-binding cycle and returns its washout duration. */
    double runOffBindingCycle(float onBindingTime, bool record, int iteration, ClusterWashoutRecorder* clusters);
    double beginWashout(float onBindingTime, bool record);
    double advanceWashoutClock();
    std::vector<bool> bindingFlags() const;
    void restoreBindingFlags(const std::vector<bool>& flags) const;

    /** @brief Selects and applies an event, optionally recording it. */
    PastEvent applyNextEvent(bool record = true);

    /** Non-owning topology reference. */
    const SubChainTopo& topo_;

    /** Number of sites in the modeled strand. */
    int length_;

    /** Optional per-site values used by protein rate models. */
    const std::vector<float> sequence;

    /** Owned local states in strand order. */
    std::vector<std::unique_ptr<SubChain>> currentChain_;

    std::shared_ptr<TrajectoryData> history_ = std::make_shared<TrajectoryData>();
    std::shared_ptr<const std::vector<double>> washoutDurations_;
    std::shared_ptr<const ClusterTrackingResult> clusterResults_;
    std::size_t appliedEvents_ = 0;
    int washoutWorkers_ = 0;
    int currentOccupancy_ = 0;
    double onBindingTime_ = 0.0;
    bool offBindingRun_ = false;
    double observationTime_ = 0.0;

    /** Current trajectory time. */
    double currentTime_;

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
