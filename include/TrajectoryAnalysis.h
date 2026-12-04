#pragma once

#include "TrajectoryData.h"
#include <cstdint>
#include <memory>
#include <optional>
#include <utility>
#include <variant>

class MultiTFMarkovChain;

struct StateMatrix {
    using Values = std::variant<std::vector<std::uint8_t>, std::vector<std::uint16_t>,
                                std::vector<std::uint32_t>>;
    std::vector<double> edges;
    Values values; // Column-major: one contiguous chain configuration per interval.
};

struct BindingSample {
    double switchTime;
    int index;
    int proteinId;
    double bindingTime;
    double unbindingTime;
    double holdingTime;
};

/** Analysis of an immutable snapshot. A new run never modifies the snapshot. */
class TrajectoryAnalysis {
public:
    explicit TrajectoryAnalysis(const MultiTFMarkovChain& chain);

    int getLength() const { return length_; }
    int getNumSides() const { return sides_; }
    int getNumProteins() const { return static_cast<int>(widths_.size()); }
    double getRuntime() const { return runtime_; }
    double getRecordedRuntime() const { return recordedRuntime_; }
    bool isOffBindingRun() const { return offBinding_; }
    std::size_t getNumFullTrajectories() const { return data_->markers.size() / 2; }
    std::size_t getNumSimulatedIterations() const { return washoutDurations_ ? washoutDurations_->size() : 0; }
    const std::vector<int>& getProteinWidths() const { return widths_; }
    const std::vector<int>& getInitialState() const { requireTrajectory(); return data_->initialState; }
    const TrajectoryData& getTrajectoryData() const { requireTrajectory(); return *data_; }

    StateMatrix getStateMatrix(double start = 0, std::optional<double> end = {},
                               bool expandWidths = true,
                               const std::vector<int>& displayWidths = {}) const;
    std::vector<int> getStateAt(double time, bool expandWidths = false) const;
    std::vector<double> getHoldingTimes(int stateId, bool excludeBoundary = true) const;
    std::vector<double> getHoldingTimesForExactState(const std::vector<int>& target) const;
    std::pair<double, double> getStationaryProb(const std::vector<int>& target, double burnIn = 0) const;
    std::pair<std::vector<double>, std::vector<int>> getOccupancy(std::optional<int> iteration = {}) const;
    std::pair<std::vector<double>, std::vector<double>>
    getOccupancyFraction(std::optional<int> iteration = {}) const;
    std::vector<double> getOffBindingEmptyTimes() const { return *getWashoutDurations(); }
    std::shared_ptr<const std::vector<double>> getWashoutDurations() const;
    std::pair<double, double> getIterationTimeRange(int iteration) const;
    std::vector<BindingSample> sampleBindingEpisodes(double sampleLength) const;

    static std::vector<int> expandState(const std::vector<int>& heads, int sides,
                                        const std::vector<int>& widths);

private:
    template <typename Transform>
    auto occupancySeries(std::optional<int> iteration, Transform transform) const;

    void validateTarget(const std::vector<int>& target) const;
    void validateTime(double time) const;
    void requireTrajectory() const;
    void requireCompleteTrajectory() const;
    void requireRecordedIteration(int iteration) const;

    std::shared_ptr<const TrajectoryData> data_;
    std::shared_ptr<const std::vector<double>> washoutDurations_;
    int length_;
    int sides_;
    std::vector<int> widths_;
    double runtime_;
    double recordedRuntime_;
    bool offBinding_;
};
