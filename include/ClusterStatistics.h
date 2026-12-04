#pragma once

#include "ClusterTrackingResult.h"

#include <memory>

enum class ClusterScope { ALL, RETAINED, DETAILED };

struct InitialClusterFilter {
    std::optional<int> initialSize;
    std::optional<int> iterationId;
    std::optional<int> specificCount;
    // Exact constituent counts for the listed protein IDs; unlisted IDs are unrestricted.
    std::map<int, int> proteinCounts;

    void validate() const;
    bool needsMetadata() const { return iterationId || specificCount || !proteinCounts.empty(); }
};

class ClusterView {
public:
    int iterationId() const;
    int id() const;
    int size() const;
    int left() const;
    int right() const;
    int specificCount() const;
    int nonspecificCount() const;
    int survivors() const;
    bool censored() const;
    bool detailed() const;
    double observationDuration() const;
    std::optional<double> firstDissociationTime() const;
    std::optional<double> washoutTime() const;
    const std::unordered_map<int, int>& proteinComposition() const;
    const std::vector<int>& moleculeIds() const;
    const TrackedMolecule& molecule(int constituentIndex) const;
    std::vector<std::pair<double, int>> survivalTrajectory() const;

private:
    friend class ClusterStatistics;
    ClusterView(std::shared_ptr<const ClusterTrackingResult> owner,
                const ClusterWashoutIteration& iteration, std::size_t index)
        : owner_(std::move(owner)), iteration_(&iteration), index_(index) {}

    const InitialCluster& cluster() const { return iteration_->clusters[index_]; }
    const ClusterWashoutSummary& summary() const { return iteration_->summaries[index_]; }

    std::shared_ptr<const ClusterTrackingResult> owner_;
    const ClusterWashoutIteration* iteration_;
    std::size_t index_;
};

struct ClusterObservation {
    int iterationId;
    int clusterId;
    int initialSize;
    double time; // Extinction if observed; otherwise the final follow-up time.
    bool completed;
    std::optional<double> firstDissociationTime;
};

struct ProteinObservation {
    int iterationId;
    int clusterId;
    int moleculeId;
    int initialSize;
    double time;
    bool completed;
};

struct ClusterSizeStatistics {
    std::int64_t clusters = 0;
    std::int64_t completed = 0;
    std::int64_t censored = 0;
    std::optional<double> completedMean;
    std::optional<double> mean; // Area under Kaplan–Meier when survival reaches zero.
    std::optional<double> median;
    std::optional<double> variance; // Sample variance of fully observed extinction times.
    std::optional<double> standardDeviation;
    std::optional<double> restrictedMean;
};

struct ClusterCurve {
    std::vector<double> values;
    // Washout: known cohorts at t. Survival: cohorts at risk just before t.
    std::vector<std::int64_t> counts;
};

struct ClusterCurves {
    std::vector<double> times;
    std::map<int, ClusterCurve> groups;
};

class ClusterStatistics {
public:
    explicit ClusterStatistics(std::shared_ptr<const ClusterTrackingResult> results);
    const ClusterTrackingResult& snapshot() const { return *results_; }
    std::shared_ptr<const ClusterTrackingResult> owner() const { return results_; }

    class Cursor {
    public:
        std::optional<ClusterView> next();

    private:
        friend class ClusterStatistics;
        Cursor(std::shared_ptr<const ClusterTrackingResult> results, InitialClusterFilter filter, bool detailedOnly);
        std::shared_ptr<const ClusterTrackingResult> results_;
        InitialClusterFilter filter_;
        bool detailedOnly_;
        std::size_t iteration_ = 0;
        std::size_t cluster_ = 0;
    };

    bool hasClusterRecords() const;
    std::map<int, std::int64_t> initialSizeDistribution(std::optional<int> iterationId = {}) const;
    Cursor clusters(InitialClusterFilter filter = {}, bool detailedOnly = false) const;
    ClusterView getCluster(int iterationId, int clusterId) const;
    std::vector<ClusterObservation> observations(const InitialClusterFilter& filter = {},
                                                 ClusterScope scope = ClusterScope::ALL) const;
    std::vector<ProteinObservation> proteinObservations(const InitialClusterFilter& filter = {},
                                                         ClusterScope scope = ClusterScope::ALL) const;
    std::map<int, ClusterSizeStatistics> statistics(const InitialClusterFilter& filter = {},
        ClusterScope scope = ClusterScope::ALL, std::optional<double> horizon = {}) const;
    ClusterCurves washoutCurves(std::optional<std::vector<double>> times, bool normalize,
        const InitialClusterFilter& filter = {}, ClusterScope scope = ClusterScope::ALL) const;
    ClusterCurves survivalCurves(std::optional<std::vector<double>> times,
        const InitialClusterFilter& filter = {}, ClusterScope scope = ClusterScope::ALL) const;

private:
    void requireCoverage(const InitialClusterFilter& filter, bool detailedOnly) const;
    Cursor detailedClusters(const InitialClusterFilter& filter, ClusterScope scope) const;
    std::shared_ptr<const ClusterTrackingResult> results_;
};
