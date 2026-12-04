#pragma once

#include "ClusterTracker.h"
#include <cstdint>
#include <map>
#include <utility>

enum class ClusterRetention { DETAILED, WASHOUT_TIMES_ONLY, AGGREGATE_ONLY };

struct ClusterTrackingConfig {
    bool enabled = false;
    ClusterSizeSelection selection;
    ClusterRetention retention = ClusterRetention::DETAILED;
    // A prefix overrides the retention mode for those iterations. If the
    // default is DETAILED, the remaining iterations retain washout summaries.
    std::optional<int> detailedIterations;
    bool recordInitialSizeDistribution = false;
    std::vector<double> aggregateTimes;
    std::vector<double> physicalSamplingTimes;
    std::optional<double> physicalSamplingInterval;
    bool recordSampleBoundaries = false;
    bool measureTimings = false;
};

struct PhysicalClusterSample {
    double time = 0;
    int clusters = 0;
    int boundProteins = 0;
    int specificCount = 0;
    int nonspecificCount = 0;
    int maxSize = 0;
    double meanSize = 0;
    std::map<int, int> sizeDistribution;
    std::map<int, std::pair<int, int>> proteinComposition; // Protein ID -> (specific, nonspecific).
    std::vector<std::pair<int, int>> boundaries; // Inclusive occupied bounds.
};

struct ClusterWashoutSummary {
    int id;
    int initialSize;
    int left;
    int right;
    int specificCount;
    int nonspecificCount;
    int survivors;
    std::unordered_map<int, int> proteinComposition;
    std::optional<double> firstDissociationTime;
    std::optional<double> washoutTime;
    bool censored;
};

struct ClusterWashoutIteration {
    int iterationId = 0;
    int initialBoundProteins = 0;
    int remainingBoundProteins = 0;
    double observationDuration = 0;
    bool completed = false;
    ClusterRetention retention = ClusterRetention::DETAILED;
    std::map<int, int> initialSizeDistribution;
    std::vector<InitialCluster> clusters;
    std::vector<TrackedMolecule> molecules;
    std::vector<ClusterWashoutSummary> summaries;
    std::vector<PhysicalClusterSample> physicalSamples;

    /** Reconstruct one detailed trajectory as (washout-relative time, survivors). */
    std::vector<std::pair<double, int>> survivalTrajectory(int clusterId) const;
    std::vector<std::pair<double, int>> survivalTrajectory(const InitialCluster& cluster) const;
};

/** Pooled sufficient statistics for selected initial clusters of one size. */
struct ClusterSizeAggregate {
    std::int64_t clusters = 0;
    std::int64_t completed = 0;
    std::int64_t censored = 0;
    double completedTimeSum = 0;
    std::vector<std::int64_t> observedClusters;   // At each configured grid time.
    std::vector<std::int64_t> survivingProteins;
};

struct ClusterTrackingResult {
    ClusterRetention retention = ClusterRetention::DETAILED;
    std::optional<int> detailedIterations;
    bool initialSizeDistributionRecorded = false;
    bool physicalSamplingEnabled = false;
    std::size_t observedIterations = 0;
    std::size_t physicalDetections = 0;
    std::size_t localEdits = 0;
    double detectionSeconds = 0;
    double localTrackingSeconds = 0;
    std::vector<double> aggregateTimes;
    std::map<int, std::int64_t> initialSizeDistribution; // All physical clusters, before filtering.
    std::map<int, ClusterSizeAggregate> byInitialSize;
    // Globally ordered. Aggregate-only iterations are omitted unless they have physical samples.
    std::vector<ClusterWashoutIteration> iterations;
};
