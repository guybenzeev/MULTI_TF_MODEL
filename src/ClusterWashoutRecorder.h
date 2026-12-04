#pragma once

#include "ClusterTrackingResult.h"
#include <memory>

class SubChain;

// One per worker. No storage or calls in the event loop when tracking is disabled.
class ClusterWashoutRecorder {
public:
    using Chain = std::vector<std::unique_ptr<SubChain>>;
    static void validate(const ClusterTrackingConfig& config, int iterations);
    static void finalize(ClusterTrackingResult& result);

    ClusterWashoutRecorder(const ClusterTrackingConfig& config, std::vector<int> widths, int sides);
    void begin(int iteration, const Chain& chain, double startTime, int occupancy);
    void beforeEdit(const Chain& chain, double absoluteTime);
    void observe(const PastEvent& edit, double absoluteTime);
    void finish(const Chain& chain, double absoluteTime, int occupancy, bool complete);
    void mergeInto(ClusterTrackingResult& destination);

private:
    std::vector<PhysicalCluster> detect(const Chain& chain);
    PhysicalClusterSample summarize(const std::vector<PhysicalCluster>& physical) const;
    void sample(const Chain& chain, double elapsed, bool inclusive, bool knownEmpty);
    double nextSampleTime() const;
    void accumulate(const InitialCluster& cluster, double elapsed);

    const ClusterTrackingConfig& config_;
    std::vector<int> widths_;
    int sides_;
    ClusterTracker tracker_;
    std::vector<State> sites_;
    ClusterTrackingResult accumulated_; // Grid columns hold differences until merged.
    ClusterWashoutIteration iteration_;
    PhysicalClusterSample cachedSample_;
    double startTime_ = 0;
    std::size_t sampleIndex_ = 0;
    bool sampling_;
    bool sampleValid_ = false;
};
