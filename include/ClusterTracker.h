#pragma once

#include "ClusterDetector.h"
#include "TrajectoryData.h"
#include <optional>
#include <unordered_map>
#include <utility>

struct ClusterSizeSelection {
    std::optional<std::vector<int>> sizes;
    std::optional<int> minimum;
    std::optional<int> maximum;

    void validate() const;
    bool selects(int size) const;
};

struct TrackedMolecule {
    int id;
    int initialClusterId;
    PhysicalMolecule initial;
    std::optional<int> currentHead;
    int currentSide;
    StateType currentBinding;
    std::optional<double> dissociationTime;
};

struct InitialCluster {
    int id;
    int left;
    int right;
    int specificCount;
    int nonspecificCount;
    int survivors;
    std::vector<int> moleculeIds;
    std::unordered_map<int, int> proteinComposition;
    std::optional<double> firstDissociationTime;
    std::optional<double> washoutTime;
    bool censored = false;

    int size() const { return static_cast<int>(moleculeIds.size()); }
};

struct ClusterEditObservation {
    std::optional<int> moleculeId;
    std::optional<int> initialClusterId;
    std::optional<int> previousHead;
    std::optional<int> newHead;
    std::optional<double> dissociationTime;
    std::optional<double> clusterWashoutTime;
};

class ClusterTracker {
public:
    enum class SiteKind { EMPTY, CONTINUATION, UNTRACKED_HEAD, TRACKED_HEAD };

    void initialize(const std::vector<State>& sites, const std::vector<int>& widths,
                    double startTime = 0, const ClusterSizeSelection& selection = {}, int numSides = 1);
    /** Use detector output when the caller has already scanned the same configuration. */
    void initialize(int length, const std::vector<PhysicalCluster>& physical,
                    double startTime = 0, const ClusterSizeSelection& selection = {}, int numSides = 1);
    ClusterEditObservation observe(const PastEvent& event, double absoluteTime);
    void finish();
    bool isCensored(const InitialCluster& cluster) const { return cluster.censored; }
    bool isCensored(const TrackedMolecule& molecule) const { return finished_ && !molecule.dissociationTime; }

    std::optional<int> moleculeAt(int head) const;
    SiteKind siteKind(int position, const State& state) const;
    const std::vector<TrackedMolecule>& molecules() const { return molecules_; }
    const std::vector<InitialCluster>& clusters() const { return clusters_; }
    /** Transfer completed or censored records. Initialize again before further tracking. */
    std::pair<std::vector<InitialCluster>, std::vector<TrackedMolecule>> takeRecords();

private:
    static constexpr int empty = -1;
    static constexpr int untracked = -2;
    std::vector<int> headIds_;
    std::vector<std::size_t> clusterIndex_;
    std::vector<TrackedMolecule> molecules_;
    std::vector<InitialCluster> clusters_;
    double startTime_ = 0;
    double lastTime_ = 0;
    int numSides_ = 1;
    bool initialized_ = false;
    bool finished_ = false;
};
