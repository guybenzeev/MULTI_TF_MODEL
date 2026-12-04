#include "ClusterStatistics.h"

#include <cassert>
#include <cmath>
#include <iostream>

int main() {
    auto snapshot = std::make_shared<ClusterTrackingResult>();
    for (int i = 0; i < 3; ++i) {
        const bool complete = i != 1;
        ClusterWashoutIteration row;
        row.iterationId = i;
        row.observationDuration = complete ? (i == 0 ? 2 : 4) : 3;
        for (int j = 0; j < 2; ++j) {
            const std::optional<double> time = j == 0 ? std::optional<double>(1) :
                                               complete ? std::optional<double>(row.observationDuration) : std::nullopt;
            row.molecules.push_back({j, 0, {j, 1, 1, 1, StateType::BOUND_NS}, {}, 1, StateType::BOUND_NS, time});
        }
        row.clusters.push_back({0, 0, 1, 0, 2, complete ? 0 : 1, {0, 1}, {{1, 2}},
                                1.0, row.molecules[1].dissociationTime, !complete});
        snapshot->iterations.push_back(std::move(row));
    }
    auto& aggregate = snapshot->byInitialSize[2];
    aggregate.clusters = 3;
    aggregate.completed = 2;
    aggregate.censored = 1;
    aggregate.completedTimeSum = 6;
    const ClusterStatistics analysis(snapshot);
    const auto cluster = analysis.getCluster(1, 0);
    assert(cluster.censored() && !cluster.washoutTime() && !cluster.molecule(1).dissociationTime);
    const auto trajectory = cluster.survivalTrajectory();
    assert((trajectory == std::vector<std::pair<double, int>>{{0, 2}, {1, 1}}));
    const auto data = std::vector<double>{0, 0.9, 1, 2, 3, 3.5, 4, 8};
    const auto curves = analysis.washoutCurves(data, false).groups.at(2);
    assert((curves.counts == std::vector<std::int64_t>{3, 3, 3, 3, 3, 2, 2, 2}));
    assert(curves.values[0] == 2 && curves.values[2] == 1 && curves.values[5] == 0.5 && curves.values[6] == 0);
    const auto survival = analysis.survivalCurves(data).groups.at(2);
    assert(std::abs(survival.values[3] - 2.0 / 3) < 1e-12 && survival.values[5] == survival.values[3]);
    assert(survival.counts[3] == 3 && survival.counts[4] == 2 && survival.counts[5] == 1);
    assert(survival.values[6] == 0 && survival.values[7] == 0);
    const auto stats = analysis.statistics({}, ClusterScope::ALL, 3).at(2);
    assert(stats.clusters == 3 && stats.completedMean == 3 && stats.median == 4 && !stats.variance);
    assert(std::abs(*stats.mean - (2 + 4.0 / 3)) < 1e-12);
    assert(std::abs(*stats.restrictedMean - (2 + 2.0 / 3)) < 1e-12);
    std::cout << "Native cluster statistics tests passed.\n";
}
