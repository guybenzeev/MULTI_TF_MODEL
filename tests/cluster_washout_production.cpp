#include "CoopTF.h"
#include "MultiTFMarkovChain.h"
#include "SingleStrandTopo.h"
#include "TrajectoryAnalysis.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <sstream>

namespace {
SingleStrandTopo topology(std::initializer_list<CoopTFParameters> models) {
    std::vector<std::unique_ptr<Protein>> proteins;
    for (const auto& params : models) proteins.push_back(std::make_unique<CoopTF>(params));
    return SingleStrandTopo(std::move(proteins));
}

CoopTFParameters model(int width = 1) {
    CoopTFParameters params;
    params.width = width;
    params.bindSRate = 0.35;
    params.bindNsRate = 0.4;
    params.unbindSRate = 0.8;
    params.w = 1.6;
    return params;
}

void sameEvents(const MultiTFMarkovChain& a, const MultiTFMarkovChain& b) {
    assert(a.getEventTimes() == b.getEventTimes() && a.getOccupancy() == b.getOccupancy());
    assert(a.getEvents().size() == b.getEvents().size());
    for (std::size_t i = 0; i < a.getEvents().size(); ++i) {
        const auto& x = a.getEvents()[i];
        const auto& y = b.getEvents()[i];
        assert(x.index == y.index && x.edit.type == y.edit.type && x.edit.protein == y.edit.protein &&
               x.edit.strandSide == y.edit.strandSide);
    }
    assert(*a.getWashoutDurations() == *b.getWashoutDurations());
    assert(a.getCurrentState() == b.getCurrentState());
}

std::map<int, int> sizesFromHeads(const std::vector<int>& ids, const std::vector<int>& widths) {
    int right = -2;
    int count = 0;
    std::map<int, int> sizes;
    for (std::size_t i = 0; i < ids.size(); ++i) {
        if (!ids[i]) continue;
        if (static_cast<int>(i) != right + 1) {
            if (count) ++sizes[count];
            count = 0;
        }
        ++count;
        right = i + widths[State::fromStateID(ids[i], 1, widths.size()).protein - 1] - 1;
    }
    if (count) ++sizes[count];
    return sizes;
}

void verifyGrid(const ClusterTrackingResult& detailed, const ClusterTrackingResult& pooled) {
    assert(detailed.aggregateTimes == pooled.aggregateTimes);
    for (const auto& [size, data] : pooled.byInitialSize) {
        for (std::size_t i = 0; i < pooled.aggregateTimes.size(); ++i) {
            const auto t = pooled.aggregateTimes[i];
            int observed = 0, survivors = 0;
            for (const auto& iteration : detailed.iterations) {
                for (const auto& cluster : iteration.clusters) {
                    if (cluster.size() != size || (cluster.censored && t > iteration.observationDuration)) continue;
                    ++observed;
                    for (int id : cluster.moleculeIds) {
                        const auto dep = iteration.molecules[id].dissociationTime;
                        survivors += !dep || *dep > t;
                    }
                }
            }
            assert(data.observedClusters[i] == observed && data.survivingProteins[i] == survivors);
        }
    }
}

void serialAndSampling() {
    auto topo = topology({model(1), model(2)});
    MultiTFMarkovChain baseline(13, topo), tracked(13, topo), diagnostic(13, topo);
    baseline.setSeed(43);
    tracked.setSeed(43);
    diagnostic.setSeed(43);
    baseline.runOffBindingTest(5, 1);
    assert(!baseline.getClusterTrackingResults());
    std::ostringstream unused;
    const auto reference = diagnostic.clusterWashoutTest(5, unused, {}, {}, false);
    assert(reference.initialBoundProteins > 0 && reference.events > 1);
    const auto startMarker = baseline.getOccupancyMarkers().front();
    const auto tie = baseline.getEventTimes().at(startMarker.eventCount) - startMarker.time;
    ClusterTrackingConfig config;
    config.enabled = true;
    config.recordInitialSizeDistribution = true;
    config.aggregateTimes = {0, 0.15, 2, 1000};
    config.physicalSamplingTimes = {0, tie / 4, tie / 2, tie, tie + 0.1, 1000};
    config.recordSampleBoundaries = true;
    tracked.runOffBindingTest(5, 1, RecordingMode::FULL_TRAJECTORY, {}, config);
    sameEvents(baseline, tracked);
    const auto result = tracked.getClusterTrackingResults();
    assert(result->observedIterations == 1 && result->iterations.size() == 1);
    assert(result->localEdits == reference.events);
    // The initial scan services the first three samples. The trailing known-empty sample does not scan DNA.
    assert(result->physicalDetections <= config.physicalSamplingTimes.size() - 2);
    const auto& actual = result->iterations[0];
    assert(actual.observationDuration == reference.duration && actual.initialBoundProteins == reference.initialBoundProteins);
    assert(actual.clusters.size() == reference.clusters.size());
    for (std::size_t i = 0; i < actual.molecules.size(); ++i) {
        assert(actual.molecules[i].initialClusterId == reference.molecules[i].initialClusterId);
        assert(actual.molecules[i].initial.head == reference.molecules[i].initial.head);
        assert(actual.molecules[i].initial.width == reference.molecules[i].initial.width);
        assert(actual.molecules[i].dissociationTime == reference.molecules[i].dissociationTime);
    }
    for (std::size_t i = 0; i < actual.clusters.size(); ++i) {
        const auto& cluster = actual.clusters[i];
        assert(cluster.washoutTime == reference.clusters[i].washoutTime);
        assert(cluster.firstDissociationTime == reference.clusters[i].firstDissociationTime);
        const auto curve = actual.survivalTrajectory(cluster.id);
        assert(curve.front() == std::make_pair(0.0, cluster.size()));
        assert(curve.back() == std::make_pair(*cluster.washoutTime, 0));
        for (std::size_t j = 1; j < curve.size(); ++j) {
            assert(curve[j].first >= curve[j-1].first && curve[j].second == curve[j-1].second - 1);
        }
    }
    for (std::size_t i = startMarker.eventCount; i < tracked.getNumEvents(); ++i) {
        const auto elapsed = tracked.getEventTimes()[i] - startMarker.time;
        const auto surviving = std::count_if(actual.molecules.begin(), actual.molecules.end(),
            [&](const auto& molecule) { return *molecule.dissociationTime > elapsed; });
        assert(surviving == tracked.getOccupancy()[i + 1]);
    }

    const auto widths = tracked.getProteinWidths();
    TrajectoryAnalysis replay(tracked);
    assert(actual.initialSizeDistribution == sizesFromHeads(replay.getStateAt(startMarker.time), widths));
    int initialHeads = 0;
    for (const auto& [size, count] : actual.initialSizeDistribution) initialHeads += size * count;
    assert(initialHeads == tracked.getOccupancy()[startMarker.eventCount]);
    assert(actual.physicalSamples.size() == config.physicalSamplingTimes.size());
    for (const auto& sample : actual.physicalSamples) {
        const auto ids = sample.time > actual.observationDuration ? std::vector<int>(13)
                         : replay.getStateAt(startMarker.time + sample.time);
        assert(sample.sizeDistribution == sizesFromHeads(ids, widths));
        int heads = 0, specific = 0;
        for (int id : ids) {
            heads += id > 0;
            specific += id > static_cast<int>(widths.size());
        }
        assert(sample.boundProteins == heads && sample.specificCount == specific &&
               sample.nonspecificCount == heads - specific);
        assert(static_cast<int>(sample.boundaries.size()) == sample.clusters);
        assert(sample.maxSize == (sample.clusters ? sample.sizeDistribution.rbegin()->first : 0));
        assert(sample.meanSize == (sample.clusters ? static_cast<double>(heads) / sample.clusters : 0));
    }
    verifyGrid(*result, *result);
    tracked.resetTrajectory();
    assert(!tracked.getClusterTrackingResults() && result->iterations.size() == 1);
}

void retentionAndParallel() {
    for (int threads : {1, 4}) {
        auto topo = topology({model()});
        std::vector<State> initial(17);
        initial[0] = {StateType::BOUND_NS, 1, 1};
        const auto run = [&](MultiTFMarkovChain& chain, const ClusterTrackingConfig& config, RecordingMode mode) {
            chain.setSeed(18);
            if (threads == 1) chain.runOffBindingTest(3, 13, mode, {}, config);
            else chain.parallelOffBindingTest(3, 13, threads, mode, {}, config);
        };
        MultiTFMarkovChain off(17, topo, initial), detailed(17, topo, initial);
        MultiTFMarkovChain compact(17, topo, initial), pooled(17, topo, initial);
        run(off, {}, RecordingMode::FULL_TRAJECTORY);
        ClusterTrackingConfig config;
        config.enabled = true;
        config.aggregateTimes = {0, 0.5, 1.5, 3.0, 1000};
        config.recordInitialSizeDistribution = true;
        run(detailed, config, RecordingMode::FULL_TRAJECTORY);
        sameEvents(off, detailed);
        const auto all = detailed.getClusterTrackingResults();
        assert(all->physicalDetections == 13 && all->observedIterations == 13);
        assert(all->localEdits > 13);
        assert(all->iterations.size() == 13);

        config.retention = ClusterRetention::WASHOUT_TIMES_ONLY;
        config.detailedIterations = 5; // Spans at least two worker blocks with four threads.
        compact.setSeed(18);
        if (threads == 1) compact.runOffBindingTest(3, 13, RecordingMode::WASHOUT_ONLY, 2, config);
        else compact.parallelOffBindingTest(3, 13, threads, RecordingMode::WASHOUT_ONLY, 2, config);
        assert(compact.getNumFullTrajectories() == 2);
        assert(*compact.getWashoutDurations() == *off.getWashoutDurations());
        const auto selected = compact.getClusterTrackingResults();
        for (int i = 0; i < 13; ++i) {
            const auto& iter = selected->iterations.at(i);
            assert(iter.iterationId == i && iter.observationDuration == all->iterations[i].observationDuration);
            if (i < 5) {
                assert(iter.retention == ClusterRetention::DETAILED && iter.summaries.empty());
                assert(iter.molecules.size() == all->iterations[i].molecules.size());
                for (std::size_t j = 0; j < iter.molecules.size(); ++j) {
                    assert(iter.molecules[j].dissociationTime == all->iterations[i].molecules[j].dissociationTime);
                }
            } else {
                assert(iter.retention == ClusterRetention::WASHOUT_TIMES_ONLY && iter.molecules.empty());
                assert(iter.clusters.empty() && iter.summaries.size() == all->iterations[i].clusters.size());
                for (std::size_t j = 0; j < iter.summaries.size(); ++j) {
                    assert(iter.summaries[j].washoutTime == all->iterations[i].clusters[j].washoutTime);
                }
            }
        }
        config.detailedIterations.reset();
        config.retention = ClusterRetention::AGGREGATE_ONLY;
        run(pooled, config, RecordingMode::WASHOUT_ONLY);
        const auto aggregate = pooled.getClusterTrackingResults();
        assert(aggregate->iterations.empty() && aggregate->physicalDetections == 13);
        assert(aggregate->byInitialSize.size() == all->byInitialSize.size());
        assert(aggregate->initialSizeDistribution == all->initialSizeDistribution);
        assert(pooled.getTrajectoryData()->events.capacity() == 0);
        assert(*pooled.getWashoutDurations() == *off.getWashoutDurations());
        verifyGrid(*all, *selected);
        verifyGrid(*all, *aggregate);
        config.detailedIterations = 5;
        MultiTFMarkovChain prefixChain(17, topo, initial);
        run(prefixChain, config, RecordingMode::WASHOUT_ONLY);
        const auto prefix = prefixChain.getClusterTrackingResults();
        assert(prefix->iterations.size() == 5 && prefix->observedIterations == 13);
        for (std::size_t i = 0; i < prefix->iterations.size(); ++i) {
            assert(prefix->iterations[i].iterationId == static_cast<int>(i));
            assert(prefix->iterations[i].retention == ClusterRetention::DETAILED);
        }
        verifyGrid(*all, *prefix);
    }
}

void censorAndMemory() {
    auto stuck = model();
    stuck.bindSRate = stuck.unbindNsRate = stuck.slideRate = 0;
    auto mobile = stuck;
    mobile.unbindNsRate = 1;
    auto topo = topology({stuck, mobile});
    std::vector<State> initial(6);
    initial[0] = initial[4] = {StateType::BOUND_NS, 1, 2};
    initial[1] = {StateType::BOUND_NS, 1, 1};
    MultiTFMarkovChain diag(6, topo, initial);
    diag.setSeed(8);
    std::ostringstream unused;
    const auto reference = diag.clusterWashoutTest(0, unused, {}, {}, false);
    assert(reference.terminationReason == "no_enabled_events" && reference.events == 2);
    for (bool parallel : {false, true}) {
        MultiTFMarkovChain chain(6, topo, initial);
        chain.setSeed(8);
        ClusterTrackingConfig config;
        config.enabled = true;
        config.aggregateTimes = {0, reference.duration, reference.duration + 1};
        config.physicalSamplingTimes = config.aggregateTimes;
        bool threw = false;
        try {
            if (parallel) chain.parallelOffBindingTest(0, 1, 2, RecordingMode::WASHOUT_ONLY, {}, config);
            else chain.runOffBindingTest(0, 1, RecordingMode::WASHOUT_ONLY, {}, config);
        } catch (const std::runtime_error& error) {
            threw = std::string(error.what()).find("zero exit rate") != std::string::npos;
        }
        assert(threw && !chain.getWashoutDurations());
        const auto result = chain.getClusterTrackingResults();
        const auto& iter = result->iterations.at(0);
        assert(!iter.completed && iter.remainingBoundProteins == 1 && iter.observationDuration == reference.duration);
        assert(iter.clusters[0].censored && !iter.clusters[0].washoutTime);
        assert(iter.clusters[1].washoutTime == reference.clusters[1].washoutTime);
        assert(iter.physicalSamples.size() == 2 && iter.physicalSamples.back().boundProteins == 1);
        assert(result->byInitialSize.at(2).observedClusters == std::vector<std::int64_t>({1, 1, 0}));
        assert(result->byInitialSize.at(1).observedClusters == std::vector<std::int64_t>({1, 1, 1}));
        verifyGrid(*result, *result);
    }

    std::size_t eventsWithoutSliding = 0;
    for (int mode : {0, 1, 2}) {
        auto moving = mobile;
        if (mode == 1) moving.slideRate = 100;
        if (mode == 2) moving.bindSRate = moving.unbindSRate = 100;
        auto movingTopo = topology({moving});
        std::vector<State> one(16);
        one[8] = {StateType::BOUND_NS, 1, 1};
        MultiTFMarkovChain chain(16, movingTopo, one);
        chain.setSeed(11);
        ClusterTrackingConfig config;
        config.enabled = true;
        chain.runOffBindingTest(0, 1, RecordingMode::WASHOUT_ONLY, {}, config);
        const auto result = chain.getClusterTrackingResults();
        assert(result->physicalDetections == 1 && result->iterations[0].molecules.size() == 1);
        assert(result->iterations[0].survivalTrajectory(0).size() == 2);
        assert(chain.getTrajectoryData()->events.capacity() == 0);
        if (!mode) eventsWithoutSliding = result->localEdits;
        else assert(result->localEdits > 10 * eventsWithoutSliding);
    }
}

void intervalAndValidation() {
    auto topo = topology({model()});
    std::vector<State> one(3);
    one[1] = {StateType::BOUND_NS, 1, 1};
    MultiTFMarkovChain chain(3, topo, one);
    chain.setSeed(13);
    ClusterTrackingConfig config;
    config.enabled = true;
    config.retention = ClusterRetention::AGGREGATE_ONLY;
    config.physicalSamplingInterval = 0.01;
    config.measureTimings = true;
    chain.runOffBindingTest(0, 1, RecordingMode::WASHOUT_ONLY, {}, config);
    const auto result = chain.getClusterTrackingResults();
    const auto& iteration = result->iterations.at(0);
    assert(iteration.clusters.empty() && iteration.molecules.empty() && iteration.summaries.empty());
    assert(iteration.physicalSamples.size() > 1);
    for (std::size_t i = 0; i < iteration.physicalSamples.size(); ++i) {
        const auto& s = iteration.physicalSamples[i];
        assert(s.time == i * 0.01 && s.time <= iteration.observationDuration && s.boundaries.empty());
    }
    assert(result->physicalDetections > 0 && result->detectionSeconds >= 0 && result->localTrackingSeconds >= 0);
    config.physicalSamplingTimes = {0};
    bool threw = false;
    try {
        chain.runOffBindingTest(0, 1, RecordingMode::WASHOUT_ONLY, {}, config);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    assert(threw && chain.getClusterTrackingResults() == result);
    config.physicalSamplingInterval.reset();
    chain.parallelOffBindingTest(0, 0, 2, RecordingMode::WASHOUT_ONLY, {}, config);
    assert(chain.getClusterTrackingResults()->observedIterations == 0);
}
}

int main() {
    std::ostringstream sink;
    auto* output = std::cout.rdbuf(sink.rdbuf());
    serialAndSampling();
    retentionAndParallel();
    censorAndMemory();
    intervalAndValidation();
    std::cout.rdbuf(output);
    std::cout << "Production cluster washout tests passed.\n";
}
