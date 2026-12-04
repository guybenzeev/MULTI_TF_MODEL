#include "CoopTF.h"
#include "MultiTFMarkovChain.h"
#include "SingleStrandTopo.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
void check(bool condition, const char* description, int line) {
    if (!condition) throw std::runtime_error(std::string(description) + " (line " + std::to_string(line) + ")");
}

#define CHECK(condition) check((condition), #condition, __LINE__)

template <class Error, class Function>
void expectError(Function run) {
    try {
        run();
    } catch (const Error&) {
        return;
    }
    throw std::runtime_error("Expected exception was not thrown");
}

struct QuietSimulation : std::streambuf {
    std::streambuf* previous = std::cout.rdbuf(this);
    ~QuietSimulation() override { std::cout.rdbuf(previous); }
    int overflow(int c) override { return traits_type::not_eof(c); }
};

SingleStrandTopo topology(std::initializer_list<CoopTFParameters> models) {
    std::vector<std::unique_ptr<Protein>> proteins;
    for (const auto& model : models) proteins.push_back(std::make_unique<CoopTF>(model));
    return SingleStrandTopo(std::move(proteins));
}

struct Fixture {
    static constexpr int length = 18;
    SingleStrandTopo topo;
    std::vector<State> initial = std::vector<State>(length);
    std::vector<float> sequence = std::vector<float>(length);

    static CoopTFParameters model(int width, double cooperation) {
        CoopTFParameters p;
        p.width = width;
        p.w = cooperation;
        p.bindNsRate = 0.6;
        p.unbindNsRate = 0.75;
        p.slideRate = 4;
        p.unbindSRate = 1.4;
        return p;
    }

    explicit Fixture(int arrangement = 0) : topo(topology({model(1, 1), model(2, 1.7)})) {
        for (int j = 0; j < length; ++j) sequence[j] = 0.35f + (j % 4) * 0.2f;
        initial[0] = {StateType::BOUND_S, 1, 1};
        initial[2] = {StateType::BOUND_NS, 1, 2};
        initial[4] = {StateType::BOUND_NS, 1, 1};
        initial[8] = {StateType::BOUND_NS, 1, 1};
        initial[9] = {StateType::BOUND_S, 1, 2};
        initial[11] = {StateType::BOUND_NS, 1, 1};
        if (arrangement) {
            initial[5] = {StateType::BOUND_NS, 1, 2};
            initial[14] = {StateType::BOUND_S, 1, 1};
        }
    }

    MultiTFMarkovChain chain() const { return MultiTFMarkovChain(length, topo, initial, sequence); }
};

ClusterTrackingConfig tracking() {
    ClusterTrackingConfig config;
    config.enabled = true;
    config.recordInitialSizeDistribution = true;
    config.aggregateTimes = {0, 0.05, 0.5, 1, 3, 12, 100};
    return config;
}

void run(MultiTFMarkovChain& chain, const ClusterTrackingConfig& config, unsigned seed,
         int count = 1, int threads = 0, RecordingMode mode = RecordingMode::FULL_TRAJECTORY,
         std::optional<int> full = {}, float binding = 2.5f) {
    QuietSimulation quiet;
    chain.setSeed(seed);
    if (threads) chain.parallelOffBindingTest(binding, count, threads, mode, full, config);
    else chain.runOffBindingTest(binding, count, mode, full, config);
}

void sameInitialMolecule(const PhysicalMolecule& a, const PhysicalMolecule& b) {
    CHECK(a.head == b.head && a.width == b.width && a.protein == b.protein);
    CHECK(a.side == b.side && a.binding == b.binding);
}

void sameMolecule(const TrackedMolecule& actual, const TrackedMolecule& ref) {
    CHECK(actual.id == ref.id && actual.initialClusterId == ref.initialClusterId);
    sameInitialMolecule(actual.initial, ref.initial);
    CHECK(actual.currentHead == ref.currentHead && actual.currentSide == ref.currentSide);
    CHECK(actual.currentBinding == ref.currentBinding && actual.dissociationTime == ref.dissociationTime);
}

template <class Cluster>
void sameCluster(const Cluster& actual, const InitialCluster& ref) {
    CHECK(actual.id == ref.id && actual.left == ref.left && actual.right == ref.right);
    CHECK(actual.proteinComposition == ref.proteinComposition);
    CHECK(actual.specificCount == ref.specificCount && actual.nonspecificCount == ref.nonspecificCount);
    CHECK(actual.survivors == ref.survivors && actual.censored == ref.censored);
    CHECK(actual.firstDissociationTime == ref.firstDissociationTime && actual.washoutTime == ref.washoutTime);
}

void sameSample(const PhysicalClusterSample& x, const PhysicalClusterSample& y) {
    CHECK(x.time == y.time && x.clusters == y.clusters && x.boundProteins == y.boundProteins);
    CHECK(x.specificCount == y.specificCount && x.nonspecificCount == y.nonspecificCount);
    CHECK(x.maxSize == y.maxSize && x.meanSize == y.meanSize && x.sizeDistribution == y.sizeDistribution);
    CHECK(x.proteinComposition == y.proteinComposition && x.boundaries == y.boundaries);
}

void samePhysicalRun(const MultiTFMarkovChain& actual, const MultiTFMarkovChain& ref) {
    CHECK(actual.getInitialState() == ref.getInitialState() && actual.getCurrentState() == ref.getCurrentState());
    CHECK(actual.getRuntime() == ref.getRuntime() && *actual.getWashoutDurations() == *ref.getWashoutDurations());
    CHECK(actual.getNumAppliedEvents() == ref.getNumAppliedEvents());
    CHECK(actual.getNumAppliedEvents() == actual.getNumEvents());
    CHECK(actual.getEventTimes() == ref.getEventTimes() && actual.getOccupancy() == ref.getOccupancy());
    CHECK(actual.getEvents().size() == ref.getEvents().size());
    for (std::size_t i = 0; i < actual.getEvents().size(); ++i) {
        const auto& a = actual.getEvents()[i];
        const auto& b = ref.getEvents()[i];
        CHECK(a.index == b.index && a.edit.type == b.edit.type);
        CHECK(a.edit.strandSide == b.edit.strandSide && a.edit.protein == b.edit.protein);
    }
    const auto& a = actual.getOccupancyMarkers();
    const auto& b = ref.getOccupancyMarkers();
    CHECK(a.size() == b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        CHECK(a[i].eventCount == b[i].eventCount && a[i].time == b[i].time);
        CHECK(std::string(a[i].phase) == b[i].phase);
    }
}

void productionVsDiagnostic() {
    int comparedClusters = 0, comparedMolecules = 0, comparisons = 0;
    double maxDifference = 0;
    std::ostringstream output;
    for (int arrangement : {0, 1}) {
        Fixture fixture(arrangement);
        for (unsigned seed : {5, 17, 43, 71}) {
            for (float binding : {0.0f, 2.5f}) {
                for (bool filtered : {false, true}) {
                    auto diagnostic = fixture.chain();
                    auto production = fixture.chain();
                    auto config = tracking();
                    if (filtered) config.selection.sizes = std::vector<int>{1, 3};
                    diagnostic.setSeed(seed);
                    const auto ref = diagnostic.clusterWashoutTest(binding, output, {}, config.selection, false);
                    run(production, config, seed, 1, 0, RecordingMode::FULL_TRAJECTORY, {}, binding);
                    const auto& actual = production.getClusterTrackingResults()->iterations.at(0);
                    CHECK(ref.washoutStart == production.getOccupancyMarkers()[0].time);
                    CHECK(actual.observationDuration == ref.duration && actual.completed == (ref.terminationReason == "complete"));
                    CHECK(actual.initialBoundProteins == ref.initialBoundProteins);
                    CHECK(actual.remainingBoundProteins == ref.remainingBoundProteins);
                    std::map<int, int> sizes;
                    for (const auto& cluster : ref.initialPhysicalClusters) ++sizes[cluster.size()];
                    CHECK(actual.initialSizeDistribution == sizes);
                    CHECK(actual.clusters.size() == ref.clusters.size() && actual.molecules.size() == ref.molecules.size());
                    for (std::size_t i = 0; i < ref.clusters.size(); ++i) {
                        sameCluster(actual.clusters[i], ref.clusters[i]);
                        CHECK(actual.clusters[i].moleculeIds == ref.clusters[i].moleculeIds);
                        ++comparedClusters;
                    }
                    for (std::size_t i = 0; i < ref.molecules.size(); ++i) {
                        sameMolecule(actual.molecules[i], ref.molecules[i]);
                        if (ref.molecules[i].dissociationTime) {
                            maxDifference = std::max(maxDifference,
                                std::abs(*ref.molecules[i].dissociationTime - *actual.molecules[i].dissociationTime));
                        }
                        ++comparedMolecules;
                    }
                    ++comparisons;
                }
            }
        }
    }
    std::cout << "Runs=" << comparisons << ", clusters=" << comparedClusters << ", molecules="
              << comparedMolecules << ", maximum native dissociation-time difference=" << maxDifference << '\n';
}

// This reference moves molecule values in an ordered map, rescans footprints
// for clusters and computes record expectations from the entire replay.
using Heads = std::map<int, PhysicalMolecule>;

PhysicalClusterSample scan(const Heads& heads, double elapsed, bool boundaries) {
    PhysicalClusterSample sample;
    sample.time = elapsed;
    int left = 0, right = -2, size = 0;
    const auto finish = [&] {
        if (!size) return;
        ++sample.clusters;
        ++sample.sizeDistribution[size];
        sample.maxSize = std::max(sample.maxSize, size);
        if (boundaries) sample.boundaries.emplace_back(left, right);
    };
    for (const auto& [head, molecule] : heads) {
        CHECK(right < head);
        if (right + 1 != head) {
            finish();
            left = head;
            size = 0;
        }
        ++size;
        right = head + molecule.width - 1;
        auto& composition = sample.proteinComposition[molecule.protein];
        if (molecule.binding == StateType::BOUND_S) {
            ++sample.specificCount;
            ++composition.first;
        } else {
            ++sample.nonspecificCount;
            ++composition.second;
        }
    }
    finish();
    sample.boundProteins = static_cast<int>(heads.size());
    if (sample.clusters) sample.meanSize = static_cast<double>(sample.boundProteins) / sample.clusters;
    int sum = 0;
    for (const auto& [k, count] : sample.sizeDistribution) sum += k * count;
    CHECK(sum == sample.boundProteins);
    return sample;
}

struct ReplayCounts {
    int events = 0, departures = 0, stateSwitches = 0, slides = 0, splits = 0, merges = 0;
};

class Replay {
public:
    explicit Replay(const MultiTFMarkovChain& chain)
        : data_(*chain.getTrajectoryData()), widths_(chain.getProteinWidths()) {
        for (int site = 0; site < chain.getLength(); ++site) {
            const auto state = State::fromStateID(data_.initialState.at(site), chain.getNumSides(), widths_.size());
            if (state.protein) {
                heads_.emplace(site, PhysicalMolecule{site, widths_.at(state.protein - 1),
                                                     state.protein, state.strandSide, state.state});
            }
        }
        CHECK(heads_.size() == static_cast<std::size_t>(data_.occupancy.at(0)));
    }

    void bindingPhase(std::size_t end) {
        while (event_ < end) apply();
    }

    void validateWashout(const ClusterWashoutIteration& actual, const OccupancyMarker& start,
                         const OccupancyMarker& end, ReplayCounts& count, bool boundaries) {
        bindingPhase(start.eventCount);
        const auto initial = scan(heads_, 0, true);
        CHECK(actual.observationDuration == end.time - start.time);
        CHECK(initial.boundProteins == actual.initialBoundProteins);
        CHECK(initial.sizeDistribution == actual.initialSizeDistribution);
        CHECK(initial.boundaries.size() == actual.clusters.size());
        std::vector<std::vector<std::pair<double, int>>> curves(actual.clusters.size());
        std::vector<std::optional<double>> departures(actual.molecules.size());
        std::vector<std::size_t> groupForMolecule;
        int id = 0;
        for (std::size_t i = 0; i < initial.boundaries.size(); ++i) {
            const auto [left, right] = initial.boundaries[i];
            const auto& cluster = actual.clusters[i];
            CHECK(cluster.id == static_cast<int>(i) && cluster.left == left && cluster.right == right);
            std::vector<int> members;
            int specific = 0;
            std::unordered_map<int, int> composition;
            for (auto it = heads_.lower_bound(left); it != heads_.end() && it->first <= right; ++it) {
                const auto& initialMolecule = it->second;
                const auto& record = actual.molecules.at(id);
                CHECK(record.id == id && record.initialClusterId == static_cast<int>(i));
                sameInitialMolecule(record.initial, initialMolecule);
                groupForMolecule.push_back(i);
                identities_.emplace(it->first, id);
                members.push_back(id++);
                ++composition[initialMolecule.protein];
                specific += initialMolecule.binding == StateType::BOUND_S;
            }
            CHECK(members == cluster.moleculeIds && composition == cluster.proteinComposition);
            CHECK(specific == cluster.specificCount && cluster.nonspecificCount == cluster.size() - specific);
            curves[i].emplace_back(0, cluster.size());
        }
        CHECK(id == actual.initialBoundProteins && departures.size() == static_cast<std::size_t>(id));

        std::size_t sample = 0;
        for (; event_ < end.eventCount;) {
            const double elapsed = data_.times[event_] - start.time;
            while (sample < actual.physicalSamples.size() && actual.physicalSamples[sample].time < elapsed) {
                const auto& observed = actual.physicalSamples[sample++];
                sameSample(observed, scan(heads_, observed.time, boundaries));
            }
            const auto event = data_.events[event_];
            const int clustersBefore = scan(heads_, elapsed, false).clusters;
            CHECK(event.edit.type != EditType::BIND_NS);
            const int molecule = identities_.at(event.index);
            apply();
            const int clustersAfter = scan(heads_, elapsed, false).clusters;
            ++count.events;
            switch (event.edit.type) {
                case EditType::SLIDE_LEFT:
                case EditType::SLIDE_RIGHT: {
                    const int next = event.index + (event.edit.type == EditType::SLIDE_LEFT ? -1 : 1);
                    identities_.erase(event.index);
                    CHECK(identities_.emplace(next, molecule).second);
                    ++count.slides;
                    count.splits += clustersAfter > clustersBefore;
                    count.merges += clustersAfter < clustersBefore;
                    break;
                }
                case EditType::UNBIND_NS: {
                    CHECK(!departures[molecule]);
                    departures[molecule] = elapsed;
                    identities_.erase(event.index);
                    auto& curve = curves.at(groupForMolecule.at(molecule));
                    const int remaining = curve.back().second - 1;
                    curve.emplace_back(elapsed, remaining);
                    ++count.departures;
                    break;
                }
                case EditType::UNBIND_S:
                    CHECK(heads_.at(event.index).binding == StateType::BOUND_NS);
                    CHECK(identities_.at(event.index) == molecule && !departures[molecule]);
                    ++count.stateSwitches;
                    break;
                case EditType::BIND_S:
                    CHECK(heads_.at(event.index).binding == StateType::BOUND_S && !departures[molecule]);
                    ++count.stateSwitches;
                    break;
                case EditType::SWITCH_SIDE: break;
                case EditType::BIND_NS: throw std::logic_error("Unexpected binding during washout");
            }
            int survivors = 0;
            for (const auto& curve : curves) survivors += curve.back().second;
            CHECK(survivors == static_cast<int>(heads_.size()) && identities_.size() == heads_.size());
        }
        CHECK(heads_.empty() && actual.completed && actual.remainingBoundProteins == 0);
        while (sample < actual.physicalSamples.size()) {
            const auto& observed = actual.physicalSamples[sample++];
            sameSample(observed, scan(heads_, observed.time, boundaries));
        }
        for (std::size_t i = 0; i < departures.size(); ++i) {
            CHECK(departures[i] == actual.molecules[i].dissociationTime);
        }
        for (std::size_t i = 0; i < curves.size(); ++i) {
            const auto& curve = curves[i];
            const auto& cluster = actual.clusters[i];
            CHECK(actual.survivalTrajectory(cluster.id) == curve);
            CHECK(cluster.firstDissociationTime == curve.at(1).first && cluster.washoutTime == curve.back().first);
            CHECK(cluster.survivors == 0 && !cluster.censored);
        }
    }

private:
    void apply() {
        const auto [head, edit] = data_.events.at(event_++);
        if (edit.type == EditType::BIND_NS) {
            CHECK(heads_.emplace(head, PhysicalMolecule{head, widths_.at(edit.protein - 1), edit.protein,
                                                       edit.strandSide, StateType::BOUND_NS}).second);
        } else {
            auto& molecule = heads_.at(head);
            CHECK(molecule.protein == edit.protein);
            switch (edit.type) {
                case EditType::SLIDE_LEFT:
                case EditType::SLIDE_RIGHT: {
                    auto moved = molecule;
                    moved.head += edit.type == EditType::SLIDE_LEFT ? -1 : 1;
                    heads_.erase(head);
                    CHECK(heads_.emplace(moved.head, moved).second);
                    break;
                }
                case EditType::BIND_S: molecule.binding = StateType::BOUND_S; break;
                case EditType::UNBIND_S: molecule.binding = StateType::BOUND_NS; break;
                case EditType::SWITCH_SIDE: molecule.side = edit.strandSide; break;
                case EditType::UNBIND_NS:
                    CHECK(molecule.binding == StateType::BOUND_NS);
                    heads_.erase(head);
                    break;
                case EditType::BIND_NS: break;
            }
        }
        CHECK(heads_.size() == static_cast<std::size_t>(data_.occupancy.at(event_)));
    }

    const TrajectoryData& data_;
    std::vector<int> widths_;
    Heads heads_;
    std::map<int, int> identities_;
    std::size_t event_ = 0;
};

void independentReplay() {
    Fixture fixture;
    ReplayCounts all;
    for (unsigned seed : {5, 17, 43, 71}) {
        auto chain = fixture.chain();
        run(chain, tracking(), seed, 3);
        Replay replay(chain);
        const auto& markers = chain.getOccupancyMarkers();
        for (const auto& iter : chain.getClusterTrackingResults()->iterations) {
            replay.validateWashout(iter, markers.at(2 * iter.iterationId), markers.at(2 * iter.iterationId + 1), all, false);
        }
    }
    std::cout << "Events=" << all.events << ", departures=" << all.departures << ", slides=" << all.slides
              << ", binding-state switches=" << all.stateSwitches << ", slide-induced splits=" << all.splits
              << ", slide-induced merges=" << all.merges << ", identity and departure mismatches=0\n";
    CHECK(all.events && all.departures && all.slides && all.stateSwitches && all.splits && all.merges);
}

struct ReferenceAggregate {
    int clusters = 0, completed = 0, censored = 0;
    long double sum = 0;
    std::vector<std::int64_t> observed, remaining;
};

void closeSum(double actual, long double expected, int count) {
    const long double tolerance = 8 * std::numeric_limits<double>::epsilon() *
                                  std::max(1, count) * std::max(1.0L, std::abs(expected));
    CHECK(std::abs(actual - expected) <= tolerance);
}

void compareAggregates(const ClusterTrackingResult& detailed, const ClusterTrackingResult& actual,
                       const std::function<bool(int)>& selects = [](int) { return true; }) {
    CHECK(detailed.aggregateTimes == actual.aggregateTimes);
    CHECK(detailed.observedIterations == actual.observedIterations);
    CHECK(detailed.initialSizeDistribution == actual.initialSizeDistribution);
    std::map<int, ReferenceAggregate> expected;
    for (const auto& iter : detailed.iterations) {
        for (const auto& cluster : iter.clusters) {
            if (!selects(cluster.size())) continue;
            auto& ref = expected[cluster.size()];
            ++ref.clusters;
            if (cluster.washoutTime) {
                ++ref.completed;
                ref.sum += *cluster.washoutTime;
            } else {
                ++ref.censored;
            }
            ref.observed.resize(actual.aggregateTimes.size());
            ref.remaining.resize(actual.aggregateTimes.size());
            for (std::size_t bin = 0; bin < actual.aggregateTimes.size(); ++bin) {
                const double time = actual.aggregateTimes[bin];
                if (cluster.censored && time > iter.observationDuration) continue;
                ++ref.observed[bin];
                for (int id : cluster.moleculeIds) {
                    const auto departure = iter.molecules.at(id).dissociationTime;
                    ref.remaining[bin] += !departure || *departure > time;
                }
            }
        }
    }
    CHECK(expected.size() == actual.byInitialSize.size());
    for (const auto& [size, ref] : expected) {
        const auto& data = actual.byInitialSize.at(size);
        CHECK(data.clusters == ref.clusters && data.completed == ref.completed && data.censored == ref.censored);
        CHECK(data.observedClusters == ref.observed && data.survivingProteins == ref.remaining);
        closeSum(data.completedTimeSum, ref.sum, ref.completed);
    }
}

void sameDetailedIteration(const ClusterWashoutIteration& actual, const ClusterWashoutIteration& ref) {
    CHECK(actual.iterationId == ref.iterationId && actual.retention == ClusterRetention::DETAILED);
    CHECK(actual.observationDuration == ref.observationDuration && actual.completed == ref.completed);
    CHECK(actual.initialBoundProteins == ref.initialBoundProteins && actual.remainingBoundProteins == ref.remainingBoundProteins);
    CHECK(actual.clusters.size() == ref.clusters.size() && actual.molecules.size() == ref.molecules.size());
    CHECK(actual.summaries.empty());
    for (std::size_t i = 0; i < ref.clusters.size(); ++i) {
        sameCluster(actual.clusters[i], ref.clusters[i]);
        CHECK(actual.clusters[i].moleculeIds == ref.clusters[i].moleculeIds);
    }
    for (std::size_t i = 0; i < ref.molecules.size(); ++i) sameMolecule(actual.molecules[i], ref.molecules[i]);
}

void recordingEquivalence() {
    Fixture fixture;
    auto disabled = fixture.chain();
    auto detailed = fixture.chain();
    auto config = tracking();
    config.physicalSamplingTimes = {0, 0.1, 1, 5, 100};
    config.recordSampleBoundaries = true;
    run(disabled, {}, 20, 9);
    run(detailed, config, 20, 9);
    CHECK(!disabled.getClusterTrackingResults());
    samePhysicalRun(detailed, disabled);
    const auto reference = detailed.getClusterTrackingResults();
    compareAggregates(*reference, *reference);
    std::int64_t count = 0, completed = 0;
    for (const auto& [size, data] : reference->byInitialSize) {
        count += data.clusters;
        completed += data.completed;
    }
    for (auto retention : {ClusterRetention::WASHOUT_TIMES_ONLY, ClusterRetention::AGGREGATE_ONLY}) {
        auto chain = fixture.chain();
        config.retention = retention;
        run(chain, config, 20, 9);
        samePhysicalRun(chain, disabled);
        const auto result = chain.getClusterTrackingResults();
        compareAggregates(*reference, *result);
        CHECK(result->iterations.size() == reference->iterations.size()); // Sampling retains iteration envelopes.
        for (std::size_t i = 0; i < result->iterations.size(); ++i) {
            const auto& actual = result->iterations[i];
            const auto& ref = reference->iterations[i];
            CHECK(actual.iterationId == ref.iterationId && actual.observationDuration == ref.observationDuration);
            CHECK(actual.initialSizeDistribution == ref.initialSizeDistribution);
            CHECK(actual.physicalSamples.size() == ref.physicalSamples.size());
            for (std::size_t j = 0; j < ref.physicalSamples.size(); ++j) sameSample(actual.physicalSamples[j], ref.physicalSamples[j]);
            CHECK(actual.molecules.empty() && actual.clusters.empty());
            expectError<std::logic_error>([&] { actual.survivalTrajectory(0); });
            if (retention == ClusterRetention::WASHOUT_TIMES_ONLY) {
                CHECK(actual.summaries.size() == ref.clusters.size());
                for (std::size_t j = 0; j < ref.clusters.size(); ++j) {
                    sameCluster(actual.summaries[j], ref.clusters[j]);
                    CHECK(actual.summaries[j].initialSize == ref.clusters[j].size());
                }
            } else {
                CHECK(actual.summaries.empty());
            }
        }
    }
    auto unsampled = fixture.chain();
    config.physicalSamplingTimes.clear();
    config.selection.minimum = 2;
    run(unsampled, config, 20, 9);
    samePhysicalRun(unsampled, disabled);
    const auto result = unsampled.getClusterTrackingResults();
    CHECK(result->iterations.empty());
    compareAggregates(*reference, *result, [](int size) { return size >= 2; });
    std::cout << "9 identical seeded runs per configuration; detailed clusters=" << count
              << ", completed=" << completed << ", maximum grid counter difference=0\n";
}

void detailedLimits(int threads) {
    Fixture fixture;
    constexpr int count = 20;
    auto ref = fixture.chain();
    run(ref, tracking(), 40, count, threads);
    const auto baseline = ref.getClusterTrackingResults();
    CHECK(baseline->iterations.size() == count && baseline->physicalDetections == count);
    for (int limit : {0, 1, 5, 20}) {
        auto chain = fixture.chain();
        auto config = tracking();
        config.retention = ClusterRetention::AGGREGATE_ONLY;
        config.detailedIterations = limit;
        run(chain, config, 40, count, threads, RecordingMode::WASHOUT_ONLY, 3);
        CHECK(chain.getNumFullTrajectories() == 3 && chain.getNumSimulatedIterations() == count);
        CHECK(*chain.getWashoutDurations() == *ref.getWashoutDurations());
        CHECK(chain.getEvents().size() == ref.getOccupancyMarkers().at(5).eventCount);
        CHECK(std::equal(chain.getEventTimes().begin(), chain.getEventTimes().end(), ref.getEventTimes().begin()));
        CHECK(chain.getRecordedRuntime() == ref.getOccupancyMarkers().at(5).time);
        const auto result = chain.getClusterTrackingResults();
        CHECK(result->iterations.size() == static_cast<std::size_t>(limit));
        for (int i = 0; i < limit; ++i) sameDetailedIteration(result->iterations[i], baseline->iterations[i]);
        compareAggregates(*baseline, *result);
    }
    for (int limit : {-1, 21}) {
        auto config = tracking();
        config.detailedIterations = limit;
        expectError<std::invalid_argument>([&] { run(ref, config, 40, count, threads); });
        CHECK(ref.getClusterTrackingResults() == baseline);
    }
    auto chain = fixture.chain();
    auto config = tracking();
    config.detailedIterations = 0;
    run(chain, config, 40, count, threads, RecordingMode::WASHOUT_ONLY);
    const auto compact = chain.getClusterTrackingResults();
    CHECK(compact->iterations.size() == count);
    for (const auto& iter : compact->iterations) {
        CHECK(iter.retention == ClusterRetention::WASHOUT_TIMES_ONLY && iter.clusters.empty() && iter.molecules.empty());
    }
    compareAggregates(*baseline, *compact);
    std::cout << (threads ? "OpenMP" : "Serial") << ": limits 0/1/5/20, 3 full Gillespie trajectories, 20 aggregate iterations\n";
}

void trajectoryRecording() {
    Fixture fixture;
    auto full = fixture.chain();
    run(full, tracking(), 50, 20);
    const auto reference = full.getClusterTrackingResults();
    for (auto mode : {RecordingMode::FULL_TRAJECTORY, RecordingMode::WASHOUT_ONLY}) {
        for (auto retention : {ClusterRetention::DETAILED, ClusterRetention::WASHOUT_TIMES_ONLY, ClusterRetention::AGGREGATE_ONLY}) {
            auto chain = fixture.chain();
            auto config = tracking();
            config.retention = retention;
            run(chain, config, 50, 20, 0, mode);
            CHECK(*full.getWashoutDurations() == *chain.getWashoutDurations());
            CHECK(full.getRuntime() == chain.getRuntime() && chain.getCurrentState() == full.getCurrentState());
            CHECK(chain.getNumAppliedEvents() == full.getNumEvents());
            if (mode == RecordingMode::FULL_TRAJECTORY) samePhysicalRun(chain, full);
            else {
                CHECK(chain.getNumFullTrajectories() == 0 && chain.getTrajectoryData()->events.capacity() == 0);
                expectError<std::logic_error>([&] { chain.getEvents(); });
            }
            const auto result = chain.getClusterTrackingResults();
            compareAggregates(*reference, *result);
            if (retention == ClusterRetention::DETAILED) {
                CHECK(result->iterations.size() == reference->iterations.size());
                for (std::size_t i = 0; i < result->iterations.size(); ++i) sameDetailedIteration(result->iterations[i], reference->iterations[i]);
            }
        }
    }
    std::cout << "All six combinations of Gillespie and cluster retention match the full-history reference\n";
}

void sizeSelection() {
    Fixture fixture;
    auto reference = fixture.chain();
    run(reference, tracking(), 12, 1, 0, RecordingMode::FULL_TRAJECTORY, {}, 0);
    const auto baseline = reference.getClusterTrackingResults();
    using Sizes = std::vector<int>;
    const std::vector<std::pair<ClusterSizeSelection, std::function<bool(int)>>> cases = {
        {{}, [](int) { return true; }},
        {{Sizes{2}, {}, {}}, [](int size) { return size == 2; }},
        {{Sizes{1, 3}, {}, {}}, [](int size) { return size == 1 || size == 3; }},
        {{{}, 2, {}}, [](int size) { return size >= 2; }},
        {{{}, {}, 2}, [](int size) { return size <= 2; }},
        {{{}, 2, 3}, [](int size) { return size >= 2 && size <= 3; }},
        {{Sizes{90}, {}, {}}, [](int) { return false; }}
    };
    CHECK(baseline->initialSizeDistribution.size() == 3);
    for (const auto& [selection, selects] : cases) {
        auto chain = fixture.chain();
        auto config = tracking();
        config.selection = selection;
        run(chain, config, 12, 1, 0, RecordingMode::FULL_TRAJECTORY, {}, 0);
        samePhysicalRun(chain, reference);
        const auto result = chain.getClusterTrackingResults();
        compareAggregates(*baseline, *result, selects);
        const auto& actual = result->iterations.at(0);
        const auto& original = baseline->iterations.at(0);
        std::size_t i = 0;
        int moleculeId = 0;
        for (const auto& cluster : original.clusters) {
            if (!selects(cluster.size())) continue;
            const auto& filtered = actual.clusters.at(i++);
            sameCluster(filtered, cluster);
            CHECK(filtered.size() == cluster.size());
            for (std::size_t j = 0; j < filtered.moleculeIds.size(); ++j) {
                auto expected = original.molecules.at(cluster.moleculeIds[j]);
                CHECK(filtered.moleculeIds[j] == moleculeId);
                expected.id = moleculeId++;
                sameMolecule(actual.molecules.at(filtered.moleculeIds[j]), expected);
            }
        }
        CHECK(i == actual.clusters.size() && static_cast<std::size_t>(moleculeId) == actual.molecules.size());
    }
    for (const auto& selection : std::vector<ClusterSizeSelection>{
        {Sizes{}, {}, {}}, {Sizes{1, 1}, {}, {}}, {Sizes{0}, {}, {}},
        {Sizes{1}, 1, {}}, {{}, 3, 2}, {{}, {}, 0}
    }) {
        auto config = tracking();
        config.selection = selection;
        expectError<std::invalid_argument>([&] { run(reference, config, 12); });
    }
    std::cout << "Seven filter cases match manual selection; six invalid filter configurations rejected\n";
}

void physicalSampling() {
    Fixture fixture;
    auto reference = fixture.chain();
    run(reference, tracking(), 17);
    const auto& markers = reference.getOccupancyMarkers();
    const double start = markers.front().time;
    const double duration = markers.back().time - start;
    std::vector<double> times{0};
    std::set<std::size_t> expectedScans{markers.front().eventCount};
    const auto& events = reference.getEventTimes();
    for (std::size_t i = markers.front().eventCount; i < events.size(); ++i) {
        const double elapsed = events[i] - start;
        const double prev = times.back();
        times.push_back(prev + (elapsed - prev) / 3);
        times.push_back(prev + (elapsed - prev) * 2 / 3);
        times.push_back(elapsed);
        if (i + 1 < events.size()) expectedScans.insert(i + 1);
    }
    times.push_back(duration + 1);
    auto config = tracking();
    config.recordSampleBoundaries = true;
    config.physicalSamplingTimes = times;
    auto explicitChain = fixture.chain(), intervalChain = fixture.chain();
    run(explicitChain, config, 17);
    samePhysicalRun(explicitChain, reference);
    const auto explicitResult = explicitChain.getClusterTrackingResults();
    CHECK(explicitResult->physicalDetections == expectedScans.size());
    const auto validate = [&](const auto& chain, const auto& result, const auto& expectedTimes) {
        const auto& iteration = result->iterations.at(0);
        CHECK(iteration.physicalSamples.size() == expectedTimes.size());
        for (std::size_t i = 0; i < expectedTimes.size(); ++i) CHECK(iteration.physicalSamples[i].time == expectedTimes[i]);
        Replay replay(chain);
        ReplayCounts counts;
        replay.validateWashout(iteration, markers.front(), markers.back(), counts, true);
        CHECK(counts.splits && counts.merges);
    };
    validate(explicitChain, explicitResult, times);

    config.physicalSamplingTimes.clear();
    config.physicalSamplingInterval = 0.05;
    run(intervalChain, config, 17);
    const auto intervalResult = intervalChain.getClusterTrackingResults();
    samePhysicalRun(intervalChain, reference);
    std::vector<double> interval;
    for (std::size_t i = 0; i * 0.05 <= duration; ++i) interval.push_back(i * 0.05);
    validate(intervalChain, intervalResult, interval);
    CHECK(intervalResult->physicalDetections <= interval.size());
    for (const auto& invalid : std::vector<std::vector<double>>{
        {-1}, {0, 0}, {2, 1}, {std::numeric_limits<double>::quiet_NaN()}
    }) {
        config.physicalSamplingTimes = invalid;
        config.physicalSamplingInterval.reset();
        expectError<std::invalid_argument>([&] { run(intervalChain, config, 17); });
        config.physicalSamplingTimes.clear();
        config.aggregateTimes = invalid;
        expectError<std::invalid_argument>([&] { run(intervalChain, config, 17); });
        config.aggregateTimes = tracking().aggregateTimes;
        CHECK(intervalChain.getClusterTrackingResults() == intervalResult);
    }
    std::cout << "Explicit samples=" << times.size() << ", interval samples=" << interval.size()
              << ", initial scans=1/run, additional explicit scans=" << explicitResult->physicalDetections - 1
              << ", additional interval scans=" << intervalResult->physicalDetections - 1 << '\n';
}

void detectorFrequency() {
    Fixture fixture;
    auto chain = fixture.chain();
    auto config = tracking();
    config.retention = ClusterRetention::AGGREGATE_ONLY;
    run(chain, config, 17, 400, 0, RecordingMode::WASHOUT_ONLY);
    const auto result = chain.getClusterTrackingResults();
    CHECK(result->physicalDetections == 400 && result->observedIterations == 400);
    CHECK(result->localEdits > 4000 && result->iterations.empty());
    CHECK(chain.getNumAppliedEvents() > result->localEdits && chain.getNumWashoutWorkers() == 1);
    std::cout << "Initial scans=" << result->physicalDetections << ", sampling scans=0, washout edits="
              << result->localEdits << '\n';
}

CoopTFParameters constantRate(double rate) {
    CoopTFParameters p;
    p.bindNsRate = 0;
    p.bindSRate = p.unbindSRate = p.slideRate = p.switchRate = 0;
    p.unbindNsRate = rate;
    return p;
}

// At site 0, the initially bound protein can leave only after a helper binds
// on site 1. The helper remains bound until the first protein leaves.
class RescueProtein final : public Protein {
public:
    explicit RescueProtein(bool helper) : Protein(2, 1), helper_(helper) {}

    double computeRate(const State&, const Edit& edit,
                       const std::vector<std::unique_ptr<SubChain>>& chain,
                       int site, const std::vector<float>&) const override {
        if (site != static_cast<int>(helper_)) return 0;
        if (edit.type == EditType::BIND_NS && helper_ && !getNoOnBinding()) return 100;
        if (edit.type != EditType::UNBIND_NS || !getNoOnBinding()) return 0;
        const bool neighborBound = !chain.at(1 - site)->getCurrentState().isFree();
        if (helper_) return neighborBound ? 0 : 1;
        return neighborBound ? 1 : 0;
    }

private:
    bool helper_;
};

void censoring() {
    auto topo = topology({constantRate(0), constantRate(1)});
    std::vector<State> initial(5);
    initial[0] = {StateType::BOUND_NS, 1, 1};
    initial[3] = {StateType::BOUND_NS, 1, 2};
    auto config = tracking();
    config.physicalSamplingTimes = {0, 100};
    MultiTFMarkovChain empty(5, topo), stalled(5, topo, initial), diagnostic(5, topo, initial);
    run(empty, config, 7, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 0);
    const auto& emptyResult = empty.getClusterTrackingResults()->iterations.at(0);
    CHECK(emptyResult.completed && emptyResult.observationDuration == 0 && emptyResult.clusters.empty());
    CHECK(emptyResult.physicalSamples.size() == 2);
    for (const auto& sample : emptyResult.physicalSamples) sameSample(sample, scan({}, sample.time, false));

    std::ostringstream output;
    diagnostic.setSeed(7);
    const auto capped = diagnostic.clusterWashoutTest(0, output, 0, {}, false);
    CHECK(capped.terminationReason == "max_events" && capped.remainingBoundProteins == 2);
    CHECK(capped.clusters.size() == 2 && capped.molecules.size() == 2);
    for (const auto& cluster : capped.clusters) CHECK(cluster.censored && !cluster.washoutTime);
    for (const auto& molecule : capped.molecules) CHECK(!molecule.dissociationTime);
    diagnostic.setSeed(7);
    const auto ref = diagnostic.clusterWashoutTest(0, output, {}, {}, false);
    CHECK(ref.terminationReason == "no_enabled_events" && ref.duration > 0);
    config.physicalSamplingTimes = {0, ref.duration, ref.duration + 1};
    config.aggregateTimes = config.physicalSamplingTimes;
    expectError<std::runtime_error>([&] { run(stalled, config, 7, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 0); });
    CHECK(!stalled.getWashoutDurations());
    const auto retained = stalled.getClusterTrackingResults();
    const auto& result = retained->iterations.at(0);
    CHECK(!result.completed && result.observationDuration == ref.duration && result.remainingBoundProteins == 1);
    CHECK(result.physicalSamples.size() == 2 && result.physicalSamples.back().time == ref.duration);
    CHECK(result.physicalSamples.back().boundProteins == 1 && !result.molecules[0].dissociationTime);
    for (std::size_t i = 0; i < ref.molecules.size(); ++i) sameMolecule(result.molecules.at(i), ref.molecules.at(i));
    for (std::size_t i = 0; i < ref.clusters.size(); ++i) sameCluster(result.clusters.at(i), ref.clusters.at(i));
    compareAggregates(*retained, *retained);
    CHECK(retained->byInitialSize.at(1).completed == 1 && retained->byInitialSize.at(1).censored == 1);
    CHECK(!topo.getProteinForSubChain(0)->getNoOnBinding());

    // The permanently bound protein still stalls with a different seed. A valid
    // zero-cycle request must nevertheless reset and publish a fresh result.
    run(stalled, config, 17, 0, 0, RecordingMode::WASHOUT_ONLY, {}, 0);
    CHECK(stalled.getClusterTrackingResults()->observedIterations == 0);
    CHECK(stalled.getWashoutDurations()->empty() && retained->observedIterations == 1);
    std::vector<std::unique_ptr<Protein>> rescueModels;
    rescueModels.push_back(std::make_unique<RescueProtein>(false));
    rescueModels.push_back(std::make_unique<RescueProtein>(true));
    SingleStrandTopo rescueTopology(std::move(rescueModels));
    MultiTFMarkovChain rescue(2, rescueTopology, {{StateType::BOUND_NS, 1, 1}, {}});
    expectError<std::runtime_error>([&] { run(rescue, config, 7, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 0); });
    CHECK(!rescue.getClusterTrackingResults()->iterations.at(0).completed);
    run(rescue, config, 8, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 1);
    const auto& recovered = rescue.getClusterTrackingResults()->iterations.at(0);
    CHECK(recovered.completed && recovered.initialBoundProteins == 2 && recovered.remainingBoundProteins == 0);
    std::cout << "Capped diagnostic and stalled production preserve censoring; one completed and one censored cluster\n";
}

#ifdef _OPENMP
void parallelCorrectness() {
    Fixture fixture;
    constexpr int count = 23;
    const auto config = tracking();
    auto serial = fixture.chain();
    run(serial, config, 36, 1);
    std::cout << "Requested/actual workers     Iterations   Mean washout duration\n";
    for (int threads : {1, 2, 4, 11}) {
        auto full = fixture.chain(), neutral = fixture.chain(), repeat = fixture.chain(), reduced = fixture.chain();
        run(full, config, 36, count, threads);
        run(neutral, {}, 36, count, threads);
        run(repeat, config, 36, count, threads);
        samePhysicalRun(full, neutral);
        samePhysicalRun(full, repeat);
        const auto result = full.getClusterTrackingResults();
        const auto repeated = repeat.getClusterTrackingResults();
        CHECK(!neutral.getClusterTrackingResults());
        CHECK(result->observedIterations == count && result->physicalDetections == count);
        CHECK(full.getNumSimulatedIterations() == count && result->iterations.size() == count);
        sameDetailedIteration(result->iterations.at(0), serial.getClusterTrackingResults()->iterations.at(0));
        for (int i = 0; i < count; ++i) {
            const auto& iter = result->iterations.at(i);
            CHECK(iter.iterationId == i && iter.completed);
            CHECK(iter.observationDuration == full.getWashoutDurations()->at(i));
            for (std::size_t j = 0; j < iter.molecules.size(); ++j) CHECK(iter.molecules[j].id == static_cast<int>(j));
            for (std::size_t j = 0; j < iter.clusters.size(); ++j) CHECK(iter.clusters[j].id == static_cast<int>(j));
            sameDetailedIteration(iter, repeated->iterations.at(i));
        }
        auto pooled = config;
        pooled.retention = ClusterRetention::AGGREGATE_ONLY;
        pooled.detailedIterations = 5;
        run(reduced, pooled, 36, count, threads, RecordingMode::WASHOUT_ONLY, 3);
        CHECK(*reduced.getWashoutDurations() == *full.getWashoutDurations());
        compareAggregates(*result, *reduced.getClusterTrackingResults());
        CHECK(reduced.getClusterTrackingResults()->iterations.size() == 5 && reduced.getNumFullTrajectories() == 3);
        for (int i = 0; i < 5; ++i) sameDetailedIteration(reduced.getClusterTrackingResults()->iterations[i], result->iterations[i]);
        const auto& durations = *full.getWashoutDurations();
        const double mean = std::accumulate(durations.begin(), durations.end(), 0.0) / count;
        CHECK(full.getNumWashoutWorkers() == threads);
        CHECK(reduced.getNumAppliedEvents() == full.getNumEvents());
        std::cout << std::setw(20) << threads << '/' << full.getNumWashoutWorkers()
                  << std::setw(17) << count << std::setw(24) << mean << '\n';
    }
}
#endif

struct Moments {
    double sum = 0;
    void add(double value) { sum += value; }
    double mean(int n) const { return sum / n; }
};

void withinSamplingError(double observed, double expected, double standardError) {
    if (std::abs(observed - expected) > 5 * standardError + 1e-12) {
        std::ostringstream message;
        message << "Observed " << observed << ", expected " << expected << " within 5 SE (" << standardError << ')';
        throw std::runtime_error(message.str());
    }
}

void analyticalDissociation() {
    constexpr double mu = 1.3;
    constexpr int observations = 2400;
    const auto topo = topology({constantRate(mu)});
    auto config = tracking();
    config.aggregateTimes = {0, 0.2, 0.5, 1, 2.0, 3.0};
    auto aggregate = config;
    aggregate.retention = ClusterRetention::AGGREGATE_ONLY;
    std::mt19937 seeds(190254);
    std::cout << "Size     n   Expected mean   Observed mean   Relative error      MC SE\n";
    for (int size : {1, 2, 5, 10}) {
        Moments first, extinction;
        std::vector<int> remaining(config.aggregateTimes.size()), survivingClusters(remaining.size());
        const std::vector<State> initial(size, {StateType::BOUND_NS, 1, 1});
        for (int replicate = 0; replicate < observations; ++replicate) {
            MultiTFMarkovChain detailed(size, topo, initial), pooled(size, topo, initial);
            const auto seed = seeds();
            run(detailed, config, seed, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 0);
            run(pooled, aggregate, seed, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 0);
            const auto full = detailed.getClusterTrackingResults();
            const auto summary = pooled.getClusterTrackingResults();
            CHECK(summary->iterations.empty());
            compareAggregates(*full, *summary);
            CHECK(full->localEdits == static_cast<std::size_t>(size));
            const auto& iteration = full->iterations.at(0);
            CHECK(iteration.clusters.size() == 1 && iteration.initialBoundProteins == size);
            const auto& cluster = iteration.clusters.at(0);
            CHECK(cluster.washoutTime && cluster.firstDissociationTime);
            first.add(*cluster.firstDissociationTime);
            extinction.add(*cluster.washoutTime);
            for (std::size_t bin = 0; bin < remaining.size(); ++bin) {
                remaining[bin] += summary->byInitialSize.at(size).survivingProteins[bin];
                survivingClusters[bin] += *cluster.washoutTime > config.aggregateTimes[bin];
            }
        }
        double mean = 0, variance = 0;
        for (int k = 1; k <= size; ++k) {
            mean += 1.0 / (mu * k);
            variance += 1.0 / (mu * mu * k * k);
        }
        const double observed = extinction.mean(observations);
        const double se = std::sqrt(variance / observations);
        withinSamplingError(observed, mean, se);
        const double meanFirst = 1.0 / (mu * size);
        withinSamplingError(first.mean(observations), meanFirst, meanFirst / std::sqrt(observations));
        for (std::size_t i = 0; i < remaining.size(); ++i) {
            const double p = std::exp(-mu * config.aggregateTimes[i]);
            const double survival = 1 - std::pow(1 - p, size);
            withinSamplingError(static_cast<double>(remaining[i]) / (observations * size),
                                p, std::sqrt(p * (1 - p) / (observations * size)));
            withinSamplingError(static_cast<double>(survivingClusters[i]) / observations,
                                survival, std::sqrt(survival * (1 - survival) / observations));
        }
        std::cout << std::setw(4) << size << std::setw(6) << observations << std::fixed << std::setprecision(5)
                  << std::setw(16) << mean << std::setw(16) << observed << std::setw(17)
                  << (observed - mean) / mean << std::setw(14) << se << "   PASS\n";
    }
    std::cout << "First departures, grid protein survival and detailed extinction survival passed five-SE bounds\n";
}

#ifdef _OPENMP
void parallelStatistics() {
    constexpr int size = 5, cycles = 1600;
    constexpr double mu = 1.3;
    auto model = constantRate(mu);
    model.bindNsRate = 5000;
    const auto topo = topology({model});
    double expected = 0, variance = 0;
    for (int k = 1; k <= size; ++k) {
        expected += 1.0 / (mu * k);
        variance += 1.0 / (mu * mu * k * k);
    }
    auto config = tracking();
    config.selection.sizes = std::vector<int>{size};
    config.retention = ClusterRetention::AGGREGATE_ONLY;
    for (int threads : {0, 1, 2, 4, 11}) {
        MultiTFMarkovChain chain(size, topo);
        run(chain, config, 704, cycles, threads, RecordingMode::WASHOUT_ONLY, {}, 0.01f);
        const auto results = chain.getClusterTrackingResults();
        const auto& row = results->byInitialSize.at(size);
        CHECK(row.completed > cycles * 0.95 && row.censored == 0 && results->observedIterations == cycles);
        const double n = row.completed;
        const double observed = row.completedTimeSum / n;
        withinSamplingError(observed, expected, std::sqrt(variance / n));
        for (std::size_t i = 0; i < config.aggregateTimes.size(); ++i) {
            const double p = std::exp(-mu * config.aggregateTimes[i]);
            withinSamplingError(row.survivingProteins[i] / (size * n), p, std::sqrt(p * (1 - p) / (size * n)));
        }
        std::cout << (threads ? "OpenMP " : "Serial ") << threads << ", size-five clusters=" << row.completed
                  << ", mean=" << observed << ", expected=" << expected << '\n';
    }
}
#endif

void resetAndOwnership() {
    Fixture fixture;
    auto chain = fixture.chain();
    const auto initial = tracking();
    run(chain, initial, 45, 7);
    const auto first = chain.getClusterTrackingResults();
    const auto times = chain.getTrajectoryData();
    const auto oldSamples = times->times;
    const auto oldOriginal = first->iterations.front().molecules.front();
    const auto oldDistribution = first->initialSizeDistribution;

    auto config = initial;
    config.retention = ClusterRetention::AGGREGATE_ONLY;
    config.detailedIterations = 1;
    config.physicalSamplingTimes = {0, 0.1, 10};
    config.selection.minimum = 2;
    config.aggregateTimes = {0, 5};
#ifdef _OPENMP
    run(chain, config, 33, 5, 4, RecordingMode::WASHOUT_ONLY);
#else
    run(chain, config, 33, 5, 0, RecordingMode::WASHOUT_ONLY);
#endif
    const auto second = chain.getClusterTrackingResults();
    CHECK(second != first && second->observedIterations == 5 && second->aggregateTimes == config.aggregateTimes);
    CHECK(second->iterations.size() == 5 && second->iterations.back().iterationId == 4);
    CHECK(second->iterations.back().physicalSamples.size() == 3 && second->physicalDetections >= 5);
    CHECK(second->iterations.front().retention == ClusterRetention::DETAILED);
    CHECK(second->iterations.back().retention == ClusterRetention::AGGREGATE_ONLY);
    CHECK(second->byInitialSize.empty() || second->byInitialSize.begin()->first >= 2);
    run(chain, {}, 23, 3);
    CHECK(!chain.getClusterTrackingResults() && chain.getNumSimulatedIterations() == 3);
    run(chain, initial, 23, 1, 0, RecordingMode::WASHOUT_ONLY, {}, 0);
    const auto reset = chain.getClusterTrackingResults();
    CHECK(reset->observedIterations == 1 && reset->physicalDetections == 1 && reset->localEdits == 0);
    CHECK(reset->iterations.at(0).iterationId == 0 && reset->iterations.at(0).physicalSamples.empty());
    CHECK(reset->iterations.at(0).molecules.empty() && reset->byInitialSize.empty());
    CHECK(first->iterations.size() == 7 && times->times == oldSamples && first->initialSizeDistribution == oldDistribution);
    sameMolecule(first->iterations.front().molecules.front(), oldOriginal);
    CHECK(second->iterations.size() == 5 && second->iterations.back().physicalSamples.size() == 3);
    std::cout << "Earlier immutable result and event snapshots remained intact across four runs\n";
}
}

int main() {
#ifdef _OPENMP
    omp_set_dynamic(0);
#endif
    const std::vector<std::pair<const char*, std::function<void()>>> tests = {
        {"Production vs diagnostic", productionVsDiagnostic},
        {"Independent trajectory replay", independentReplay},
        {"Simulation neutrality and recording mode equivalence", recordingEquivalence},
        {"Serial detailed iteration limits", [] { detailedLimits(0); }},
#ifdef _OPENMP
        {"OpenMP detailed iteration limits", [] { detailedLimits(4); }},
        {"Parallel correctness", parallelCorrectness},
        {"Serial and OpenMP statistical agreement", parallelStatistics},
#else
        {"OpenMP detailed iteration limits", {}},
        {"Parallel correctness", {}},
        {"Serial and OpenMP statistical agreement", {}},
#endif
        {"Independent Gillespie recording", trajectoryRecording},
        {"Cluster size filtering", sizeSelection},
        {"Physical cluster sampling", physicalSampling},
        {"Detector frequency", detectorFrequency},
        {"Censoring and stalled washout", censoring},
        {"Analytical independent dissociation", analyticalDissociation},
        {"Tracker reset and result ownership", resetAndOwnership}
    };
    int failures = 0;
    int skipped = 0;
    std::vector<std::string> statuses;
    for (const auto& [name, test] : tests) {
        std::cout << "\n==================================================\n" << name
                  << "\n==================================================\n";
        if (!test) {
            std::cout << "SKIPPED: executable built without OpenMP\n";
            statuses.emplace_back("SKIPPED");
            ++skipped;
            continue;
        }
        try {
            test();
            std::cout << "PASS\n";
            statuses.emplace_back("PASS");
        } catch (const std::exception& error) {
            std::cout << "FAIL: " << error.what() << '\n';
            statuses.emplace_back("FAIL");
            ++failures;
        }
    }
    std::cout << "\n==================================================\nFINAL SUMMARY\n";
    for (std::size_t i = 0; i < tests.size(); ++i) std::cout << std::setw(8) << statuses[i] << "  " << tests[i].first << '\n';
    std::cout << tests.size() - failures - skipped << " passed, " << failures << " failed, " << skipped << " skipped\n";
    return failures || skipped;
}
