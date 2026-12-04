#include "ClusterWashoutRecorder.h"
#include "SubChain.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using Clock = std::chrono::steady_clock;

void validateTimes(const std::vector<double>& times) {
    double previous = -1;
    for (double time : times) {
        if (!std::isfinite(time) || time < 0 || time <= previous) {
            throw std::invalid_argument("Cluster time grids must be finite, nonnegative, and strictly increasing.");
        }
        previous = time;
    }
}

void addDifferences(std::vector<std::int64_t>& destination, const std::vector<std::int64_t>& source) {
    if (destination.empty()) destination.resize(source.size());
    for (std::size_t i = 0; i < source.size(); ++i) destination[i] += source[i];
}
}

std::vector<std::pair<double, int>> ClusterWashoutIteration::survivalTrajectory(int clusterId) const {
    if (retention != ClusterRetention::DETAILED) {
        throw std::logic_error("Constituent dissociations were not retained for this iteration.");
    }
    const auto cluster = std::find_if(clusters.begin(), clusters.end(), [&](const auto& item) {
        return item.id == clusterId;
    });
    if (cluster == clusters.end()) throw std::out_of_range("Initial cluster ID was not selected.");
    return survivalTrajectory(*cluster);
}

std::vector<std::pair<double, int>> ClusterWashoutIteration::survivalTrajectory(const InitialCluster& cluster) const {
    if (retention != ClusterRetention::DETAILED)
        throw std::logic_error("Constituent dissociations were not retained for this iteration.");
    std::vector<double> departed;
    departed.reserve(cluster.moleculeIds.size());
    for (int id : cluster.moleculeIds) {
        if (const auto time = molecules.at(id).dissociationTime) departed.push_back(*time);
    }
    std::sort(departed.begin(), departed.end());
    std::vector<std::pair<double, int>> result;
    result.reserve(departed.size() + 1);
    int survivors = cluster.size();
    result.emplace_back(0, survivors);
    for (double time : departed) result.emplace_back(time, --survivors);
    return result;
}

void ClusterWashoutRecorder::validate(const ClusterTrackingConfig& config, int iterations) {
    if (!config.enabled) return;
    config.selection.validate();
    switch (config.retention) {
        case ClusterRetention::DETAILED:
        case ClusterRetention::WASHOUT_TIMES_ONLY:
        case ClusterRetention::AGGREGATE_ONLY: break;
        default: throw std::invalid_argument("Invalid cluster retention mode.");
    }
    if (config.detailedIterations && (*config.detailedIterations < 0 || *config.detailedIterations > iterations)) {
        throw std::invalid_argument("Detailed cluster iterations must be between zero and iterations.");
    }
    validateTimes(config.aggregateTimes);
    validateTimes(config.physicalSamplingTimes);
    if (config.physicalSamplingInterval &&
        (!std::isfinite(*config.physicalSamplingInterval) || *config.physicalSamplingInterval <= 0 ||
         !config.physicalSamplingTimes.empty())) {
        throw std::invalid_argument("Use either a finite positive physical sampling interval or explicit times.");
    }
}

ClusterWashoutRecorder::ClusterWashoutRecorder(const ClusterTrackingConfig& config,
                                               std::vector<int> widths, int sides)
    : config_(config), widths_(std::move(widths)), sides_(sides),
      sampling_(config.physicalSamplingInterval.has_value() || !config.physicalSamplingTimes.empty()) {}

std::vector<PhysicalCluster> ClusterWashoutRecorder::detect(const Chain& chain) {
    const auto before = config_.measureTimings ? Clock::now() : Clock::time_point{};
    sites_.clear();
    sites_.reserve(chain.size());
    for (const auto& site : chain) sites_.push_back(site->getCurrentState());
    auto physical = ClusterDetector::detect(sites_, widths_, sides_);
    ++accumulated_.physicalDetections;
    if (config_.measureTimings) {
        accumulated_.detectionSeconds += std::chrono::duration<double>(Clock::now() - before).count();
    }
    return physical;
}

PhysicalClusterSample ClusterWashoutRecorder::summarize(const std::vector<PhysicalCluster>& physical) const {
    PhysicalClusterSample sample;
    sample.clusters = static_cast<int>(physical.size());
    if (config_.recordSampleBoundaries) sample.boundaries.reserve(physical.size());
    for (const auto& cluster : physical) {
        ++sample.sizeDistribution[cluster.size()];
        sample.maxSize = std::max(sample.maxSize, cluster.size());
        sample.boundProteins += cluster.size();
        sample.specificCount += cluster.specificCount;
        sample.nonspecificCount += cluster.nonspecificCount;
        for (const auto& molecule : cluster.molecules) {
            auto& counts = sample.proteinComposition[molecule.protein];
            if (molecule.binding == StateType::BOUND_S) ++counts.first;
            else ++counts.second;
        }
        if (config_.recordSampleBoundaries) sample.boundaries.emplace_back(cluster.left, cluster.right);
    }
    if (sample.clusters) sample.meanSize = static_cast<double>(sample.boundProteins) / sample.clusters;
    return sample;
}

void ClusterWashoutRecorder::begin(int iteration, const Chain& chain, double startTime, int occupancy) {
    iteration_ = {};
    iteration_.iterationId = iteration;
    iteration_.initialBoundProteins = occupancy;
    iteration_.retention = config_.retention;
    if (config_.detailedIterations) {
        if (iteration < *config_.detailedIterations) iteration_.retention = ClusterRetention::DETAILED;
        else if (iteration_.retention == ClusterRetention::DETAILED) {
            iteration_.retention = ClusterRetention::WASHOUT_TIMES_ONLY;
        }
    }
    startTime_ = startTime;
    sampleIndex_ = 0;
    const auto physical = detect(chain);
    if (config_.recordInitialSizeDistribution) {
        for (const auto& cluster : physical) {
            ++accumulated_.initialSizeDistribution[cluster.size()];
            if (iteration_.retention != ClusterRetention::AGGREGATE_ONLY || sampling_) {
                ++iteration_.initialSizeDistribution[cluster.size()];
            }
        }
    }
    tracker_.initialize(static_cast<int>(chain.size()), physical, startTime_, config_.selection, sides_);
    sampleValid_ = sampling_;
    if (sampling_) cachedSample_ = summarize(physical);
}

double ClusterWashoutRecorder::nextSampleTime() const {
    if (config_.physicalSamplingInterval) return sampleIndex_ * *config_.physicalSamplingInterval;
    if (sampleIndex_ < config_.physicalSamplingTimes.size()) return config_.physicalSamplingTimes[sampleIndex_];
    return std::numeric_limits<double>::infinity();
}

void ClusterWashoutRecorder::sample(const Chain& chain, double elapsed, bool inclusive, bool knownEmpty) {
    auto time = nextSampleTime();
    while (std::isfinite(time) && (time < elapsed || (inclusive && time == elapsed))) {
        if (!sampleValid_) {
            cachedSample_ = knownEmpty ? PhysicalClusterSample{} : summarize(detect(chain));
            sampleValid_ = true;
        }
        cachedSample_.time = time;
        iteration_.physicalSamples.push_back(cachedSample_);
        ++sampleIndex_;
        const double next = nextSampleTime();
        if (next <= time) throw std::overflow_error("Physical sampling interval no longer advances time.");
        time = next;
    }
}

void ClusterWashoutRecorder::beforeEdit(const Chain& chain, double absoluteTime) {
    // Strict inequality gives ties to the post-event state, even for stacked events.
    if (sampling_) sample(chain, absoluteTime - startTime_, false, false);
}

void ClusterWashoutRecorder::observe(const PastEvent& edit, double absoluteTime) {
    const auto before = config_.measureTimings ? Clock::now() : Clock::time_point{};
    tracker_.observe(edit, absoluteTime);
    ++accumulated_.localEdits;
    if (config_.measureTimings) {
        accumulated_.localTrackingSeconds += std::chrono::duration<double>(Clock::now() - before).count();
    }
    sampleValid_ = false;
}

void ClusterWashoutRecorder::accumulate(const InitialCluster& cluster, double elapsed) {
    auto& aggregate = accumulated_.byInitialSize[cluster.size()];
    ++aggregate.clusters;
    if (cluster.washoutTime) {
        ++aggregate.completed;
        aggregate.completedTimeSum += *cluster.washoutTime;
    } else {
        ++aggregate.censored;
    }
    const auto& grid = config_.aggregateTimes;
    if (grid.empty()) return;
    if (aggregate.observedClusters.empty()) {
        aggregate.observedClusters.resize(grid.size() + 1);
        aggregate.survivingProteins.resize(grid.size() + 1);
    }
    // Completed cohorts are known to stay at zero survivors. Censored cohorts
    // contribute only through the final observed configuration, inclusive.
    const auto stop = cluster.censored ? std::upper_bound(grid.begin(), grid.end(), elapsed) : grid.end();
    const auto end = stop - grid.begin();
    ++aggregate.observedClusters[0];
    --aggregate.observedClusters[end];
    aggregate.survivingProteins[0] += cluster.size();
    aggregate.survivingProteins[end] -= cluster.survivors;
    for (int id : cluster.moleculeIds) {
        const auto time = tracker_.molecules()[id].dissociationTime;
        if (time) {
            const auto bin = std::lower_bound(grid.begin(), stop, *time) - grid.begin();
            --aggregate.survivingProteins[bin];
        }
    }
}

void ClusterWashoutRecorder::finish(const Chain& chain, double absoluteTime, int occupancy, bool complete) {
    const double elapsed = absoluteTime - startTime_;
    tracker_.finish();
    iteration_.observationDuration = elapsed;
    iteration_.remainingBoundProteins = occupancy;
    iteration_.completed = complete;
    if (sampling_) {
        // Empty configurations are absorbing while binding is disabled.
        const double until = complete && !config_.physicalSamplingTimes.empty()
                           ? config_.physicalSamplingTimes.back() : elapsed;
        sample(chain, until, true, complete);
    }
    for (const auto& cluster : tracker_.clusters()) accumulate(cluster, elapsed);
    if (iteration_.retention == ClusterRetention::DETAILED) {
        auto [clusters, molecules] = tracker_.takeRecords();
        iteration_.clusters = std::move(clusters);
        iteration_.molecules = std::move(molecules);
    } else if (iteration_.retention == ClusterRetention::WASHOUT_TIMES_ONLY) {
        iteration_.summaries.reserve(tracker_.clusters().size());
        for (const auto& cluster : tracker_.clusters()) {
            iteration_.summaries.push_back({cluster.id, cluster.size(), cluster.left, cluster.right,
                cluster.specificCount, cluster.nonspecificCount, cluster.survivors, cluster.proteinComposition,
                cluster.firstDissociationTime, cluster.washoutTime, cluster.censored});
        }
    }
    ++accumulated_.observedIterations;
    if (iteration_.retention != ClusterRetention::AGGREGATE_ONLY || sampling_) {
        accumulated_.iterations.push_back(std::move(iteration_));
    }
}

void ClusterWashoutRecorder::mergeInto(ClusterTrackingResult& destination) {
    destination.observedIterations += accumulated_.observedIterations;
    destination.physicalDetections += accumulated_.physicalDetections;
    destination.localEdits += accumulated_.localEdits;
    destination.detectionSeconds += accumulated_.detectionSeconds;
    destination.localTrackingSeconds += accumulated_.localTrackingSeconds;
    for (const auto& [size, count] : accumulated_.initialSizeDistribution) {
        destination.initialSizeDistribution[size] += count;
    }
    for (const auto& [size, source] : accumulated_.byInitialSize) {
        auto& aggregate = destination.byInitialSize[size];
        aggregate.clusters += source.clusters;
        aggregate.completed += source.completed;
        aggregate.censored += source.censored;
        aggregate.completedTimeSum += source.completedTimeSum;
        addDifferences(aggregate.observedClusters, source.observedClusters);
        addDifferences(aggregate.survivingProteins, source.survivingProteins);
    }
    if (destination.iterations.empty()) destination.iterations.swap(accumulated_.iterations);
    else destination.iterations.insert(destination.iterations.end(),
        std::make_move_iterator(accumulated_.iterations.begin()),
        std::make_move_iterator(accumulated_.iterations.end()));
}

void ClusterWashoutRecorder::finalize(ClusterTrackingResult& result) {
    for (auto& [size, aggregate] : result.byInitialSize) {
        aggregate.observedClusters.resize(result.aggregateTimes.size());
        aggregate.survivingProteins.resize(result.aggregateTimes.size());
        std::partial_sum(aggregate.observedClusters.begin(), aggregate.observedClusters.end(),
                         aggregate.observedClusters.begin());
        std::partial_sum(aggregate.survivingProteins.begin(), aggregate.survivingProteins.end(),
                         aggregate.survivingProteins.begin());
    }
}
