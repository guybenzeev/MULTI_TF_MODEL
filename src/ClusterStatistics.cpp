#include "ClusterStatistics.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
constexpr double missingValue = std::numeric_limits<double>::quiet_NaN();

bool selectsSize(const InitialClusterFilter& filter, int size) {
    return !filter.initialSize || *filter.initialSize == size;
}

void validateTimes(const std::vector<double>& times) {
    double previous = -1;
    for (double time : times) {
        if (!std::isfinite(time) || time < 0 || time <= previous)
            throw std::invalid_argument("Times must be finite, nonnegative and strictly increasing.");
        previous = time;
    }
}

auto findIteration(const ClusterTrackingResult& result, int id) {
    return std::lower_bound(result.iterations.begin(), result.iterations.end(), id,
        [](const auto& iteration, int value) { return iteration.iterationId < value; });
}

using Observations = std::vector<std::pair<double, bool>>;

template <class Function>
void visitSurvival(Observations& observations, Function visit) {
    std::sort(observations.begin(), observations.end());
    auto atRisk = static_cast<std::int64_t>(observations.size());
    double survival = 1;
    for (auto it = observations.begin(); it != observations.end();) {
        const double time = it->first;
        std::int64_t exits = 0, deaths = 0;
        do {
            deaths += it->second;
            ++exits;
            ++it;
        } while (it != observations.end() && it->first == time);
        const double after = survival * (1 - static_cast<double>(deaths) / atRisk);
        visit(time, survival, after, atRisk, exits);
        survival = after;
        atRisk -= exits;
    }
}

void calculateSurvivalStatistics(ClusterSizeStatistics& result, Observations& observations,
                                 std::optional<double> horizon) {
    if (observations.empty()) return;
    double area = 0, restrictedArea = 0, last = 0, survival = 1;
    visitSurvival(observations, [&](double time, double before, double after, auto, auto) {
        area += before * (time - last);
        if (horizon && last < *horizon) restrictedArea += before * (std::min(time, *horizon) - last);
        if (!result.median && after <= 0.5) result.median = time;
        last = time;
        survival = after;
    });
    if (survival == 0) result.mean = area;
    if (horizon && (*horizon <= last || survival == 0)) result.restrictedMean = restrictedArea;

    if (!result.censored && result.completed >= 2) {
        double sumSquares = 0;
        for (const auto& [time, completed] : observations) {
            (void)completed;
            const double deviation = time - *result.completedMean;
            sumSquares += deviation * deviation;
        }
        result.variance = sumSquares / (result.completed - 1);
        result.standardDeviation = std::sqrt(*result.variance);
    }
}

ClusterSizeStatistics pooledStatistics(const ClusterSizeAggregate& aggregate) {
    ClusterSizeStatistics stats;
    stats.clusters = aggregate.clusters;
    stats.completed = aggregate.completed;
    stats.censored = aggregate.censored;
    if (stats.completed) stats.completedMean = aggregate.completedTimeSum / stats.completed;
    if (!stats.censored) stats.mean = stats.completedMean;
    return stats;
}

std::vector<std::size_t> gridIndices(const std::vector<double>& grid, const std::vector<double>& times) {
    std::vector<std::size_t> indices;
    if (grid.empty()) return indices;
    for (double t : times) {
        const auto it = std::lower_bound(grid.begin(), grid.end(), t);
        if (it == grid.end() || *it != t) return {};
        indices.push_back(it - grid.begin());
    }
    return indices;
}
}

void InitialClusterFilter::validate() const {
    if ((initialSize && *initialSize <= 0) || (iterationId && *iterationId < 0) ||
        (specificCount && *specificCount < 0))
        throw std::invalid_argument("Use positive initial size and nonnegative iteration and specific counts.");
    for (const auto& [protein, count] : proteinCounts) {
        if (protein <= 0 || count < 0)
            throw std::invalid_argument("Composition uses one-based protein IDs and nonnegative counts.");
    }
}

int ClusterView::iterationId() const { return iteration_->iterationId; }
bool ClusterView::detailed() const { return iteration_->retention == ClusterRetention::DETAILED; }
int ClusterView::id() const { return detailed() ? cluster().id : summary().id; }
int ClusterView::size() const { return detailed() ? cluster().size() : summary().initialSize; }
int ClusterView::left() const { return detailed() ? cluster().left : summary().left; }
int ClusterView::right() const { return detailed() ? cluster().right : summary().right; }
int ClusterView::specificCount() const { return detailed() ? cluster().specificCount : summary().specificCount; }
int ClusterView::nonspecificCount() const { return detailed() ? cluster().nonspecificCount : summary().nonspecificCount; }
int ClusterView::survivors() const { return detailed() ? cluster().survivors : summary().survivors; }
bool ClusterView::censored() const { return detailed() ? cluster().censored : summary().censored; }
double ClusterView::observationDuration() const { return iteration_->observationDuration; }
std::optional<double> ClusterView::firstDissociationTime() const {
    return detailed() ? cluster().firstDissociationTime : summary().firstDissociationTime;
}
std::optional<double> ClusterView::washoutTime() const {
    return detailed() ? cluster().washoutTime : summary().washoutTime;
}
const std::unordered_map<int, int>& ClusterView::proteinComposition() const {
    return detailed() ? cluster().proteinComposition : summary().proteinComposition;
}
const std::vector<int>& ClusterView::moleculeIds() const {
    if (!detailed()) throw std::logic_error("Constituent proteins were not retained for this iteration.");
    return cluster().moleculeIds;
}
const TrackedMolecule& ClusterView::molecule(int constituentIndex) const {
    return iteration_->molecules.at(moleculeIds().at(constituentIndex));
}
std::vector<std::pair<double, int>> ClusterView::survivalTrajectory() const {
    if (!detailed()) throw std::logic_error("Constituent proteins were not retained for this iteration.");
    return iteration_->survivalTrajectory(cluster());
}

ClusterStatistics::ClusterStatistics(std::shared_ptr<const ClusterTrackingResult> results)
    : results_(std::move(results)) {
    if (!results_) throw std::invalid_argument("A cluster result snapshot is required.");
}

ClusterStatistics::Cursor::Cursor(std::shared_ptr<const ClusterTrackingResult> results,
                                  InitialClusterFilter filter, bool detailedOnly)
    : results_(std::move(results)), filter_(std::move(filter)), detailedOnly_(detailedOnly) {
    if (filter_.iterationId) iteration_ = findIteration(*results_, *filter_.iterationId) - results_->iterations.begin();
}

std::optional<ClusterView> ClusterStatistics::Cursor::next() {
    while (iteration_ < results_->iterations.size()) {
        const auto& row = results_->iterations[iteration_];
        if (filter_.iterationId && row.iterationId != *filter_.iterationId) break;
        const auto count = detailedOnly_ || row.retention == ClusterRetention::DETAILED
                         ? row.clusters.size() : row.summaries.size();
        while (cluster_ < count) {
            ClusterView view(results_, row, cluster_++);
            if (!selectsSize(filter_, view.size()) ||
                (filter_.specificCount && view.specificCount() != *filter_.specificCount)) continue;
            bool matches = true;
            for (const auto& [protein, expected] : filter_.proteinCounts) {
                const auto& composition = view.proteinComposition();
                const auto it = composition.find(protein);
                if ((it == composition.end() ? 0 : it->second) != expected) {
                    matches = false;
                    break;
                }
            }
            if (matches) return view;
        }
        ++iteration_;
        cluster_ = 0;
    }
    return {};
}

bool ClusterStatistics::hasClusterRecords() const {
    return results_->retention != ClusterRetention::AGGREGATE_ONLY || results_->detailedIterations.value_or(0) > 0;
}

std::map<int, std::int64_t> ClusterStatistics::initialSizeDistribution(std::optional<int> iterationId) const {
    if (!results_->initialSizeDistributionRecorded)
        throw std::logic_error("Initial size distribution was not recorded.");
    if (!iterationId) return results_->initialSizeDistribution;
    if (*iterationId < 0) throw std::invalid_argument("Iteration ID must be nonnegative.");
    const auto row = findIteration(*results_, *iterationId);
    if (row == results_->iterations.end() || row->iterationId != *iterationId)
        throw std::logic_error("The requested iteration's initial distribution was not retained or observed.");
    return {row->initialSizeDistribution.begin(), row->initialSizeDistribution.end()};
}

ClusterStatistics::Cursor ClusterStatistics::clusters(InitialClusterFilter filter, bool detailedOnly) const {
    filter.validate();
    if (!hasClusterRecords())
        throw std::logic_error("Aggregate-only results contain no individual cluster records.");
    if (detailedOnly && ((results_->detailedIterations && *results_->detailedIterations == 0) ||
        (results_->retention != ClusterRetention::DETAILED && !results_->detailedIterations))) {
        throw std::logic_error("No constituent records were requested for this run.");
    }
    if (filter.iterationId) {
        const auto it = findIteration(*results_, *filter.iterationId);
        if (it == results_->iterations.end() || it->iterationId != *filter.iterationId ||
            it->retention == ClusterRetention::AGGREGATE_ONLY ||
            (detailedOnly && it->retention != ClusterRetention::DETAILED))
            throw std::logic_error("The requested iteration's cluster records were not retained or observed.");
    }
    return Cursor(results_, std::move(filter), detailedOnly);
}

ClusterView ClusterStatistics::getCluster(int iterationId, int clusterId) const {
    if (clusterId < 0) throw std::invalid_argument("Cluster ID must be nonnegative.");
    InitialClusterFilter filter;
    filter.iterationId = iterationId;
    auto cursor = clusters(filter);
    while (const auto view = cursor.next()) {
        if (view->id() == clusterId) return *view;
        if (view->id() > clusterId) break;
    }
    throw std::out_of_range("The cluster was not selected in that iteration.");
}

void ClusterStatistics::requireCoverage(const InitialClusterFilter& filter, bool detailedOnly) const {
    if (filter.iterationId) {
        (void)clusters(filter, detailedOnly);
        return;
    }
    std::map<int, std::int64_t> retained;
    for (const auto& iteration : results_->iterations) {
        for (const auto& cluster : iteration.clusters) {
            if (selectsSize(filter, cluster.size())) ++retained[cluster.size()];
        }
        if (!detailedOnly) {
            for (const auto& summary : iteration.summaries) {
                if (selectsSize(filter, summary.initialSize)) ++retained[summary.initialSize];
            }
        }
    }
    for (const auto& [size, aggregate] : results_->byInitialSize) {
        if (selectsSize(filter, size) && retained[size] != aggregate.clusters)
            throw std::logic_error("This analysis needs records from all matching clusters. Choose scope RETAINED or DETAILED explicitly to analyze a subset.");
    }
}

std::vector<ClusterObservation> ClusterStatistics::observations(const InitialClusterFilter& filter,
                                                               ClusterScope scope) const {
    filter.validate();
    if (scope == ClusterScope::ALL) requireCoverage(filter, false);
    auto cursor = clusters(filter, scope == ClusterScope::DETAILED);
    std::vector<ClusterObservation> output;
    while (const auto view = cursor.next()) {
        const auto extinction = view->washoutTime();
        output.push_back({view->iterationId(), view->id(), view->size(),
                          extinction.value_or(view->observationDuration()), extinction.has_value(),
                          view->firstDissociationTime()});
    }
    return output;
}

ClusterStatistics::Cursor ClusterStatistics::detailedClusters(
        const InitialClusterFilter& filter, ClusterScope scope) const {
    filter.validate();
    if (scope == ClusterScope::ALL) {
        requireCoverage(filter, true);
    } else if (scope == ClusterScope::RETAINED) {
        auto retained = clusters(filter);
        while (const auto row = retained.next()) {
            if (!row->detailed())
                throw std::logic_error("Some retained records omit constituent data. Use DETAILED scope for only the detailed prefix.");
        }
    }
    return clusters(filter, true);
}

std::vector<ProteinObservation> ClusterStatistics::proteinObservations(
        const InitialClusterFilter& filter, ClusterScope scope) const {
    auto cursor = detailedClusters(filter, scope);
    std::vector<ProteinObservation> output;
    while (const auto row = cursor.next()) {
        for (int i = 0; i < row->size(); ++i) {
            const auto& molecule = row->molecule(i);
            output.push_back({row->iterationId(), row->id(), molecule.id, row->size(),
                molecule.dissociationTime.value_or(row->observationDuration()), molecule.dissociationTime.has_value()});
        }
    }
    return output;
}

std::map<int, ClusterSizeStatistics> ClusterStatistics::statistics(
        const InitialClusterFilter& filter, ClusterScope scope, std::optional<double> horizon) const {
    filter.validate();
    if (horizon && (!std::isfinite(*horizon) || *horizon < 0))
        throw std::invalid_argument("The restricted mean horizon must be finite and nonnegative.");

    std::map<int, ClusterSizeStatistics> output;
    if (scope == ClusterScope::ALL && !filter.needsMetadata()) {
        for (const auto& [size, aggregate] : results_->byInitialSize) {
            if (selectsSize(filter, size)) output.emplace(size, pooledStatistics(aggregate));
        }
        if (!hasClusterRecords()) {
            if (horizon) throw std::logic_error("Restricted means require individually retained extinction observations.");
            return output;
        }
    } else if (scope == ClusterScope::ALL) {
        requireCoverage(filter, false);
    }

    std::map<int, Observations> groups;
    auto cursor = clusters(filter, scope == ClusterScope::DETAILED);
    while (const auto row = cursor.next()) {
        const auto time = row->washoutTime();
        groups[row->size()].emplace_back(time.value_or(row->observationDuration()), time.has_value());
    }
    if (horizon && scope == ClusterScope::ALL && !filter.needsMetadata()) {
        for (const auto& [size, data] : output) {
            if (static_cast<std::int64_t>(groups[size].size()) != data.clusters)
                throw std::logic_error("Restricted means require all matching individual extinction observations.");
        }
    }
    for (auto& [size, observations] : groups) {
        auto it = output.find(size);
        if (it != output.end() && it->second.clusters != static_cast<std::int64_t>(observations.size())) continue;
        ClusterSizeAggregate summary;
        for (const auto& [time, completed] : observations) {
            ++summary.clusters;
            if (completed) {
                ++summary.completed;
                summary.completedTimeSum += time;
            } else {
                ++summary.censored;
            }
        }
        auto stats = pooledStatistics(summary);
        calculateSurvivalStatistics(stats, observations, horizon);
        output[size] = stats;
    }
    return output;
}

ClusterCurves ClusterStatistics::washoutCurves(std::optional<std::vector<double>> times, bool normalize,
                                               const InitialClusterFilter& filter, ClusterScope scope) const {
    filter.validate();
    ClusterCurves curves{times ? std::move(*times) : results_->aggregateTimes, {}};
    validateTimes(curves.times);
    if (curves.times.empty() && !times)
        throw std::invalid_argument("Supply evaluation times or configure an aggregate time grid.");
    const auto indices = gridIndices(results_->aggregateTimes, curves.times);
    if (scope == ClusterScope::ALL && !filter.needsMetadata() && indices.size() == curves.times.size()) {
        for (const auto& [size, aggregate] : results_->byInitialSize) {
            if (!selectsSize(filter, size)) continue;
            auto& row = curves.groups[size];
            for (auto i : indices) {
                const auto observed = aggregate.observedClusters[i];
                row.counts.push_back(observed);
                row.values.push_back(observed ? static_cast<double>(aggregate.survivingProteins[i]) /
                                     observed / (normalize ? size : 1) : missingValue);
            }
        }
        return curves;
    }
    auto cursor = detailedClusters(filter, scope);
    const auto& grid = curves.times;
    std::map<int, std::vector<std::int64_t>> differences;
    while (const auto row = cursor.next()) {
        const int size = row->size();
        auto& counts = curves.groups[size].counts;
        auto& proteins = differences[size];
        if (counts.empty()) {
            counts.resize(grid.size() + 1);
            proteins.resize(grid.size() + 1);
        }
        const auto stop = row->censored() ? std::upper_bound(grid.begin(), grid.end(), row->observationDuration()) : grid.end();
        const auto end = stop - grid.begin();
        ++counts[0];
        --counts[end];
        proteins[0] += size;
        proteins[end] -= row->survivors();
        for (int i = 0; i < size; ++i) {
            if (const auto time = row->molecule(i).dissociationTime)
                --proteins[std::lower_bound(grid.begin(), stop, *time) - grid.begin()];
        }
    }
    for (auto& [size, row] : curves.groups) {
        auto& proteins = differences.at(size);
        row.counts.pop_back();
        std::partial_sum(row.counts.begin(), row.counts.end(), row.counts.begin());
        std::partial_sum(proteins.begin(), proteins.end(), proteins.begin());
        for (std::size_t i = 0; i < grid.size(); ++i)
            row.values.push_back(row.counts[i] ? static_cast<double>(proteins[i]) / row.counts[i] /
                                 (normalize ? size : 1) : missingValue);
    }
    return curves;
}

ClusterCurves ClusterStatistics::survivalCurves(std::optional<std::vector<double>> times,
                                                const InitialClusterFilter& filter, ClusterScope scope) const {
    filter.validate();
    if (times) validateTimes(*times);
    std::map<int, Observations> groups;
    // A separate pooled path is possible only for entirely observed singleton cohorts.
    const auto grid = times ? *times : results_->aggregateTimes;
    if (scope == ClusterScope::ALL && !filter.needsMetadata() &&
        results_->retention == ClusterRetention::AGGREGATE_ONLY &&
        results_->observedIterations > static_cast<std::size_t>(results_->detailedIterations.value_or(0)) &&
        (filter.initialSize == 1 || (!filter.initialSize && results_->byInitialSize.size() == 1))) {
        const auto agg = results_->byInitialSize.find(1);
        if (agg != results_->byInitialSize.end() && !agg->second.censored && !grid.empty() &&
            gridIndices(results_->aggregateTimes, grid).size() == grid.size()) {
            auto curves = washoutCurves(grid, true, filter, scope);
            // The pooled denominator is known cohorts, not the size of the risk set.
            curves.groups.at(1).counts.clear();
            return curves;
        }
    }
    for (const auto& row : observations(filter, scope)) groups[row.initialSize].emplace_back(row.time, row.completed);
    if (!times) {
        std::vector<double> knots{0};
        for (const auto& [size, events] : groups)
            for (const auto& event : events) knots.push_back(event.first);
        std::sort(knots.begin(), knots.end());
        knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
        times = std::move(knots);
    }
    ClusterCurves curves{std::move(*times), {}};
    for (auto& [size, events] : groups) {
        auto& row = curves.groups[size];
        std::size_t bin = 0;
        double survival = 1;
        visitSurvival(events, [&](double time, double before, double after, auto risk, auto) {
            while (bin < curves.times.size() && curves.times[bin] <= time) {
                row.values.push_back(curves.times[bin] == time ? after : before);
                row.counts.push_back(risk);
                ++bin;
            }
            survival = after;
        });
        row.values.resize(curves.times.size(), survival == 0 ? 0 : missingValue);
        row.counts.resize(curves.times.size(), 0);
    }
    return curves;
}
