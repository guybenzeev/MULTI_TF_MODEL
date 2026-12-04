#include "TrajectoryAnalysis.h"
#include "MultiTFMarkovChain.h"
#include "State.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace {
class Replay {
public:
    Replay(const std::vector<int>& initial, int sides, const std::vector<int>& widths)
        : ids(initial), heads(initial.size()), owners(initial.size(), -1),
          sides_(sides), widths_(widths) {
        for (std::size_t i = 0; i < ids.size(); ++i) {
            heads[i] = State::fromStateID(ids[i], sides_, widths_.size());
            if (ids[i]) footprint(static_cast<int>(i), heads[i].protein, true);
        }
    }

    template <typename Change>
    void apply(const PastEvent& event, Change change) {
        const auto& edit = event.edit;
        const int index = event.index;
        auto state = heads.at(index);
        const bool binding = edit.type == EditType::BIND_NS;
        if (edit.protein <= 0 || edit.protein > static_cast<int>(widths_.size()) ||
            edit.strandSide <= 0 || edit.strandSide > sides_ ||
            (binding ? !state.isFree() : state.protein != edit.protein)) {
            throw std::invalid_argument("Invalid trajectory edit at protein head.");
        }
        const auto write = [&](int site, const State& updated) {
            const int id = updated.getStateID(sides_, widths_.size());
            change(site, ids[site], id);
            ids[site] = id;
            heads[site] = updated;
        };
        if (edit.type == EditType::SLIDE_LEFT || edit.type == EditType::SLIDE_RIGHT) {
            if (!state.isBoundNs()) throw std::invalid_argument("Only nonspecific proteins can slide.");
            const int next = index + (edit.type == EditType::SLIDE_LEFT ? -1 : 1);
            footprint(index, state.protein, false);
            footprint(next, state.protein, true);
            write(index, {});
            write(next, {StateType::BOUND_NS, edit.strandSide, state.protein});
            return;
        }
        if (binding) footprint(index, edit.protein, true);
        if (edit.type == EditType::UNBIND_NS) footprint(index, edit.protein, false);
        if ((edit.type == EditType::UNBIND_NS || edit.type == EditType::BIND_S ||
             edit.type == EditType::SWITCH_SIDE) && !state.isBoundNs()) {
            throw std::invalid_argument("Edit requires nonspecific binding.");
        }
        if (edit.type == EditType::UNBIND_S && !state.isBoundS()) {
            throw std::invalid_argument("Edit requires specific binding.");
        }
        state.changeState(edit);
        write(index, state);
    }

    void apply(const PastEvent& event) { apply(event, [](int, int, int) {}); }

    int stateId(std::size_t site, bool expanded) const {
        if (!expanded) return ids[site];
        return owners[site] < 0 ? 0 : ids[owners[site]];
    }

    std::vector<int> ids;

private:
    void footprint(int head, int protein, bool place) {
        const int width = widths_.at(protein - 1);
        if (width <= 0 || head < 0 || head > static_cast<int>(owners.size()) - width) {
            throw std::invalid_argument("Protein footprint extends outside the chain.");
        }
        for (int site = head; site < head + width; ++site) {
            if (owners[site] != (place ? -1 : head)) {
                throw std::invalid_argument("Overlapping or invalid protein footprint.");
            }
            owners[site] = place ? head : -1;
        }
    }

    std::vector<State> heads;
    std::vector<int> owners;
    int sides_;
    const std::vector<int>& widths_;
};

template <typename Observe, typename Change>
void visitIntervals(const TrajectoryData& data, Replay& replay, double horizon,
                    Observe observe, Change change) {
    double previous = 0;
    for (std::size_t i = 0; i < data.events.size(); ++i) {
        observe(previous, data.times[i]);
        replay.apply(data.events[i], change);
        previous = data.times[i];
    }
    if (previous < horizon) observe(previous, horizon);
}
}

TrajectoryAnalysis::TrajectoryAnalysis(const MultiTFMarkovChain& chain)
    : data_(chain.getTrajectoryData()), washoutDurations_(chain.getWashoutDurations()),
      length_(chain.getLength()), sides_(chain.getNumSides()), widths_(chain.getProteinWidths()),
      runtime_(chain.getRuntime()), recordedRuntime_(chain.getRecordedRuntime()),
      offBinding_(chain.isOffBindingRun()) {}

std::vector<int> TrajectoryAnalysis::expandState(const std::vector<int>& heads, int sides,
                                                const std::vector<int>& widths) {
    Replay replay(heads, sides, widths);
    auto expanded = heads;
    for (std::size_t i = 0; i < expanded.size(); ++i) expanded[i] = replay.stateId(i, true);
    return expanded;
}

void TrajectoryAnalysis::validateTime(double time) const {
    if (!std::isfinite(time) || time < 0 || time > runtime_) {
        throw std::invalid_argument("Time must be within the observation horizon.");
    }
    if (time > recordedRuntime_) {
        throw std::invalid_argument("Time is outside the fully recorded trajectory.");
    }
}

void TrajectoryAnalysis::validateTarget(const std::vector<int>& target) const {
    if (target.size() != static_cast<std::size_t>(length_)) {
        throw std::invalid_argument("Target state must match chain length.");
    }
    for (int id : target) State::fromStateID(id, sides_, getNumProteins());
}

std::vector<int> TrajectoryAnalysis::getStateAt(double time, bool expandWidths) const {
    requireTrajectory();
    validateTime(time);
    Replay replay(data_->initialState, sides_, widths_);
    for (std::size_t i = 0; i < data_->events.size() && data_->times[i] <= time; ++i) {
        replay.apply(data_->events[i]);
    }
    if (!expandWidths) return std::move(replay.ids);
    auto result = replay.ids;
    for (std::size_t i = 0; i < result.size(); ++i) result[i] = replay.stateId(i, true);
    return result;
}

StateMatrix TrajectoryAnalysis::getStateMatrix(double start, std::optional<double> end,
                                              bool expandWidths,
                                              const std::vector<int>& displayWidths) const {
    requireTrajectory();
    const double stop = end.value_or(recordedRuntime_);
    validateTime(start);
    validateTime(stop);
    if (stop < start) throw std::invalid_argument("Window end must be at or after its start.");
    if (!displayWidths.empty() && (displayWidths.size() != widths_.size() ||
        std::any_of(displayWidths.begin(), displayWidths.end(), [](int width) { return width <= 0; }))) {
        throw std::invalid_argument("Supply one positive display width per protein.");
    }

    StateMatrix result;
    result.edges.push_back(start);
    const auto first = std::upper_bound(data_->times.begin(), data_->times.end(), start);
    const auto last = std::lower_bound(first, data_->times.end(), stop);
    for (auto it = first; it != last; ++it) {
        if (*it > result.edges.back()) result.edges.push_back(*it);
    }
    if (stop > start) result.edges.push_back(stop);
    const auto intervals = result.edges.size() - 1;
    const auto length = static_cast<std::size_t>(length_);
    if (length && intervals > std::numeric_limits<std::size_t>::max() / length) {
        throw std::length_error("State matrix is too large.");
    }
    const auto maxId = 2LL * sides_ * getNumProteins();
    if (maxId > std::numeric_limits<std::uint16_t>::max()) {
        result.values.emplace<std::vector<std::uint32_t>>(length * intervals);
    } else if (maxId > std::numeric_limits<std::uint8_t>::max()) {
        result.values.emplace<std::vector<std::uint16_t>>(length * intervals);
    } else {
        result.values.emplace<std::vector<std::uint8_t>>(length * intervals);
    }
    if (!intervals) return result;

    Replay replay(data_->initialState, sides_, widths_);
    std::size_t event = 0;
    std::visit([&](auto& values) {
        auto output = values.begin();
        for (std::size_t column = 0; column < intervals; ++column) {
            while (event < data_->events.size() && data_->times[event] <= result.edges[column]) {
                replay.apply(data_->events[event++]);
            }
            if (expandWidths && !displayWidths.empty() && displayWidths != widths_) {
                const auto expanded = expandState(replay.ids, sides_, displayWidths);
                output = std::copy(expanded.begin(), expanded.end(), output);
            } else {
                for (std::size_t site = 0; site < length; ++site) {
                    *output++ = replay.stateId(site, expandWidths);
                }
            }
        }
    }, result.values);
    return result;
}

std::vector<double> TrajectoryAnalysis::getHoldingTimes(int stateId, bool excludeBoundary) const {
    requireCompleteTrajectory();
    State::fromStateID(stateId, sides_, getNumProteins());
    Replay replay(data_->initialState, sides_, widths_);
    int bound = 0, matching = 0;
    const auto match = [&](int site, int id) {
        return id != 0 && id == stateId && (!excludeBoundary || (site != 0 && site != length_ - 1));
    };
    const auto update = [&](int site, int old, int next) {
        bound += (next != 0) - (old != 0);
        matching += match(site, next) - match(site, old);
    };
    for (int i = 0; i < length_; ++i) update(i, 0, replay.ids[i]);
    std::vector<double> result;
    visitIntervals(*data_, replay, runtime_, [&](double start, double end) {
        if ((stateId == 0 && bound == 0) || (bound == 1 && matching == 1)) {
            result.push_back(end - start);
        }
    }, update);
    return result;
}

std::vector<double> TrajectoryAnalysis::getHoldingTimesForExactState(const std::vector<int>& target) const {
    requireCompleteTrajectory();
    validateTarget(target);
    Replay replay(data_->initialState, sides_, widths_);
    int mismatches = 0;
    for (int i = 0; i < length_; ++i) mismatches += replay.ids[i] != target[i];
    std::vector<double> result;
    visitIntervals(*data_, replay, runtime_, [&](double start, double end) {
        if (!mismatches) result.push_back(end - start);
    }, [&](int site, int old, int next) {
        mismatches += (next != target[site]) - (old != target[site]);
    });
    return result;
}

std::pair<double, double> TrajectoryAnalysis::getStationaryProb(const std::vector<int>& target,
                                                              double burnIn) const {
    requireCompleteTrajectory();
    validateTarget(target);
    validateTime(burnIn);
    if (burnIn == runtime_) throw std::invalid_argument("Burn-in must precede the observation horizon.");
    Replay replay(data_->initialState, sides_, widths_);
    int mismatches = 0, bound = 0;
    for (int i = 0; i < length_; ++i) {
        mismatches += replay.ids[i] != target[i];
        bound += replay.ids[i] != 0;
    }
    double targetTime = 0, freeTime = 0;
    visitIntervals(*data_, replay, runtime_, [&](double start, double end) {
        const double duration = std::max(0.0, end - std::max(start, burnIn));
        if (!mismatches) targetTime += duration;
        if (!bound) freeTime += duration;
    }, [&](int site, int old, int next) {
        mismatches += (next != target[site]) - (old != target[site]);
        bound += (next != 0) - (old != 0);
    });
    return {targetTime / (runtime_ - burnIn), freeTime / (runtime_ - burnIn)};
}

void TrajectoryAnalysis::requireTrajectory() const {
    if (data_->occupancy.empty()) throw std::logic_error("No full trajectory was recorded for this run.");
}

void TrajectoryAnalysis::requireCompleteTrajectory() const {
    requireTrajectory();
    if (getNumFullTrajectories() < getNumSimulatedIterations()) {
        throw std::logic_error("This analysis requires all iterations to be fully recorded.");
    }
}

void TrajectoryAnalysis::requireRecordedIteration(int iteration) const {
    if (!offBinding_) throw std::invalid_argument("An off-binding run is required.");
    if (iteration < 0 || static_cast<std::size_t>(iteration) >= getNumSimulatedIterations()) {
        throw std::out_of_range("Off-binding iteration is out of range.");
    }
    if (static_cast<std::size_t>(iteration) >= getNumFullTrajectories()) {
        throw std::logic_error("The full trajectory for this iteration was not recorded.");
    }
}

std::pair<double, double> TrajectoryAnalysis::getIterationTimeRange(int iteration) const {
    requireRecordedIteration(iteration);
    const auto marker = 2 * static_cast<std::size_t>(iteration);
    return {marker ? data_->markers[marker - 1].time : 0.0, data_->markers[marker + 1].time};
}

template <typename Transform>
auto TrajectoryAnalysis::occupancySeries(std::optional<int> iteration, Transform transform) const {
    std::size_t firstEvent = 0, lastEvent = data_->times.size();
    std::size_t marker = 0, endMarker = data_->markers.size();
    double start = 0;
    if (iteration) {
        requireRecordedIteration(*iteration);
        marker = 2 * static_cast<std::size_t>(*iteration);
        endMarker = marker + 2;
        if (marker) {
            start = data_->markers[marker - 1].time;
            firstEvent = data_->markers[marker - 1].eventCount;
        }
        lastEvent = data_->markers[endMarker - 1].eventCount;
    } else {
        requireTrajectory();
    }

    std::vector<double> times;
    std::vector<decltype(transform(0))> values;
    times.reserve(lastEvent - firstEvent + endMarker - marker + 1);
    values.reserve(times.capacity());
    for (std::size_t i = firstEvent; i <= lastEvent; ++i) {
        const auto value = transform(data_->occupancy[i]);
        times.push_back(i == firstEvent ? start : data_->times[i - 1]);
        values.push_back(value);
        while (marker < endMarker && data_->markers[marker].eventCount == i) {
            times.push_back(data_->markers[marker++].time);
            values.push_back(value);
        }
    }
    return std::make_pair(std::move(times), std::move(values));
}

std::pair<std::vector<double>, std::vector<int>>
TrajectoryAnalysis::getOccupancy(std::optional<int> iteration) const {
    return occupancySeries(iteration, [](int count) { return count; });
}

std::pair<std::vector<double>, std::vector<double>>
TrajectoryAnalysis::getOccupancyFraction(std::optional<int> iteration) const {
    if (!length_) throw std::invalid_argument("A positive chain length is needed for bound fraction.");
    return occupancySeries(iteration, [&](int count) { return static_cast<double>(count) / length_; });
}

std::shared_ptr<const std::vector<double>> TrajectoryAnalysis::getWashoutDurations() const {
    if (!offBinding_) throw std::invalid_argument("An off-binding run is required.");
    if (!washoutDurations_) throw std::logic_error("The off-binding run did not complete.");
    return washoutDurations_;
}

std::vector<BindingSample> TrajectoryAnalysis::sampleBindingEpisodes(double spacing) const {
    requireCompleteTrajectory();
    if (!std::isfinite(spacing) || spacing <= 0) {
        throw std::invalid_argument("Sample length must be finite and positive.");
    }
    // A segment records a head position and the range of ticks observed there.
    // Expand the ranges only once the episode has a known unbinding time.
    using Tick = std::uint64_t;
    if (runtime_ / spacing >= 9007199254740991.0) {
        throw std::length_error("Sample spacing is too small for this observation horizon.");
    }
    const auto tickTime = [spacing](Tick tick) { return tick * spacing; };
    const auto firstTick = [&](double time) {
        auto tick = std::max<Tick>(1, static_cast<Tick>(time / spacing));
        while (tick > 1 && tickTime(tick - 1) >= time) --tick;
        while (tickTime(tick) < time) ++tick;
        return tick;
    };
    struct Segment { int index; Tick first, end; };
    struct Episode {
        int protein = 0; // Zero also covers left-censored episodes.
        double boundAt = 0;
        Tick first = 0;
        std::vector<Segment> segments;
    };
    std::vector<Episode> active(length_);
    std::vector<BindingSample> result;
    const auto horizonTick = firstTick(runtime_);
    for (std::size_t i = 0; i < data_->events.size(); ++i) {
        const auto& event = data_->events[i];
        const double time = data_->times[i];
        const int index = event.index;
        auto& episode = active[index];
        if (event.edit.type == EditType::BIND_NS) {
            episode.protein = event.edit.protein;
            episode.boundAt = time;
            episode.first = firstTick(time);
        } else if (event.edit.type == EditType::UNBIND_NS ||
                   event.edit.type == EditType::SLIDE_LEFT || event.edit.type == EditType::SLIDE_RIGHT) {
            if (!episode.protein) continue;
            const auto end = std::min(firstTick(time), horizonTick);
            if (event.edit.type == EditType::UNBIND_NS) {
                const auto emit = [&](const Segment& segment) {
                    for (auto tick = segment.first; tick < segment.end; ++tick) {
                        result.push_back({tickTime(tick), segment.index, episode.protein,
                                          episode.boundAt, time, time - episode.boundAt});
                    }
                };
                for (const auto& segment : episode.segments) emit(segment);
                emit({index, episode.first, end});
                episode.protein = 0;
                episode.segments.clear();
            } else {
                if (episode.first < end) episode.segments.push_back({index, episode.first, end});
                episode.first = end;
                const int destination = index + (event.edit.type == EditType::SLIDE_LEFT ? -1 : 1);
                std::swap(episode, active[destination]);
            }
        }
    }
    std::sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
        return std::tie(a.switchTime, a.index) < std::tie(b.switchTime, b.index);
    });
    return result;
}
