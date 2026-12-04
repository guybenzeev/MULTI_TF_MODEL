#include "ClusterWashoutDiagnostic.h"
#include "MultiTFMarkovChain.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <ostream>
#include <stdexcept>

namespace {
State headState(const State& site) {
    return site.isOccupied() ? State{} : site;
}

bool sameMolecule(const PhysicalMolecule& a, const PhysicalMolecule& b) {
    return a.head == b.head && a.width == b.width && a.protein == b.protein &&
           a.side == b.side && a.binding == b.binding;
}

template <typename T>
void printList(std::ostream& out, const std::vector<T>& items) {
    out << '[';
    for (std::size_t i = 0; i < items.size(); ++i) out << (i ? ", " : "") << items[i];
    out << ']';
}

template <typename T>
void printOptional(std::ostream& out, std::optional<T> value) {
    if (value) out << *value;
    else out << "not observed";
}

void printConfiguration(std::ostream& out, const std::vector<State>& sites,
                        const ClusterTracker* tracker = nullptr) {
    const auto columns = static_cast<int>(std::to_string(sites.size()).size()) + 1;
    const auto row = [&](const char* title, auto entry) {
        out << title << ":\n";
        for (std::size_t i = 0; i < sites.size(); ++i) out << std::setw(columns) << entry(i);
        out << '\n';
    };
    row("DNA positions", [](std::size_t i) { return i; });
    row("Binding states", [&](std::size_t i) {
        const auto& state = sites[i];
        return state.isOccupied() ? '+' : state.isBoundNs() ? 'N' : state.isBoundS() ? 'S' : '.';
    });
    row("Protein types", [&](std::size_t i) { return sites[i].protein; });
    row("Strand sides", [&](std::size_t i) { return sites[i].strandSide; });
    if (tracker) {
        const auto label = [&](std::size_t i, bool cluster) -> std::string {
            switch (tracker->siteKind(i, sites[i])) {
                case ClusterTracker::SiteKind::EMPTY: return ".";
                case ClusterTracker::SiteKind::CONTINUATION: return "+";
                case ClusterTracker::SiteKind::UNTRACKED_HEAD: return "?";
                case ClusterTracker::SiteKind::TRACKED_HEAD: {
                    const int id = *tracker->moleculeAt(i);
                    return std::to_string(cluster ? tracker->molecules().at(id).initialClusterId : id);
                }
            }
            return "?";
        };
        row("Molecule IDs", [&](std::size_t i) { return label(i, false); });
        row("Initial cluster IDs", [&](std::size_t i) { return label(i, true); });
    }
}

void printSnapshot(std::ostream& out, const std::vector<State>& sites,
                   const std::vector<PhysicalCluster>& physical, const ClusterTracker& tracker,
                   int bound) {
    out << "Bound proteins: " << bound << '\n';
    printConfiguration(out, sites, &tracker);
    out << "Physical clusters:\n";
    for (const auto& group : physical) {
        std::vector<int> heads;
        for (const auto& protein : group.molecules) heads.push_back(protein.head);
        out << "  Size " << group.size() << ": positions ";
        printList(out, heads);
        out << " (occupied " << group.left << '-' << group.right << ")\n";
    }
    out << "Initial clusters:\n";
    for (const auto& cluster : tracker.clusters()) {
        std::vector<int> active;
        for (int id : cluster.moleculeIds) {
            if (tracker.molecules().at(id).currentHead) active.push_back(id);
        }
        out << "  Cluster " << cluster.id << ": " << cluster.survivors << '/' << cluster.size()
            << " surviving, active IDs ";
        printList(out, active);
        out << '\n';
    }
    out << "Tracking invariants: PASS\n";
}

void printActualTracking(std::ostream& out, const ClusterTracker& tracker) {
    for (const auto& molecule : tracker.molecules()) {
        out << "  Molecule " << molecule.id << ", initial cluster " << molecule.initialClusterId << ", head ";
        printOptional(out, molecule.currentHead);
        out << ", dissociation ";
        printOptional(out, molecule.dissociationTime);
        out << '\n';
    }
    for (const auto& cluster : tracker.clusters()) {
        out << "  Cluster " << cluster.id << ": " << cluster.survivors << " surviving, members ";
        printList(out, cluster.moleculeIds);
        out << ", washout ";
        printOptional(out, cluster.washoutTime);
        out << '\n';
    }
}

void printSummary(std::ostream& out, const ClusterWashoutResult& result, const ClusterTracker& tracker) {
    std::map<int, int> sizes;
    for (const auto& group : result.initialPhysicalClusters) ++sizes[group.size()];
    out << "\n=== CLUSTER WASHOUT SUMMARY ===\n"
        << "Termination: " << result.terminationReason << '\n'
        << "Washout events: " << result.events << "\nObserved washout duration: " << result.duration
        << "\nInitial bound proteins: " << result.initialBoundProteins
        << "\nRemaining bound proteins: " << result.remainingBoundProteins
        << "\nInitial physical clusters: " << result.initialPhysicalClusters.size()
        << "\nSelected initial clusters: " << tracker.clusters().size()
        << "\nInitial cluster size distribution:\n";
    for (const auto& [size, count] : sizes) out << "  Size " << size << ": " << count << '\n';
    std::size_t completed = 0;
    for (const auto& cluster : tracker.clusters()) {
        completed += cluster.washoutTime.has_value();
        out << "Cluster " << cluster.id << " (initial size " << cluster.size() << "): IDs ";
        printList(out, cluster.moleculeIds);
        out << '\n';
        for (int id : cluster.moleculeIds) {
            out << "  Molecule " << id << " dissociation: ";
            printOptional(out, tracker.molecules()[id].dissociationTime);
            out << '\n';
        }
        out << "  Complete washout time: ";
        printOptional(out, cluster.washoutTime);
        if (tracker.isCensored(cluster)) out << " (censored, " << cluster.survivors << " remaining)";
        out << '\n';
    }
    out << "Completed clusters: " << completed
        << "\nIncomplete clusters: " << tracker.clusters().size() - completed
        << "\nInvariant checks: " << result.validationChecks
        << "\nFailed invariant checks: " << result.failedChecks << '\n' << std::flush;
}
}

ClusterDiagnosticValidator::ClusterDiagnosticValidator(int length, const std::vector<PhysicalCluster>& initial,
                                                       const ClusterSizeSelection& selection) {
    if (length < 0) throw std::invalid_argument("Invalid diagnostic DNA length.");
    labels_.resize(length);
    for (std::size_t i = 0; i < initial.size(); ++i) {
        const auto& group = initial[i];
        if (!selection.selects(group.size())) {
            tracksAll_ = false;
            continue;
        }
        clusters_.push_back({static_cast<int>(i), group.left, group.right,
                             group.specificCount, group.nonspecificCount, {}});
        for (const auto& head : group.molecules) {
            const auto id = static_cast<int>(molecules_.size());
            labels_.at(head.head) = id;
            molecules_.push_back({static_cast<int>(i), head, {}});
            clusters_.back().members.push_back(id);
        }
    }
}

void ClusterDiagnosticValidator::check(bool condition, const char* message) {
    ++checks_;
    if (!condition) {
        ++failedChecks_;
        throw std::logic_error(message);
    }
}

void ClusterDiagnosticValidator::validate(const std::vector<State>& sites,
                                           const std::vector<PhysicalCluster>& physical,
                                           const ClusterTracker& tracker, int boundProteins) {
    check(sites.size() == labels_.size(), "DNA length changed");
    check(tracker.molecules().size() == molecules_.size(), "Tracked molecule count changed");
    check(tracker.clusters().size() == clusters_.size(), "Initial cluster count changed");
    const auto physicalHeads = std::count_if(sites.begin(), sites.end(), [](const State& site) {
        return !site.isFree() && !site.isOccupied();
    });
    int detected = 0;
    std::vector<int> widths(sites.size());
    for (const auto& cluster : physical) {
        detected += cluster.size();
        for (const auto& head : cluster.molecules) widths[head.head] = head.width;
    }
    check(physicalHeads == detected && physicalHeads == boundProteins,
          "Physical cluster sizes disagree with the simulator's bound protein count");

    std::vector<std::optional<int>> positions(molecules_.size());
    for (std::size_t i = 0; i < sites.size(); ++i) {
        const auto label = labels_[i];
        check(tracker.moleculeAt(i) == label, "Head has wrong persistent identity or is unexpectedly tracked");
        const auto& site = sites[i];
        const auto kind = site.isOccupied() ? ClusterTracker::SiteKind::CONTINUATION
                       : site.isFree() ? ClusterTracker::SiteKind::EMPTY
                       : label ? ClusterTracker::SiteKind::TRACKED_HEAD : ClusterTracker::SiteKind::UNTRACKED_HEAD;
        check(tracker.siteKind(i, site) == kind, "Empty, continuation, or untracked head incorrectly indexed");
        if (label) {
            check(!site.isFree() && !site.isOccupied(), "Tracked molecule is not on a bound head");
            check(!positions[*label], "A persistent identity occupies multiple heads");
            positions[*label] = static_cast<int>(i);
        }
    }

    int activeCount = 0;
    for (std::size_t id = 0; id < molecules_.size(); ++id) {
        const auto& expected = molecules_[id];
        const auto& actual = tracker.molecules()[id];
        check(actual.id == static_cast<int>(id) && actual.initialClusterId == expected.clusterId &&
              sameMolecule(actual.initial, expected.initial), "Molecule identity or initial membership changed");
        check(actual.currentHead == positions[id] && actual.dissociationTime == expected.departed &&
              positions[id].has_value() != expected.departed.has_value(),
              "Active position or dissociation record disagrees with the reference");
        if (positions[id]) {
            ++activeCount;
            const int head = *positions[id];
            check(actual.initial.protein == sites[head].protein && actual.initial.width == widths[head] &&
                  actual.currentBinding == sites[head].state && actual.currentSide == sites[head].strandSide,
                  "Tracked protein type, width, binding state, or strand side disagrees with DNA");
        }
    }

    int clusterSurvivors = 0;
    for (std::size_t i = 0; i < clusters_.size(); ++i) {
        const auto& expected = clusters_[i];
        const auto& actual = tracker.clusters()[i];
        check(actual.id == expected.id && actual.moleculeIds == expected.members &&
              actual.left == expected.left && actual.right == expected.right &&
              actual.specificCount == expected.specific && actual.nonspecificCount == expected.nonspecific,
              "Initial cluster geometry, binding counts, or constituent IDs changed");
        int survivors = 0;
        std::optional<double> first, last;
        std::unordered_map<int, int> composition;
        for (int id : expected.members) {
            ++composition[molecules_[id].initial.protein];
            const auto departed = molecules_[id].departed;
            if (!departed) {
                ++survivors;
            } else {
                first = first ? std::min(*first, *departed) : *departed;
                last = last ? std::max(*last, *departed) : *departed;
            }
        }
        clusterSurvivors += survivors;
        check(actual.proteinComposition == composition, "Initial cluster protein composition changed");
        // Reference counts can only decrease: the sole mutation is recording a first departure.
        check(actual.survivors == survivors, "Cluster survivor count disagrees with constituent IDs");
        check(actual.firstDissociationTime == first &&
              actual.washoutTime == (survivors == 0 ? last : std::nullopt),
              "First dissociation or cluster washout time disagrees with constituent departures");
    }
    check(clusterSurvivors == activeCount && (!tracksAll_ || activeCount == boundProteins),
          "Initial cluster surviving counts do not sum to the expected occupancy");
}

void ClusterDiagnosticValidator::validateEvent(const PastEvent& event, double relativeTime,
                                                const std::vector<State>& before, const std::vector<State>& after,
                                                const std::vector<PhysicalCluster>& physical,
                                                const ClusterTracker& tracker, int boundProteins,
                                                const ClusterEditObservation& observation) {
    const int head = event.index;
    const auto& edit = event.edit;
    check(before.size() == labels_.size() && after.size() == labels_.size(), "DNA length changed during an edit");
    check(head >= 0 && static_cast<std::size_t>(head) < before.size(), "Event head is outside DNA");
    check(edit.type != EditType::BIND_NS, "New binding occurred during washout");
    const State old = headState(before[head]);
    check(!old.isFree() && old.protein == edit.protein, "Event did not originate at the expected physical head");
    const bool specific = edit.type == EditType::UNBIND_S;
    check(specific ? old.isBoundS() : old.isBoundNs(), "Pre-edit binding state does not support the edit");
    State expected = old;
    int newHead = head;
    switch (edit.type) {
        case EditType::UNBIND_NS: newHead = -1; break;
        case EditType::BIND_S: expected.state = StateType::BOUND_S; break;
        case EditType::UNBIND_S: expected.state = StateType::BOUND_NS; break;
        case EditType::SWITCH_SIDE: expected.strandSide = edit.strandSide; break;
        case EditType::SLIDE_LEFT:
        case EditType::SLIDE_RIGHT:
            newHead = head + (edit.type == EditType::SLIDE_LEFT ? -1 : 1);
            expected.strandSide = edit.strandSide;
            check(newHead >= 0 && static_cast<std::size_t>(newHead) < before.size(), "Slide crosses DNA boundary");
            check(headState(before[newHead]).isFree(), "Slide replaces another physical head");
            break;
        default: check(false, "Unsupported washout edit");
    }
    for (std::size_t i = 0; i < before.size(); ++i) {
        const auto position = static_cast<int>(i);
        const State projected = newHead == position ? expected
                              : position == head ? State{} : headState(before[i]);
        check(headState(after[i]) == projected, "Physical heads before and after the edit disagree with its effect");
    }

    const auto id = labels_[head];
    const auto clusterId = id ? std::optional<int>(molecules_[*id].clusterId) : std::nullopt;
    std::optional<double> departed, completed;
    if (newHead != head) {
        labels_[head].reset();
        if (newHead >= 0) {
            labels_[newHead] = id;
        } else if (id) {
            check(!molecules_[*id].departed, "Same molecule dissociated twice");
            molecules_[*id].departed = departed = relativeTime;
            const bool surviving = std::any_of(labels_.begin(), labels_.end(), [&](auto label) {
                return label && molecules_[*label].clusterId == *clusterId;
            });
            if (!surviving) completed = relativeTime;
        }
    }
    check(observation.moleculeId == id && observation.initialClusterId == clusterId &&
          observation.previousHead == head && observation.newHead.value_or(-1) == newHead &&
          observation.dissociationTime == departed && observation.clusterWashoutTime == completed,
          "Event observation disagrees with the independently projected identity or departure");
    validate(after, physical, tracker, boundProteins);
}

void ClusterDiagnosticValidator::describe(std::ostream& out) const {
    for (std::size_t head = 0; head < labels_.size(); ++head) {
        if (labels_[head]) {
            const int id = *labels_[head];
            out << "  Head " << head << ": molecule " << id
                << ", initial cluster " << molecules_[id].clusterId << '\n';
        }
    }
    for (std::size_t id = 0; id < molecules_.size(); ++id) {
        if (molecules_[id].departed) {
            out << "  Molecule " << id << " dissociated at " << *molecules_[id].departed << '\n';
        }
    }
}

ClusterWashoutResult MultiTFMarkovChain::clusterWashoutTest(float onBindingTime, std::ostream& out,
                                                           std::optional<int> maxEvents,
                                                           const ClusterSizeSelection& selection, bool verbose) {
    if (!std::isfinite(onBindingTime) || onBindingTime < 0) {
        throw std::invalid_argument("On-binding time must be finite and nonnegative.");
    }
    if (maxEvents && *maxEvents < 0) throw std::invalid_argument("max_events must be nonnegative.");
    selection.validate();
    clearTrajectory();
    offBindingRun_ = true;
    onBindingTime_ = onBindingTime;
    const auto flags = bindingFlags();
    ClusterWashoutResult result;
    try {
        result.washoutStart = beginWashout(onBindingTime, false);
        result.initialBoundProteins = currentOccupancy_;
        const auto widths = getProteinWidths();
        const auto readSites = [&] {
            std::vector<State> sites;
            sites.reserve(currentChain_.size());
            for (const auto& site : currentChain_) sites.push_back(site->getCurrentState());
            return sites;
        };
        auto sites = readSites();
        result.initialPhysicalClusters = ClusterDetector::detect(sites, widths, getNumSides());
        ClusterTracker tracker;
        tracker.initialize(length_, result.initialPhysicalClusters, result.washoutStart, selection, getNumSides());
        ClusterDiagnosticValidator validator(length_, result.initialPhysicalClusters, selection);
        validator.validate(sites, result.initialPhysicalClusters, tracker, currentOccupancy_);
        if (verbose) {
            out << "=== WASHOUT START ===\nAbsolute time: " << currentTime_ << "\nWashout time: 0\n"
                << "Legend: . free, N nonspecific, S specific, + continuation, ? untracked head\n";
            printSnapshot(out, sites, result.initialPhysicalClusters, tracker, currentOccupancy_);
            out << std::flush;
        }
        while (currentOccupancy_ > 0) {
            if (maxEvents && result.events >= static_cast<std::size_t>(*maxEvents)) {
                result.terminationReason = "max_events";
                break;
            }
            if (totalExitRate_ <= 0) {
                result.terminationReason = "no_enabled_events";
                break;
            }
            const double holdingTime = advanceWashoutClock();
            const PastEvent event = applyNextEvent(false);
            ++result.events;
            const double elapsed = currentTime_ - result.washoutStart;
            auto after = readSites();
            ClusterEditObservation observation;
            std::vector<PhysicalCluster> physical;
            try {
                observation = tracker.observe(event, currentTime_);
                physical = ClusterDetector::detect(after, widths, getNumSides());
                validator.validateEvent(event, elapsed, sites, after, physical, tracker, currentOccupancy_, observation);
            } catch (const std::exception& error) {
                const auto message = "Event " + std::to_string(result.events) + " (" + event.edit.toString() +
                                     ", head " + std::to_string(event.index) + "): " + error.what();
                out << "Tracking invariants: FAIL\n" << message << "\nBefore event:\n";
                printConfiguration(out, sites);
                out << "After event:\n";
                printConfiguration(out, after);
                out << "Expected tracking state from independent reference:\n";
                validator.describe(out);
                out << "Actual tracking state:\n";
                printActualTracking(out, tracker);
                out << std::flush;
                throw std::runtime_error(message);
            }
            if (verbose) {
                out << "\n=== EVENT " << result.events << " ===\nAbsolute time: " << currentTime_
                    << "\nWashout time: " << elapsed << "\nHolding time: " << holdingTime
                    << "\nEdit: " << event.edit.toString() << "\nPosition: " << event.index << '\n';
                if (observation.newHead && observation.newHead != observation.previousHead) {
                    out << "Old position: " << *observation.previousHead
                        << "\nNew position: " << *observation.newHead << '\n';
                }
                out << "Molecule ID: ";
                if (observation.moleculeId) out << *observation.moleculeId;
                else out << "untracked";
                out << "\nInitial cluster ID: ";
                if (observation.initialClusterId) out << *observation.initialClusterId;
                else out << "untracked";
                out << '\n';
                if (observation.dissociationTime) {
                    out << "Molecule " << *observation.moleculeId << " dissociation time: "
                        << *observation.dissociationTime << '\n';
                }
                if (observation.clusterWashoutTime) {
                    out << "Cluster " << *observation.initialClusterId << " washout time: "
                        << *observation.clusterWashoutTime << '\n';
                }
                printSnapshot(out, after, physical, tracker, currentOccupancy_);
                out << std::flush;
            }
            sites = std::move(after);
        }
        if (currentOccupancy_ == 0) result.terminationReason = "complete";
        result.duration = currentTime_ - result.washoutStart;
        result.remainingBoundProteins = currentOccupancy_;
        result.validationChecks = validator.checks();
        result.failedChecks = validator.failedChecks();
        tracker.finish();
        if (verbose) printSummary(out, result, tracker);
        result.clusters = tracker.clusters();
        result.molecules = tracker.molecules();
        if (result.terminationReason == "complete") {
            washoutDurations_ = std::make_shared<const std::vector<double>>(1, result.duration);
        }
    } catch (...) {
        restoreBindingFlags(flags);
        throw;
    }
    restoreBindingFlags(flags);
    return result;
}
