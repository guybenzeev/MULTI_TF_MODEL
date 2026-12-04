#include "ClusterTracker.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

void ClusterSizeSelection::validate() const {
    if (sizes && (minimum || maximum)) {
        throw std::invalid_argument("cluster_sizes cannot be combined with min_cluster_size or max_cluster_size.");
    }
    if ((minimum && *minimum <= 0) || (maximum && *maximum <= 0) ||
        (minimum && maximum && *minimum > *maximum)) {
        throw std::invalid_argument("Cluster size bounds must be positive and ordered.");
    }
    if (sizes) {
        if (sizes->empty()) throw std::invalid_argument("cluster_sizes must not be empty.");
        std::unordered_set<int> seen;
        for (int size : *sizes) {
            if (size <= 0 || !seen.insert(size).second) {
                throw std::invalid_argument("cluster_sizes must contain distinct positive sizes.");
            }
        }
    }
}

bool ClusterSizeSelection::selects(int size) const {
    if (sizes) return std::find(sizes->begin(), sizes->end(), size) != sizes->end();
    return (!minimum || size >= *minimum) && (!maximum || size <= *maximum);
}

void ClusterTracker::initialize(const std::vector<State>& sites, const std::vector<int>& widths,
                               double startTime, const ClusterSizeSelection& selection, int numSides) {
    const auto physical = ClusterDetector::detect(sites, widths, numSides);
    initialize(static_cast<int>(sites.size()), physical, startTime, selection, numSides);
}

void ClusterTracker::initialize(int length, const std::vector<PhysicalCluster>& physical,
                               double startTime, const ClusterSizeSelection& selection, int numSides) {
    selection.validate();
    if (length < 0 || numSides <= 0 || !std::isfinite(startTime) || startTime < 0) {
        throw std::invalid_argument("Invalid tracker length, strand side count, or start time.");
    }
    initialized_ = false;
    headIds_.assign(length, empty);
    clusterIndex_.clear();
    molecules_.clear();
    clusters_.clear();
    startTime_ = lastTime_ = startTime;
    numSides_ = numSides;
    finished_ = false;
    std::unordered_set<int> selectedSizes;
    if (selection.sizes) selectedSizes.insert(selection.sizes->begin(), selection.sizes->end());
    for (std::size_t i = 0; i < physical.size(); ++i) {
        const auto& group = physical[i];
        const bool selected = selection.sizes ? selectedSizes.count(group.size()) != 0
                                              : selection.selects(group.size());
        if (selected) {
            clusters_.push_back({static_cast<int>(i), group.left, group.right,
                                 group.specificCount, group.nonspecificCount, group.size(), {}, {}, {}, {}});
            clusters_.back().moleculeIds.reserve(group.molecules.size());
        }
        for (const auto& molecule : group.molecules) {
            auto& head = headIds_.at(molecule.head);
            if (head != empty) throw std::invalid_argument("Repeated initial head position.");
            if (selected) {
                auto& cluster = clusters_.back();
                head = static_cast<int>(molecules_.size());
                molecules_.push_back({head, cluster.id, molecule, molecule.head,
                                      molecule.side, molecule.binding, {}});
                clusterIndex_.push_back(clusters_.size() - 1);
                cluster.moleculeIds.push_back(head);
                ++cluster.proteinComposition[molecule.protein];
            } else {
                head = untracked;
            }
        }
    }
    // IDs in records are physical cluster ordinals. Each molecule also has a dense record index.
    initialized_ = true;
}

std::optional<int> ClusterTracker::moleculeAt(int head) const {
    const int id = headIds_.at(head);
    return id >= 0 ? std::optional<int>(id) : std::nullopt;
}

void ClusterTracker::finish() {
    finished_ = true;
    for (auto& cluster : clusters_) cluster.censored = !cluster.washoutTime;
}

std::pair<std::vector<InitialCluster>, std::vector<TrackedMolecule>> ClusterTracker::takeRecords() {
    if (!finished_) throw std::logic_error("Finish cluster observation before taking its records.");
    return {std::move(clusters_), std::move(molecules_)};
}

ClusterTracker::SiteKind ClusterTracker::siteKind(int position, const State& state) const {
    if (headIds_.at(position) >= 0) return SiteKind::TRACKED_HEAD;
    if (headIds_[position] == untracked) return SiteKind::UNTRACKED_HEAD;
    if (state.isOccupied()) return SiteKind::CONTINUATION;
    return SiteKind::EMPTY;
}

ClusterEditObservation ClusterTracker::observe(const PastEvent& event, double absoluteTime) {
    if (!initialized_ || finished_) throw std::logic_error("Cluster tracker is not active.");
    if (!std::isfinite(absoluteTime) || absoluteTime < lastTime_) {
        throw std::invalid_argument("Cluster tracker event times must be finite and nondecreasing.");
    }
    const auto& edit = event.edit;
    if (edit.strandSide <= 0 || edit.strandSide > numSides_ || edit.protein <= 0) {
        throw std::invalid_argument("Invalid protein or side in cluster tracker event.");
    }
    const int head = event.index;
    auto& source = headIds_.at(head);
    ClusterEditObservation update;
    if (edit.type == EditType::BIND_NS) {
        if (source != empty) throw std::logic_error("New binding would replace an existing tracked head.");
        source = untracked;
        update.newHead = head;
        lastTime_ = absoluteTime;
        return update;
    }
    if (source == empty) throw std::logic_error("Edit has no active protein head.");
    TrackedMolecule* molecule = nullptr;
    if (source >= 0) {
        molecule = &molecules_[source];
        if (molecule->dissociationTime || molecule->currentHead != head ||
            molecule->initial.protein != edit.protein) {
            throw std::logic_error("Edit does not identify the active tracked molecule.");
        }
        update.moleculeId = molecule->id;
        update.initialClusterId = molecule->initialClusterId;
        const auto required = edit.type == EditType::UNBIND_S ? StateType::BOUND_S : StateType::BOUND_NS;
        if (molecule->currentBinding != required) {
            throw std::logic_error("Edit does not match the tracked molecule's binding state.");
        }
    }
    update.previousHead = update.newHead = head;
    switch (edit.type) {
        case EditType::SLIDE_LEFT:
        case EditType::SLIDE_RIGHT: {
            const int destination = head + (edit.type == EditType::SLIDE_LEFT ? -1 : 1);
            auto& target = headIds_.at(destination);
            if (target != empty) throw std::logic_error("Slide would replace an existing head.");
            target = source;
            source = empty;
            update.newHead = destination;
            if (molecule) {
                molecule->currentHead = destination;
                molecule->currentSide = edit.strandSide;
            }
            break;
        }
        case EditType::BIND_S:
            if (molecule) molecule->currentBinding = StateType::BOUND_S;
            break;
        case EditType::UNBIND_S:
            if (molecule) molecule->currentBinding = StateType::BOUND_NS;
            break;
        case EditType::SWITCH_SIDE:
            if (molecule) molecule->currentSide = edit.strandSide;
            break;
        case EditType::UNBIND_NS: {
            update.newHead.reset();
            source = empty;
            if (molecule) {
                auto& cluster = clusters_[clusterIndex_[molecule->id]];
                const double time = absoluteTime - startTime_;
                molecule->currentHead.reset();
                molecule->dissociationTime = update.dissociationTime = time;
                if (!cluster.firstDissociationTime) cluster.firstDissociationTime = time;
                if (--cluster.survivors == 0) cluster.washoutTime = update.clusterWashoutTime = time;
            }
            break;
        }
        default:
            throw std::invalid_argument("Unsupported tracker edit.");
    }
    lastTime_ = absoluteTime;
    return update;
}
