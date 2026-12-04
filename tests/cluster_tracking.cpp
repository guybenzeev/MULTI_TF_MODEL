#include "ClusterWashoutDiagnostic.h"
#include "CoopTF.h"
#include "MultiTFMarkovChain.h"
#include "SingleStrandTopo.h"

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <sstream>
#include <stdexcept>

namespace {
constexpr auto ns = StateType::BOUND_NS;
constexpr auto specific = StateType::BOUND_S;

void place(std::vector<State>& sites, int head, int width = 1, int protein = 1,
           StateType binding = ns, int side = 1) {
    for (int i = 0; i < width; ++i) {
        sites.at(head + i) = {binding, side, protein};
        if (i) sites.at(head + i).occupy();
    }
}

void erase(std::vector<State>& sites, int head, int width = 1) {
    for (int i = 0; i < width; ++i) sites.at(head + i) = {};
}

std::vector<int> sizes(const std::vector<PhysicalCluster>& clusters) {
    std::vector<int> result;
    for (const auto& cluster : clusters) result.push_back(cluster.size());
    return result;
}

template <class Error, class Work>
void throws(Work work) {
    bool caught = false;
    try {
        work();
    } catch (const Error&) {
        caught = true;
    }
    assert(caught);
}

void detectorTest() {
    std::vector<State> dna(10);
    assert(ClusterDetector::detect({}, {}).empty());
    assert(ClusterDetector::detect(dna, {1}).empty());
    place(dna, 0);
    assert(sizes(ClusterDetector::detect(dna, {1})) == std::vector<int>({1}));
    place(dna, 9);
    place(dna, 7);
    assert(sizes(ClusterDetector::detect(dna, {1})) == std::vector<int>({1, 1, 1}));
    for (int i = 0; i < 10; ++i) place(dna, i);
    const auto full = ClusterDetector::detect(dna, {1});
    assert(full.size() == 1 && full[0].left == 0 && full[0].right == 9 && full[0].size() == 10);
    dna.assign(10, {});
    for (int i : {1, 2, 3, 5, 6, 8}) place(dna, i);
    assert(sizes(ClusterDetector::detect(dna, {1})) == std::vector<int>({3, 2, 1}));

    dna.assign(10, {});
    place(dna, 0, 2, 1);
    place(dna, 2, 3, 2, specific, 2);
    place(dna, 5, 1, 3);
    place(dna, 8, 2, 1, specific);
    const auto mixed = ClusterDetector::detect(dna, {2, 3, 1}, 2);
    assert(sizes(mixed) == std::vector<int>({3, 1}));
    assert(mixed[0].right - mixed[0].left + 1 == 6);
    assert(mixed[1].right - mixed[1].left + 1 == 2);
    assert(mixed[0].specificCount == 1 && mixed[0].nonspecificCount == 2);
    assert(mixed[0].molecules[1].side == 2 && mixed[0].molecules[1].protein == 2 &&
           mixed[0].molecules[1].width == 3 && mixed[0].molecules[1].binding == specific);
    assert(mixed[0].size() + mixed[1].size() == std::count_if(dna.begin(), dna.end(), [](const State& s) {
        return !s.isFree() && !s.isOccupied();
    }));
    place(dna, 3); // Overlap where a continuation is required.
    throws<std::invalid_argument>([&] { ClusterDetector::detect(dna, {2, 3, 1}, 2); });
    std::vector<State> bad(1);
    place(bad, 0);
    throws<std::invalid_argument>([&] { ClusterDetector::detect(bad, {2}); });
    bad[0].occupy();
    throws<std::invalid_argument>([&] { ClusterDetector::detect(bad, {1}); });
}

// Use explicitly built post-edit states rather than either the tracker's
// implementation or State::changeState to produce the reference inputs.
struct Fixture {
    Fixture(std::vector<State> initial, std::vector<int> width, ClusterSizeSelection selection = {},
            int sides = 1)
        : dna(std::move(initial)), widths(std::move(width)), numSides(sides),
          physical(ClusterDetector::detect(dna, widths, numSides)),
          reference(dna.size(), physical, selection) {
        tracker.initialize(dna.size(), physical, 5, selection, numSides);
        reference.validate(dna, physical, tracker, boundCount(dna));
    }

    ClusterEditObservation step(PastEvent edit, double second, std::vector<State> after) {
        auto update = tracker.observe(edit, 5 + second);
        physical = ClusterDetector::detect(after, widths, numSides);
        reference.validateEvent(edit, second, dna, after, physical, tracker, boundCount(after), update);
        dna = std::move(after);
        return update;
    }

    static int boundCount(const std::vector<State>& dna) {
        return std::count_if(dna.begin(), dna.end(), [](const auto& site) {
            return !site.isFree() && !site.isOccupied();
        });
    }

    std::vector<State> dna;
    std::vector<int> widths;
    int numSides;
    std::vector<PhysicalCluster> physical;
    ClusterTracker tracker;
    ClusterDiagnosticValidator reference;
};

void trackingTest() {
    std::vector<State> initial(10);
    for (int head : {1, 2, 3, 4, 5, 8}) place(initial, head);
    Fixture f(initial, {1}, {}, 2);
    auto after = f.dna;
    erase(after, 3);
    const auto interior = f.step({3, {EditType::UNBIND_NS, 1, 1}}, 1, after);
    assert(interior.moleculeId == 2 && interior.dissociationTime == 1 && !interior.clusterWashoutTime);
    assert(sizes(f.physical) == std::vector<int>({2, 2, 1}));
    assert(f.tracker.clusters()[0].survivors == 4 && f.tracker.clusters()[0].firstDissociationTime == 1);
    assert(f.tracker.moleculeAt(1) == 0 && f.tracker.moleculeAt(2) == 1 &&
           f.tracker.moleculeAt(4) == 3 && f.tracker.moleculeAt(5) == 4 && !f.tracker.moleculeAt(3));
    throws<std::logic_error>([&] { f.tracker.observe({3, {EditType::UNBIND_NS, 1, 1}}, 6); });

    place(after, 2, 1, 1, specific);
    assert(f.step({2, {EditType::BIND_S, 1, 1}}, 2, after).moleculeId == 1);
    place(after, 2);
    const auto internal = f.step({2, {EditType::UNBIND_S, 1, 1}}, 3, after);
    assert(internal.moleculeId == 1 && !internal.dissociationTime);
    place(after, 2, 1, 1, ns, 2);
    assert(f.step({2, {EditType::SWITCH_SIDE, 2, 1}}, 4, after).moleculeId == 1);
    assert(f.tracker.molecules()[1].currentSide == 2);
    erase(after, 2);
    place(after, 3, 1, 1, ns, 2);
    assert(f.step({2, {EditType::SLIDE_RIGHT, 2, 1}}, 5, after).moleculeId == 1);

    erase(after, 8);
    place(after, 7);
    assert(f.step({8, {EditType::SLIDE_LEFT, 1, 1}}, 6, after).moleculeId == 5);
    erase(after, 7);
    place(after, 6);
    assert(f.step({7, {EditType::SLIDE_LEFT, 1, 1}}, 7, after).moleculeId == 5);
    assert(sizes(f.physical) == std::vector<int>({1, 4}));
    assert(f.tracker.molecules()[5].initialClusterId == 1 && f.tracker.molecules()[4].initialClusterId == 0);

    double time = 8;
    for (int head : {1, 3, 4, 5}) {
        erase(after, head);
        f.step({head, {EditType::UNBIND_NS, head == 3 ? 2 : 1, 1}}, time++, after);
    }
    assert(f.tracker.clusters()[0].washoutTime == 11 && f.tracker.clusters()[0].survivors == 0);
    f.tracker.finish();
    assert(!f.tracker.isCensored(f.tracker.clusters()[0]) && f.tracker.isCensored(f.tracker.clusters()[1]));
    assert(!f.tracker.clusters()[1].washoutTime && !f.tracker.molecules()[5].dissociationTime);
    throws<std::logic_error>([&] { f.tracker.observe({6, {EditType::UNBIND_NS, 1, 1}}, 17); });
    f.tracker.initialize(initial, {1});
    assert(f.tracker.molecules().size() == 6 && f.tracker.moleculeAt(3) == 2);
    assert(!f.tracker.molecules()[2].dissociationTime && !f.tracker.clusters()[0].washoutTime);
    assert(f.reference.checks() > 0 && f.reference.failedChecks() == 0);
}

void selectionAndWidthTest() {
    std::vector<State> initial(12);
    place(initial, 0, 2);
    place(initial, 4, 3, 2);
    place(initial, 7, 2);
    ClusterSizeSelection single;
    single.sizes = std::vector<int>{2};
    Fixture f(initial, {2, 3}, single);
    assert(f.tracker.clusters().size() == 1 && f.tracker.clusters()[0].id == 1);
    assert(f.tracker.siteKind(0, initial[0]) == ClusterTracker::SiteKind::UNTRACKED_HEAD);
    assert(f.tracker.siteKind(1, initial[1]) == ClusterTracker::SiteKind::CONTINUATION);
    assert(f.tracker.siteKind(2, initial[2]) == ClusterTracker::SiteKind::EMPTY);
    assert(f.tracker.siteKind(4, initial[4]) == ClusterTracker::SiteKind::TRACKED_HEAD);
    auto after = initial;
    erase(after, 0, 2);
    place(after, 1, 2);
    assert(!f.step({0, {EditType::SLIDE_RIGHT, 1, 1}}, 1, after).moleculeId);
    erase(after, 4, 3);
    place(after, 3, 3, 2);
    assert(f.step({4, {EditType::SLIDE_LEFT, 1, 2}}, 2, after).moleculeId == 0);
    assert(sizes(f.physical) == std::vector<int>({2, 1}));
    erase(after, 3, 3);
    assert(f.step({3, {EditType::UNBIND_NS, 1, 2}}, 3, after).dissociationTime == 3);
    const auto rebound = f.tracker.observe({3, {EditType::BIND_NS, 1, 2}}, 9);
    assert(!rebound.moleculeId && !f.tracker.moleculeAt(3));

    ClusterTracker tracker;
    ClusterSizeSelection range{{}, 1, 2};
    tracker.initialize(initial, {2, 3}, 0, range);
    assert(tracker.clusters().size() == 2);
    tracker.initialize(initial, {2, 3}, 0, {{}, 2, {}});
    assert(tracker.clusters().size() == 1 && tracker.clusters()[0].id == 1);
    tracker.initialize(initial, {2, 3}, 0, {{}, {}, 1});
    assert(tracker.clusters().size() == 1 && tracker.clusters()[0].id == 0);
    tracker.initialize(initial, {2, 3}, 0, {std::vector<int>{1, 2}, {}, {}});
    assert(tracker.clusters().size() == 2);
    tracker.initialize(initial, {2, 3}, 0, {std::vector<int>{9}, {}, {}});
    assert(tracker.clusters().empty());
    for (const auto& bad : {ClusterSizeSelection{std::vector<int>{0}, {}, {}},
                            ClusterSizeSelection{std::vector<int>{1, 1}, {}, {}},
                            ClusterSizeSelection{std::vector<int>{}, {}, {}},
                            ClusterSizeSelection{std::vector<int>{1}, 1, {}},
                            ClusterSizeSelection{{}, 3, 2}}) {
        throws<std::invalid_argument>([&] { bad.validate(); });
    }
}

void negativeTest() {
    std::vector<State> dna(4);
    place(dna, 1);
    Fixture f(dna, {1});
    auto after = dna;
    erase(after, 1);
    place(after, 2);
    auto physical = ClusterDetector::detect(after, {1});
    // A corrupted observation claims the right molecule moved, but the tracker was not updated.
    ClusterEditObservation wrong{0, 0, 1, 2, {}, {}};
    throws<std::logic_error>([&] {
        f.reference.validateEvent({1, {EditType::SLIDE_RIGHT, 1, 1}}, 1, dna, after, physical, f.tracker, 1, wrong);
    });
    assert(f.reference.failedChecks() == 1);
}

void diagnosticIntegrationTest() {
    CoopTFParameters settings;
    settings.width = 2;
    settings.slideRate = 0;
    settings.bindSRate = 0;
    settings.w = 1; // Spatial neighbors still cluster with cooperation disabled.
    std::vector<std::unique_ptr<Protein>> proteins;
    proteins.push_back(std::make_unique<CoopTF>(settings));
    SingleStrandTopo topology(std::move(proteins));
    topology.setNoOnBinding(true);
    std::vector<State> initial(4);
    initial[0] = {specific, 1, 1};
    initial[2] = {ns, 1, 1};
    MultiTFMarkovChain chain(4, topology, initial);
    std::ostringstream trace;
    chain.setSeed(42);
    const auto result = chain.clusterWashoutTest(0, trace);
    assert(result.events == 3 && result.terminationReason == "complete");
    assert(result.initialPhysicalClusters.size() == 1 && result.initialPhysicalClusters[0].size() == 2);
    assert(result.clusters[0].washoutTime == std::max(*result.molecules[0].dissociationTime,
                                                     *result.molecules[1].dissociationTime));
    assert(result.failedChecks == 0 && topology.getProteinForSubChain(0)->getNoOnBinding());
    assert(trace.str().find("WASHOUT START") != std::string::npos);
    assert(trace.str().find("Edit: UNBIND_S") != std::string::npos);
    assert(trace.str().find("Tracking invariants: PASS") != std::string::npos);
}

class ScriptedTopology : public SingleStrandTopo {
    struct Stage {
        std::vector<int> heads;
        PastEvent event;
    };
public:
    ScriptedTopology() : SingleStrandTopo(makeProteins()) {}

    void allow(const std::vector<State>& configuration, PastEvent event) {
        Stage stage{{}, event};
        for (const auto& state : configuration) stage.heads.push_back(state.getStateID(1, 2));
        stages_.push_back(std::move(stage));
    }

protected:
    double computeRate(const State&, const Edit& candidate,
                       const std::vector<std::unique_ptr<SubChain>>& chain, int head,
                       const std::vector<float>&) const override {
        for (const auto& stage : stages_) {
            if (head != stage.event.index || candidate.type != stage.event.edit.type ||
                candidate.protein != stage.event.edit.protein) continue;
            bool match = true;
            for (std::size_t i = 0; i < chain.size(); ++i) {
                const auto& site = chain[i]->getCurrentState();
                if ((site.isOccupied() ? 0 : site.getStateID(1, 2)) != stage.heads[i]) {
                    match = false;
                    break;
                }
            }
            if (match) return 1.0;
        }
        return 0;
    }

private:
    static std::vector<std::unique_ptr<Protein>> makeProteins() {
        CoopTFParameters params;
        params.interactionRadius = 12; // Every scripted transition depends on the full fixture.
        params.bindSRate = 0;
        params.width = 2;
        std::vector<std::unique_ptr<Protein>> proteins;
        proteins.push_back(std::make_unique<CoopTF>(params));
        params.width = 1;
        proteins.push_back(std::make_unique<CoopTF>(params));
        return proteins;
    }

    std::vector<Stage> stages_;
};

void scriptedDiagnosticTest() {
    ScriptedTopology topo;
    std::vector<State> initial(12);
    initial[0] = {ns, 1, 1};
    initial[2] = {ns, 1, 2};
    initial[3] = {ns, 1, 1};
    initial[7] = {ns, 1, 1};
    auto current = initial;
    topo.allow(current, {2, {EditType::BIND_S, 1, 2}});
    current[2] = {specific, 1, 2};
    topo.allow(current, {2, {EditType::UNBIND_S, 1, 2}});
    current[2] = {ns, 1, 2};
    topo.allow(current, {2, {EditType::UNBIND_NS, 1, 2}});
    current[2] = {};
    for (int head : {7, 6}) {
        topo.allow(current, {head, {EditType::SLIDE_LEFT, 1, 1}});
        current[head - 1] = current[head];
        current[head] = {};
    }
    for (int head : {0, 3, 5}) {
        topo.allow(current, {head, {EditType::UNBIND_NS, 1, 1}});
        current[head] = {};
    }
    MultiTFMarkovChain chain(12, topo, initial);
    chain.setSeed(9);
    std::ostringstream trace;
    const auto result = chain.clusterWashoutTest(0, trace);
    assert(result.events == 8 && result.terminationReason == "complete" && result.failedChecks == 0);
    assert(result.clusters[0].size() == 3 && result.clusters[1].size() == 1);
    assert(result.clusters[0].washoutTime == result.molecules[2].dissociationTime);
    assert(result.clusters[1].washoutTime == result.molecules[3].dissociationTime);
    assert(trace.str().find("Size 1: positions [3]") != std::string::npos);
    assert(trace.str().find("Size 2: positions [3, 5]") != std::string::npos);
    assert(trace.str().find("Old position: 6\nNew position: 5") != std::string::npos);
    assert(trace.str().find("Cluster 1: 1/1 surviving, active IDs [3]") != std::string::npos);

    MultiTFMarkovChain production(12, topo, initial);
    production.setSeed(9);
    ClusterTrackingConfig tracking;
    tracking.enabled = true;
    production.runOffBindingTest(0, 1, RecordingMode::FULL_TRAJECTORY, {}, tracking);
    const auto recorded = production.getClusterTrackingResults();
    const auto& iteration = recorded->iterations.at(0);
    assert(recorded->physicalDetections == 1 && recorded->localEdits == 8);
    assert(iteration.observationDuration == result.duration);
    for (std::size_t i = 0; i < result.molecules.size(); ++i) {
        assert(iteration.molecules[i].dissociationTime == result.molecules[i].dissociationTime);
        assert(iteration.molecules[i].initialClusterId == result.molecules[i].initialClusterId);
    }
    for (std::size_t i = 0; i < result.clusters.size(); ++i) {
        assert(iteration.clusters[i].washoutTime == result.clusters[i].washoutTime);
    }
    const auto& events = production.getEvents();
    assert(events[0].edit.type == EditType::BIND_S && events[1].edit.type == EditType::UNBIND_S);
    assert(events[3].edit.type == EditType::SLIDE_LEFT && events[4].edit.type == EditType::SLIDE_LEFT);

    tracking.selection.sizes = std::vector<int>{3};
    tracking.recordInitialSizeDistribution = true;
    MultiTFMarkovChain filtered(12, topo, initial);
    filtered.setSeed(9);
    filtered.runOffBindingTest(0, 1, RecordingMode::WASHOUT_ONLY, {}, tracking);
    const auto filteredResult = filtered.getClusterTrackingResults();
    const auto& selected = filteredResult->iterations.at(0);
    assert(selected.initialSizeDistribution.at(1) == 1 && selected.initialSizeDistribution.at(3) == 1);
    assert(selected.clusters.size() == 1 && selected.clusters[0].size() == 3);
    assert(selected.clusters[0].washoutTime == result.clusters[0].washoutTime);
    assert(selected.observationDuration == result.duration &&
           *selected.clusters[0].washoutTime < selected.observationDuration);
    assert(filteredResult->localEdits == result.events);

    // A test-only topology violates shutdown so the diagnostic must report the full failure.
    ScriptedTopology invalidTopo;
    invalidTopo.allow(initial, {10, {EditType::BIND_NS, 1, 2}});
    MultiTFMarkovChain invalidChain(12, invalidTopo, initial);
    std::ostringstream failure;
    throws<std::runtime_error>([&] { invalidChain.clusterWashoutTest(0, failure, {}, {}, false); });
    for (const char* expected : {"FAIL", "Event 1", "BIND_NS", "Before event:", "After event:",
                                 "Expected tracking state", "Actual tracking state", "New binding occurred"}) {
        assert(failure.str().find(expected) != std::string::npos);
    }
    assert(!invalidTopo.getProteinForSubChain(0)->getNoOnBinding());
}
}

int main() {
    detectorTest();
    trackingTest();
    selectionAndWidthTest();
    negativeTest();
    diagnosticIntegrationTest();
    scriptedDiagnosticTest();
}
