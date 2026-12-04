#pragma once

#include "ClusterTracker.h"
#include <iosfwd>
#include <string>

struct ClusterWashoutResult {
    std::size_t events = 0;
    double washoutStart = 0;
    double duration = 0;
    std::string terminationReason;
    int initialBoundProteins = 0;
    int remainingBoundProteins = 0;
    std::size_t validationChecks = 0;
    std::size_t failedChecks = 0;
    std::vector<PhysicalCluster> initialPhysicalClusters;
    std::vector<InitialCluster> clusters;
    std::vector<TrackedMolecule> molecules;
};

/** Slow, independent reference used only by the diagnostic and its tests. */
class ClusterDiagnosticValidator {
public:
    ClusterDiagnosticValidator(int length, const std::vector<PhysicalCluster>& initial,
                               const ClusterSizeSelection& selection);
    void validate(const std::vector<State>& sites, const std::vector<PhysicalCluster>& physical,
                  const ClusterTracker& tracker, int boundProteins);
    void validateEvent(const PastEvent& event, double relativeTime,
                       const std::vector<State>& before, const std::vector<State>& after,
                       const std::vector<PhysicalCluster>& physical, const ClusterTracker& tracker,
                       int boundProteins, const ClusterEditObservation& observation);
    void describe(std::ostream& out) const;
    std::size_t checks() const { return checks_; }
    std::size_t failedChecks() const { return failedChecks_; }

private:
    void check(bool condition, const char* message);
    struct ExpectedMolecule {
        int clusterId;
        PhysicalMolecule initial;
        std::optional<double> departed;
    };
    struct ExpectedCluster {
        int id;
        int left;
        int right;
        int specific;
        int nonspecific;
        std::vector<int> members;
    };
    std::vector<std::optional<int>> labels_;
    std::vector<ExpectedMolecule> molecules_;
    std::vector<ExpectedCluster> clusters_;
    bool tracksAll_ = true;
    std::size_t checks_ = 0;
    std::size_t failedChecks_ = 0;
};
