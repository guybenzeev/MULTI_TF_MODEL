#pragma once

#include "State.h"
#include <vector>

struct PhysicalMolecule {
    int head;
    int width;
    int protein;
    int side;
    StateType binding;
};

struct PhysicalCluster {
    int left;  // Occupied boundaries, inclusive.
    int right;
    int specificCount = 0;
    int nonspecificCount = 0;
    std::vector<PhysicalMolecule> molecules;

    int size() const { return static_cast<int>(molecules.size()); }
};

class ClusterDetector {
public:
    /** Scan expanded site states without modifying them. Widths are indexed by protein ID minus one. */
    static std::vector<PhysicalCluster> detect(const std::vector<State>& sites,
                                               const std::vector<int>& widths,
                                               int numSides = 1);
};
