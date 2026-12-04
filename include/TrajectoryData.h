#pragma once

#include "Edit.h"
#include <cstddef>
#include <vector>

enum class RecordingMode { WASHOUT_ONLY, FULL_TRAJECTORY };

struct PastEvent {
    int index;
    Edit edit;
};

struct OccupancyMarker {
    std::size_t eventCount;
    double time;
    const char* phase;
};

/** Recorded samples shared by the simulator and immutable analysis snapshots. */
struct TrajectoryData {
    std::vector<int> initialState;
    std::vector<PastEvent> events;
    std::vector<double> times;
    std::vector<int> occupancy;
    std::vector<OccupancyMarker> markers;
};
