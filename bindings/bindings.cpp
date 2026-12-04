#include "CoopTF.h"
#include "ClusterStatistics.h"
#include "MultiTFMarkovChain.h"
#include "SingleStrandTopo.h"
#include "TrajectoryAnalysis.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <map>
#include <mutex>
#include <ostream>

namespace py = pybind11;
using namespace pybind11::literals;

namespace {
// Redirect only this diagnostic stream. Flush a single checkpoint at a time to
// Python's stdout, including the stream installed by Jupyter.
class DiagnosticOutput : public std::streambuf {
public:
    explicit DiagnosticOutput(py::object target) : target_(std::move(target)) {}

protected:
    int_type overflow(int_type value) override {
        if (!traits_type::eq_int_type(value, traits_type::eof())) {
            buffer_.push_back(traits_type::to_char_type(value));
        }
        return traits_type::not_eof(value);
    }

    std::streamsize xsputn(const char* data, std::streamsize size) override {
        buffer_.append(data, static_cast<std::size_t>(size));
        return size;
    }

    int sync() override {
        if (!buffer_.empty()) {
            py::gil_scoped_acquire lock;
            target_.attr("write")(buffer_);
            target_.attr("flush")();
            buffer_.clear();
        }
        return 0;
    }

private:
    py::object target_;
    std::string buffer_;
};

py::dict physicalMolecule(const PhysicalMolecule& molecule) {
    return py::dict("head"_a = molecule.head, "width"_a = molecule.width, "protein_id"_a = molecule.protein,
                    "strand_side"_a = molecule.side, "binding_state"_a = molecule.binding);
}

py::dict diagnosticResult(const ClusterWashoutResult& result) {
    std::map<int, int> distribution;
    py::list initial, clusters, molecules, dissociationTimes, washoutTimes;
    for (const auto& group : result.initialPhysicalClusters) {
        ++distribution[group.size()];
        py::list members;
        for (const auto& molecule : group.molecules) members.append(physicalMolecule(molecule));
        initial.append(py::dict("initial_cluster_id"_a = py::len(initial), "size"_a = group.size(),
                               "left"_a = group.left, "right"_a = group.right,
                               "specific_count"_a = group.specificCount,
                               "nonspecific_count"_a = group.nonspecificCount, "molecules"_a = members));
    }
    for (const auto& molecule : result.molecules) {
        auto row = py::dict("molecule_id"_a = molecule.id, "initial_cluster_id"_a = molecule.initialClusterId,
                            "initial_head"_a = molecule.initial.head, "initial_width"_a = molecule.initial.width,
                            "initial_protein_id"_a = molecule.initial.protein,
                            "initial_strand_side"_a = molecule.initial.side,
                            "initial_binding_state"_a = molecule.initial.binding);
        row["current_head"] = py::cast(molecule.currentHead);
        row["current_strand_side"] = molecule.currentHead ? py::cast(molecule.currentSide) : py::none();
        row["current_binding_state"] = molecule.currentHead ? py::cast(molecule.currentBinding) : py::none();
        row["dissociation_time"] = py::cast(molecule.dissociationTime);
        row["censored"] = !molecule.dissociationTime;
        if (molecule.dissociationTime) dissociationTimes.append(*molecule.dissociationTime);
        molecules.append(std::move(row));
    }
    for (const auto& cluster : result.clusters) {
        if (cluster.washoutTime) washoutTimes.append(*cluster.washoutTime);
        py::list constituentTimes;
        for (int id : cluster.moleculeIds) constituentTimes.append(py::cast(result.molecules[id].dissociationTime));
        clusters.append(py::dict("initial_cluster_id"_a = cluster.id, "initial_size"_a = cluster.size(),
            "initial_left"_a = cluster.left, "initial_right"_a = cluster.right,
            "initial_specific_count"_a = cluster.specificCount, "initial_nonspecific_count"_a = cluster.nonspecificCount,
            "molecule_ids"_a = cluster.moleculeIds, "protein_composition"_a = cluster.proteinComposition,
            "remaining_proteins"_a = cluster.survivors, "first_dissociation_time"_a = cluster.firstDissociationTime,
            "washout_time"_a = cluster.washoutTime, "dissociation_times"_a = constituentTimes,
            "completed"_a = cluster.washoutTime.has_value(), "censored"_a = cluster.censored));
    }
    return py::dict("validation_passed"_a = result.failedChecks == 0, "event_count"_a = result.events,
        "washout_start_time"_a = result.washoutStart, "observation_duration"_a = result.duration,
        "termination_reason"_a = result.terminationReason, "initial_bound_proteins"_a = result.initialBoundProteins,
        "remaining_bound_proteins"_a = result.remainingBoundProteins, "initial_cluster_count"_a = py::len(initial),
        "initial_cluster_size_distribution"_a = distribution, "initial_physical_clusters"_a = initial,
        "selected_cluster_count"_a = py::len(clusters), "clusters"_a = clusters, "molecules"_a = molecules,
        "dissociation_times"_a = dissociationTimes, "completed_washout_times"_a = washoutTimes,
        "completed_cluster_count"_a = py::len(washoutTimes),
        "censored_cluster_count"_a = py::len(clusters) - py::len(washoutTimes),
        "validation_checks"_a = result.validationChecks, "failed_checks"_a = result.failedChecks);
}

// Every Python chain owns a clone, even when the same topology is passed twice.
class PythonChain {
public:
    PythonChain(int length, const SingleStrandTopo& topology, std::vector<float> sequence,
                const std::optional<std::vector<int>>& initial)
        : topology_(topology.clone()) {
        if (initial) {
            std::vector<State> states;
            states.reserve(initial->size());
            for (int id : *initial) {
                states.push_back(State::fromStateID(id, topology.getNumSides(), topology.getNumProteins()));
            }
            chain_ = std::make_unique<MultiTFMarkovChain>(length, *topology_, states, std::move(sequence));
        } else {
            chain_ = std::make_unique<MultiTFMarkovChain>(length, *topology_, std::move(sequence));
        }
    }

    template <typename Work>
    auto withChain(Work work) {
        py::gil_scoped_release release;
        std::lock_guard<std::mutex> lock(mutex_);
        return work(*chain_);
    }

private:
    std::unique_ptr<SubChainTopo> topology_;
    std::unique_ptr<MultiTFMarkovChain> chain_;
    std::mutex mutex_;
};

template <typename Work>
auto native(Work work) {
    py::gil_scoped_release release;
    return work();
}

template <typename T>
py::array_t<T> array(std::vector<T> values) {
    if (values.empty()) return py::array_t<T>(0);
    auto owner = std::make_unique<std::vector<T>>(std::move(values));
    auto* buffer = owner.get();
    py::capsule base(buffer, [](void* p) { delete static_cast<std::vector<T>*>(p); });
    owner.release();
    return py::array_t<T>(buffer->size(), buffer->data(), base);
}

py::array_t<double> durationArray(std::shared_ptr<const std::vector<double>> durations) {
    if (!durations) throw std::invalid_argument("A completed off-binding run is required.");
    py::array_t<double> result(0);
    if (!durations->empty()) {
        // A duration array keeps only the compact results alive, even after a full run.
        const auto size = durations->size();
        const auto* data = durations->data();
        using Owner = decltype(durations);
        auto owner = std::make_unique<Owner>(std::move(durations));
        py::capsule base(owner.get(), [](void* p) { delete static_cast<Owner*>(p); });
        owner.release();
        result = py::array_t<double>(size, data, base);
    }
    result.attr("setflags")(false);
    return result;
}

template <typename T>
py::array_t<T> matrix(std::vector<T> values, py::ssize_t length, py::ssize_t intervals) {
    if (values.empty()) return py::array_t<T>({length, intervals});
    auto owner = std::make_unique<std::vector<T>>(std::move(values));
    auto* buffer = owner.get();
    py::capsule base(buffer, [](void* p) { delete static_cast<std::vector<T>*>(p); });
    owner.release();
    constexpr auto itemSize = static_cast<py::ssize_t>(sizeof(T));
    return py::array_t<T>({length, intervals}, {itemSize, itemSize * length}, buffer->data(), base);
}

template <typename Count>
py::tuple occupancyPair(std::pair<std::vector<double>, std::vector<Count>> values) {
    return py::make_tuple(array(std::move(values.first)), array(std::move(values.second)));
}

py::dict markerColumns(const TrajectoryData& data) {
    std::vector<std::size_t> indices;
    std::vector<double> times;
    std::vector<int> counts;
    py::list phases;
    for (const auto& marker : data.markers) {
        indices.push_back(marker.eventCount);
        times.push_back(marker.time);
        counts.push_back(data.occupancy.at(marker.eventCount));
        phases.append(marker.phase);
    }
    return py::dict("event_count"_a = array(std::move(indices)), "time"_a = array(std::move(times)),
                    "phase"_a = phases, "occupancy"_a = array(std::move(counts)));
}

template <typename T>
std::vector<int> eventColumn(const std::vector<PastEvent>& events, T member) {
    std::vector<int> result;
    result.reserve(events.size());
    for (const auto& event : events) result.push_back(member(event));
    return result;
}

const auto indexColumn = [](const PastEvent& event) { return event.index; };
const auto typeColumn = [](const PastEvent& event) { return static_cast<int>(event.edit.type); };
const auto proteinColumn = [](const PastEvent& event) { return event.edit.protein; };
const auto sideColumn = [](const PastEvent& event) { return event.edit.strandSide; };

template <typename T>
auto chainColumn(T member) {
    return [member](PythonChain& wrapper) {
        return array(wrapper.withChain([&](const auto& chain) { return eventColumn(chain.getEvents(), member); }));
    };
}

template <typename T>
auto chainValue(T member) {
    return [member](PythonChain& wrapper) {
        return wrapper.withChain([&](const auto& chain) { return (chain.*member)(); });
    };
}

std::vector<int> expandedState(const MultiTFMarkovChain& chain, std::vector<int> heads, bool expand) {
    if (!expand) return heads;
    return TrajectoryAnalysis::expandState(heads, chain.getNumSides(), chain.getProteinWidths());
}
}

void bindClusterAnalysis(py::module_& module);

PYBIND11_MODULE(multitf, module) {
    module.doc() = "Native Multi-TF simulation and trajectory analysis";
    PYBIND11_NUMPY_DTYPE_EX(BindingSample, switchTime, "switch_time", index, "index",
                           proteinId, "protein_id", bindingTime, "binding_time",
                           unbindingTime, "unbinding_time", holdingTime, "holding_time");

    py::enum_<RecordingMode>(module, "RecordingMode")
        .value("WASHOUT_ONLY", RecordingMode::WASHOUT_ONLY)
        .value("FULL_TRAJECTORY", RecordingMode::FULL_TRAJECTORY);
    py::enum_<EditType>(module, "EditType")
        .value("BIND_NS", EditType::BIND_NS)
        .value("UNBIND_NS", EditType::UNBIND_NS)
        .value("SWITCH_SIDE", EditType::SWITCH_SIDE)
        .value("BIND_S", EditType::BIND_S)
        .value("UNBIND_S", EditType::UNBIND_S)
        .value("SLIDE_RIGHT", EditType::SLIDE_RIGHT)
        .value("SLIDE_LEFT", EditType::SLIDE_LEFT);
    py::enum_<StateType>(module, "StateType")
        .value("FREE", StateType::FREE)
        .value("BOUND_NS", StateType::BOUND_NS)
        .value("BOUND_S", StateType::BOUND_S);
    bindClusterAnalysis(module);
    module.def("encode_state", [](StateType state, int protein, int side, int sides, int proteins) {
        const int id = State{state, side, protein}.getStateID(sides, proteins);
        if (id < 0) throw std::invalid_argument("Invalid state for this topology.");
        return id;
    }, "state"_a, "protein"_a, "side"_a, "num_sides"_a, "num_proteins"_a,
       "Encode a state with one-based protein and side IDs.");
    module.def("decode_state", [](int id, int sides, int proteins) {
        const auto state = State::fromStateID(id, sides, proteins);
        return py::make_tuple(state.state, state.protein, state.strandSide);
    }, "state_id"_a, "num_sides"_a, "num_proteins"_a, "Return (StateType, protein, side).");
    module.def("edit_type_name", [](int value) {
        if (value < 0 || value > static_cast<int>(EditType::SLIDE_LEFT)) {
            throw std::invalid_argument("Invalid edit type.");
        }
        return Edit{static_cast<EditType>(value), 0, 0}.typeAsString();
    }, "edit_type"_a, "Translate an integer event edit ID to its CSV name.");

    py::class_<CoopTF>(module, "CoopTF")
        .def(py::init([](double bindNs, double unbindNs, std::optional<double> bindS, double unbindS,
                        double slide, double sideSwitch, double thetaB, double thetaS,
                        double w, int width, int radius) {
            return std::make_unique<CoopTF>(CoopTFParameters{
                bindNs, unbindNs, bindS, unbindS, slide, sideSwitch, thetaB, thetaS, w, width, radius});
        }), "bind_ns_rate"_a = 0.1, "unbind_ns_rate"_a = 1.0, "bind_s_rate"_a = 0.01,
            "unbind_s_rate"_a = 0.1, "slide_rate"_a = 2.0, "switch_rate"_a = 0.1,
            "theta_b"_a = 1.0, "theta_s"_a = 0.5, "w"_a = 1.0, "width"_a = 1,
            "interaction_radius"_a = 2,
            "Configure a protein. A sequence overrides bind_s_rate. None requires a sequence.")
        .def_property_readonly("width", &CoopTF::getWidth)
        .def_property_readonly("interaction_radius", &CoopTF::getEffectRadius);

    py::class_<SingleStrandTopo>(module, "SingleStrandTopo")
        .def(py::init([](const std::vector<CoopTF*>& proteins) {
            std::vector<std::unique_ptr<Protein>> copies;
            copies.reserve(proteins.size());
            for (const auto* protein : proteins) {
                if (!protein) throw std::invalid_argument("Protein must be a CoopTF instance.");
                copies.push_back(protein->clone());
            }
            return std::make_unique<SingleStrandTopo>(std::move(copies));
        }), "proteins"_a, "Create a one-sided topology owning copies of the supplied proteins.")
        .def("get_num_sides", &SingleStrandTopo::getNumSides)
        .def("get_num_proteins", &SingleStrandTopo::getNumProteins);

    py::class_<PythonChain>(module, "MultiTFMarkovChain")
        .def(py::init<int, const SingleStrandTopo&, std::vector<float>, const std::optional<std::vector<int>>&>(),
             "length"_a, "topology"_a, "sequence"_a = std::vector<float>{},
             "initial_state"_a = py::none(), "Construct an independent chain from optional head-only state IDs.")
        .def("run_simulation", [](PythonChain& self, double time) {
            self.withChain([&](auto& chain) { chain.runSimulation(time); });
        }, "run_time"_a, "Record a new trajectory from the current configuration.")
        .def("run_off_binding_test", [](PythonChain& self, float time, int iterations,
                                      RecordingMode mode, std::optional<int> full, ClusterTrackingConfig clusters) {
            return durationArray(self.withChain([&](auto& chain) {
                chain.runOffBindingTest(time, iterations, mode, full, clusters);
                return chain.getWashoutDurations();
            }));
        }, "on_binding_time"_a, "iterations"_a, "recording_mode"_a = RecordingMode::FULL_TRAJECTORY,
           "num_full_trajectories"_a = py::none(), "cluster_tracking"_a = ClusterTrackingConfig{},
           "Run washout cycles serially and return all durations.")
        .def("parallel_off_binding_test", [](PythonChain& self, float time, int iterations, int threads,
                                           RecordingMode mode, std::optional<int> full, ClusterTrackingConfig clusters) {
            return durationArray(self.withChain([&](auto& chain) {
                chain.parallelOffBindingTest(time, iterations, threads, mode, full, clusters);
                return chain.getWashoutDurations();
            }));
        }, "on_binding_time"_a, "iterations"_a, "num_threads"_a,
           "recording_mode"_a = RecordingMode::FULL_TRAJECTORY, "num_full_trajectories"_a = py::none(),
           "cluster_tracking"_a = ClusterTrackingConfig{},
           "Run independent cycles in OpenMP and return all durations in logical iteration order.")
        .def("get_cluster_tracking_results", [](PythonChain& self) -> std::optional<ClusterStatistics> {
            auto result = self.withChain([](const auto& chain) { return chain.getClusterTrackingResults(); });
            if (!result) return {};
            return ClusterStatistics(std::move(result));
        })
        .def("detect_clusters", [](PythonChain& self) {
            return self.withChain([](const auto& chain) { return chain.detectClusters(); });
        })
        .def("get_num_applied_events", chainValue(&MultiTFMarkovChain::getNumAppliedEvents))
        .def("get_num_washout_workers", chainValue(&MultiTFMarkovChain::getNumWashoutWorkers))
        .def("cluster_washout_test", [](PythonChain& self, float time, std::optional<int> maxEvents,
                                      std::optional<std::variant<int, std::vector<int>>> sizes, bool verbose,
                                      std::optional<int> minimum, std::optional<int> maximum) {
            ClusterSizeSelection selection{{}, minimum, maximum};
            if (sizes) {
                if (auto* single = std::get_if<int>(&*sizes)) selection.sizes = std::vector<int>{*single};
                else selection.sizes = std::move(std::get<std::vector<int>>(*sizes));
            }
            DiagnosticOutput buffer(py::module_::import("sys").attr("stdout"));
            std::ostream out(&buffer);
            out.exceptions(std::ios::badbit);
            auto result = self.withChain([&](auto& chain) {
                return chain.clusterWashoutTest(time, out, maxEvents, selection, verbose);
            });
            return diagnosticResult(result);
        }, "on_binding_time"_a, "max_events"_a = py::none(), "cluster_sizes"_a = py::none(), "verbose"_a = true,
           py::kw_only(), "min_cluster_size"_a = py::none(), "max_cluster_size"_a = py::none(),
           "Run a serial cluster diagnostic. Times are relative to binding shutdown unless specified.")
        .def("reset_trajectory", [](PythonChain& self) {
            self.withChain([](auto& chain) { chain.resetTrajectory(); });
        }, "Clear history and reset the clock, retaining the current configuration.")
        .def("set_seed", [](PythonChain& self, std::uint32_t seed) {
            self.withChain([&](auto& chain) { chain.setSeed(seed); });
        }, "seed"_a)
        .def("write_to_csv", [](PythonChain& self, const std::string& filename, std::optional<double> time) {
            self.withChain([&](const auto& chain) { chain.writeToCSV(filename, time.value_or(chain.getRuntime())); });
        }, "filename"_a, "run_time"_a = py::none())
        .def("export_occupancy", [](PythonChain& self, const std::string& filename) {
            self.withChain([&](const auto& chain) { chain.exportOccupancy(filename); });
        }, "filename"_a)
        .def("get_length", chainValue(&MultiTFMarkovChain::getLength))
        .def("get_num_sides", chainValue(&MultiTFMarkovChain::getNumSides))
        .def("get_num_proteins", chainValue(&MultiTFMarkovChain::getNumProteins))
        .def("get_runtime", chainValue(&MultiTFMarkovChain::getRuntime), "Return the observation horizon.")
        .def("get_recorded_runtime", chainValue(&MultiTFMarkovChain::getRecordedRuntime))
        .def("get_num_full_trajectories", chainValue(&MultiTFMarkovChain::getNumFullTrajectories))
        .def("get_num_simulated_iterations", chainValue(&MultiTFMarkovChain::getNumSimulatedIterations))
        .def("get_washout_durations", [](PythonChain& self) {
            return durationArray(self.withChain([](const auto& chain) { return chain.getWashoutDurations(); }));
        })
        .def("get_current_time", chainValue(&MultiTFMarkovChain::getCurrentTime))
        .def("get_num_events", chainValue(&MultiTFMarkovChain::getNumEvents))
        .def("is_off_binding_run", chainValue(&MultiTFMarkovChain::isOffBindingRun))
        .def("get_on_binding_time", [](PythonChain& self) {
            return self.withChain([](const auto& chain) -> std::optional<double> {
                if (!chain.isOffBindingRun()) return {};
                return chain.getOnBindingTime();
            });
        })
        .def("get_protein_widths", [](PythonChain& self) {
            return array(self.withChain([](const auto& chain) { return chain.getProteinWidths(); }));
        })
        .def("get_initial_state", [](PythonChain& self, bool expand) {
            return array(self.withChain([&](const auto& chain) {
                return expandedState(chain, chain.getInitialState(), expand);
            }));
        }, "expand_widths"_a = false)
        .def("get_current_state", [](PythonChain& self, bool expand) {
            return array(self.withChain([&](const auto& chain) {
                return expandedState(chain, chain.getCurrentState(), expand);
            }));
        }, "expand_widths"_a = false)
        .def("get_event_times", [](PythonChain& self) {
            return array(self.withChain([](const auto& chain) { return chain.getEventTimes(); }));
        })
        .def("get_event_indices", chainColumn(indexColumn))
        .def("get_edit_types", chainColumn(typeColumn))
        .def("get_event_proteins", chainColumn(proteinColumn))
        .def("get_event_sides", chainColumn(sideColumn))
        .def("get_events", [](PythonChain& self) {
            auto snapshot = self.withChain([](const auto& chain) {
                chain.requireTrajectory();
                return chain.getTrajectoryData();
            });
            auto columns = native([&] {
                std::vector<int> indices, types, proteins, sides;
                const auto size = snapshot->events.size();
                for (auto* column : {&indices, &types, &proteins, &sides}) column->reserve(size);
                for (const auto& event : snapshot->events) {
                    indices.push_back(indexColumn(event));
                    types.push_back(typeColumn(event));
                    proteins.push_back(proteinColumn(event));
                    sides.push_back(sideColumn(event));
                }
                return std::make_tuple(snapshot->times, std::move(indices), std::move(types),
                                       std::move(proteins), std::move(sides));
            });
            auto& [times, indices, types, proteins, sides] = columns;
            return py::dict("time"_a = array(std::move(times)), "index"_a = array(std::move(indices)),
                "edit"_a = array(std::move(types)), "protein"_a = array(std::move(proteins)),
                "side"_a = array(std::move(sides)));
        }, "Copy all event columns into independent NumPy arrays.")
        .def("get_occupancy", [](PythonChain& self) {
            auto snapshot = self.withChain([](const auto& chain) { return TrajectoryAnalysis(chain); });
            auto [times, counts] = native([&] { return snapshot.getOccupancy(); });
            return py::dict("time"_a = array(std::move(times)), "occupancy"_a = array(std::move(counts)));
        })
        .def("get_occupancy_markers", [](PythonChain& self) {
            auto snapshot = self.withChain([](const auto& chain) {
                chain.requireTrajectory();
                return chain.getTrajectoryData();
            });
            return markerColumns(*snapshot);
        });

    py::class_<TrajectoryAnalysis>(module, "TrajectoryAnalysis")
        .def(py::init([](PythonChain& self) {
            return self.withChain([](const auto& chain) { return TrajectoryAnalysis(chain); });
        }), "chain"_a, "Capture a read-only history snapshot without copying event storage.")
        .def("get_length", &TrajectoryAnalysis::getLength)
        .def("get_num_sides", &TrajectoryAnalysis::getNumSides)
        .def("get_num_proteins", &TrajectoryAnalysis::getNumProteins)
        .def("get_runtime", &TrajectoryAnalysis::getRuntime)
        .def("get_recorded_runtime", &TrajectoryAnalysis::getRecordedRuntime)
        .def("get_num_full_trajectories", &TrajectoryAnalysis::getNumFullTrajectories)
        .def("get_num_simulated_iterations", &TrajectoryAnalysis::getNumSimulatedIterations)
        .def("get_iteration_time_range", &TrajectoryAnalysis::getIterationTimeRange, "iteration"_a)
        .def("is_off_binding_run", &TrajectoryAnalysis::isOffBindingRun)
        .def("get_protein_widths", [](const TrajectoryAnalysis& self) { return array(self.getProteinWidths()); })
        .def("get_initial_state", [](const TrajectoryAnalysis& self, bool expand) {
            return array(native([&] {
                if (!expand) return self.getInitialState();
                return TrajectoryAnalysis::expandState(self.getInitialState(), self.getNumSides(), self.getProteinWidths());
            }));
        }, "expand_widths"_a = false)
        .def("get_state_at", [](const TrajectoryAnalysis& self, double time, bool expand) {
            return array(native([&] { return self.getStateAt(time, expand); }));
        }, "time"_a, "expand_widths"_a = false, "Return the state after all events at the given time.")
        .def("get_state_matrix", [](const TrajectoryAnalysis& self, double start,
                                    std::optional<double> end, bool expand, const std::vector<int>& widths) {
            auto result = native([&] { return self.getStateMatrix(start, end, expand, widths); });
            auto values = std::visit([&](auto& data) {
                return py::array(matrix(std::move(data), self.getLength(), result.edges.size() - 1));
            }, result.values);
            return py::make_tuple(array(std::move(result.edges)), std::move(values));
        }, "time_start"_a = 0.0, "time_end"_a = py::none(), "expand_widths"_a = true,
           "protein_widths"_a = std::vector<int>{}, "Return interval edges and a position-by-interval matrix.")
        .def("get_holding_times", [](const TrajectoryAnalysis& self, int id, bool exclude) {
            return array(native([&] { return self.getHoldingTimes(id, exclude); }));
        }, "state_id"_a, "exclude_boundary"_a = true, "Include the final, possibly right-censored, interval.")
        .def("get_holding_times_for_exact_state", [](const TrajectoryAnalysis& self, const std::vector<int>& target) {
            return array(native([&] { return self.getHoldingTimesForExactState(target); }));
        }, "target_state"_a, "Match head-only IDs and include the final observed interval.")
        .def("get_stationary_prob", &TrajectoryAnalysis::getStationaryProb, "target_state"_a,
             "burn_in"_a = 0.0, "Time-weighted estimate for a time-homogeneous run.",
             py::call_guard<py::gil_scoped_release>())
        .def("get_occupancy", [](const TrajectoryAnalysis& self, std::optional<int> iteration) {
            return occupancyPair(native([&] { return self.getOccupancy(iteration); }));
        }, "iteration"_a = py::none())
        .def("get_occupancy_fraction", [](const TrajectoryAnalysis& self, std::optional<int> iteration) {
            return occupancyPair(native([&] { return self.getOccupancyFraction(iteration); }));
        }, "iteration"_a = py::none())
        .def("get_off_binding_empty_times", [](const TrajectoryAnalysis& self) {
            return durationArray(self.getWashoutDurations());
        })
        .def("get_occupancy_markers", [](const TrajectoryAnalysis& self) {
            return markerColumns(self.getTrajectoryData());
        })
        .def("sample_binding_episodes", [](const TrajectoryAnalysis& self, double sampleLength) {
            auto result = native([&] {
                auto records = self.sampleBindingEpisodes(sampleLength);
                std::vector<double> times;
                times.reserve(records.size());
                for (const auto& record : records) times.push_back(record.holdingTime);
                return std::make_pair(std::move(times), std::move(records));
            });
            return py::make_tuple(array(std::move(result.first)), array(std::move(result.second)));
        }, "sample_length"_a = 1000.0, "Sample full, uncensored episodes at regularly spaced switches.");
}
