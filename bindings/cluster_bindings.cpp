#include "ClusterStatistics.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <limits>

namespace py = pybind11;
using namespace pybind11::literals;

namespace {
template <class Work>
auto native(Work work) {
    py::gil_scoped_release release;
    return work();
}

template <class T>
py::array_t<T> array(std::vector<T> values) {
    auto owner = std::make_unique<std::vector<T>>(std::move(values));
    auto* buffer = owner.get();
    py::capsule base(buffer, [](void* p) { delete static_cast<std::vector<T>*>(p); });
    owner.release();
    return py::array_t<T>(buffer->size(), buffer->data(), base);
}

py::dict curves(ClusterCurves result) {
    py::dict groups;
    for (auto& [size, row] : result.groups) {
        groups[py::int_(size)] = py::dict("values"_a = array(std::move(row.values)),
                                         "counts"_a = array(std::move(row.counts)));
    }
    return py::dict("times"_a = array(std::move(result.times)), "groups"_a = groups);
}

class PhysicalSamples {
public:
    PhysicalSamples(const ClusterStatistics& results, std::optional<int> iterationId)
        : snapshot_(results.owner()), iterationId_(iterationId) {
        if (!snapshot_->physicalSamplingEnabled) throw std::logic_error("Physical sampling was not configured.");
        if (iterationId_ && *iterationId_ < 0) throw std::invalid_argument("Iteration ID must be nonnegative.");
        if (iterationId_) {
            const auto& rows = snapshot_->iterations;
            iteration_ = std::lower_bound(rows.begin(), rows.end(), *iterationId_,
                [](const auto& row, int id) { return row.iterationId < id; }) - rows.begin();
        }
    }

    py::tuple next(const py::object& parent) {
        while (iteration_ < snapshot_->iterations.size()) {
            const auto& row = snapshot_->iterations[iteration_];
            if (iterationId_ && row.iterationId != *iterationId_) break;
            if (sample_ < row.physicalSamples.size()) {
                const auto& sample = row.physicalSamples[sample_++];
                return py::make_tuple(row.iterationId, py::cast(&sample, py::return_value_policy::reference_internal, parent));
            }
            ++iteration_;
            sample_ = 0;
        }
        throw py::stop_iteration();
    }

private:
    std::shared_ptr<const ClusterTrackingResult> snapshot_;
    std::optional<int> iterationId_;
    std::size_t iteration_ = 0;
    std::size_t sample_ = 0;
};
}

void bindClusterAnalysis(py::module_& module) {
    py::enum_<ClusterRetention>(module, "ClusterRetention")
        .value("DETAILED", ClusterRetention::DETAILED)
        .value("WASHOUT_TIMES_ONLY", ClusterRetention::WASHOUT_TIMES_ONLY)
        .value("AGGREGATE_ONLY", ClusterRetention::AGGREGATE_ONLY);
    py::enum_<ClusterScope>(module, "ClusterScope")
        .value("ALL", ClusterScope::ALL)
        .value("RETAINED", ClusterScope::RETAINED)
        .value("DETAILED", ClusterScope::DETAILED);

    py::class_<ClusterTrackingConfig>(module, "ClusterTrackingConfig")
        .def(py::init([](bool enabled, std::optional<std::vector<int>> sizes, std::optional<int> minimum,
                         std::optional<int> maximum, ClusterRetention retention, std::optional<int> detailed,
                         bool distribution, std::vector<double> grid, std::vector<double> sampleTimes,
                         std::optional<double> interval, bool boundaries, bool timing) {
            return ClusterTrackingConfig{enabled, {std::move(sizes), minimum, maximum}, retention, detailed,
                distribution, std::move(grid), std::move(sampleTimes), interval, boundaries, timing};
        }), py::kw_only(), "enabled"_a = false, "cluster_sizes"_a = py::none(), "min_cluster_size"_a = py::none(),
            "max_cluster_size"_a = py::none(), "retention"_a = ClusterRetention::DETAILED,
            "detailed_iterations"_a = py::none(), "record_initial_size_distribution"_a = false,
            "aggregate_times"_a = std::vector<double>{}, "physical_sampling_times"_a = std::vector<double>{},
            "physical_sampling_interval"_a = py::none(), "record_sample_boundaries"_a = false,
            "measure_timings"_a = false);
    py::class_<InitialClusterFilter>(module, "ClusterFilter")
        .def(py::init([](std::optional<int> size, std::optional<int> iteration, std::optional<int> specific,
                         std::map<int, int> composition) {
            InitialClusterFilter filter{size, iteration, specific, std::move(composition)};
            filter.validate();
            return filter;
        }), py::kw_only(), "initial_size"_a = py::none(), "iteration_id"_a = py::none(),
            "specific_count"_a = py::none(), "protein_counts"_a = std::map<int, int>{});

    py::class_<PhysicalMolecule>(module, "PhysicalMolecule")
        .def_readonly("head", &PhysicalMolecule::head)
        .def_readonly("width", &PhysicalMolecule::width)
        .def_readonly("protein_id", &PhysicalMolecule::protein)
        .def_readonly("strand_side", &PhysicalMolecule::side)
        .def_readonly("binding_state", &PhysicalMolecule::binding);
    py::class_<PhysicalCluster>(module, "PhysicalCluster")
        .def_readonly("left", &PhysicalCluster::left)
        .def_readonly("right", &PhysicalCluster::right)
        .def_readonly("specific_count", &PhysicalCluster::specificCount)
        .def_readonly("nonspecific_count", &PhysicalCluster::nonspecificCount)
        .def_property_readonly("size", &PhysicalCluster::size)
        .def_readonly("molecules", &PhysicalCluster::molecules);
    py::class_<PhysicalClusterSample>(module, "PhysicalClusterSample")
        .def_readonly("time", &PhysicalClusterSample::time)
        .def_readonly("clusters", &PhysicalClusterSample::clusters)
        .def_readonly("bound_proteins", &PhysicalClusterSample::boundProteins)
        .def_readonly("specific_count", &PhysicalClusterSample::specificCount)
        .def_readonly("nonspecific_count", &PhysicalClusterSample::nonspecificCount)
        .def_readonly("max_size", &PhysicalClusterSample::maxSize)
        .def_readonly("mean_size", &PhysicalClusterSample::meanSize)
        .def_readonly("size_distribution", &PhysicalClusterSample::sizeDistribution)
        .def_readonly("protein_composition", &PhysicalClusterSample::proteinComposition)
        .def_readonly("boundaries", &PhysicalClusterSample::boundaries);
    py::class_<TrackedMolecule>(module, "TrackedMolecule")
        .def_readonly("molecule_id", &TrackedMolecule::id)
        .def_readonly("initial_cluster_id", &TrackedMolecule::initialClusterId)
        .def_readonly("initial", &TrackedMolecule::initial)
        .def_readonly("current_head", &TrackedMolecule::currentHead)
        .def_property_readonly("current_strand_side", [](const TrackedMolecule& row) -> std::optional<int> {
            if (row.currentHead) return row.currentSide;
            return {};
        })
        .def_property_readonly("current_binding_state", [](const TrackedMolecule& row) -> std::optional<StateType> {
            if (row.currentHead) return row.currentBinding;
            return {};
        })
        .def_readonly("dissociation_time", &TrackedMolecule::dissociationTime)
        .def_property_readonly("censored", [](const TrackedMolecule& molecule) { return !molecule.dissociationTime; });
    py::class_<ClusterView>(module, "InitialCluster")
        .def_property_readonly("iteration_id", &ClusterView::iterationId)
        .def_property_readonly("cluster_id", &ClusterView::id)
        .def_property_readonly("initial_size", &ClusterView::size)
        .def_property_readonly("left", &ClusterView::left)
        .def_property_readonly("right", &ClusterView::right)
        .def_property_readonly("specific_count", &ClusterView::specificCount)
        .def_property_readonly("nonspecific_count", &ClusterView::nonspecificCount)
        .def_property_readonly("remaining_proteins", &ClusterView::survivors)
        .def_property_readonly("censored", &ClusterView::censored)
        .def_property_readonly("completed", [](const ClusterView& view) { return view.washoutTime().has_value(); })
        .def_property_readonly("detailed", &ClusterView::detailed)
        .def_property_readonly("observation_duration", &ClusterView::observationDuration)
        .def_property_readonly("washout_time", &ClusterView::washoutTime)
        .def_property_readonly("first_dissociation_time", &ClusterView::firstDissociationTime)
        .def_property_readonly("protein_composition", &ClusterView::proteinComposition)
        .def_property_readonly("molecule_ids", &ClusterView::moleculeIds)
        .def("get_proteins", [](const py::object& self) {
            const auto& cluster = self.cast<const ClusterView&>();
            py::tuple rows(cluster.moleculeIds().size());
            for (int i = 0; i < cluster.size(); ++i)
                rows[i] = py::cast(&cluster.molecule(i), py::return_value_policy::reference_internal, self);
            return rows;
        })
        .def("get_protein_dissociation_times", [](const ClusterView& cluster) {
            std::vector<double> times;
            times.reserve(cluster.moleculeIds().size());
            for (int i = 0; i < cluster.size(); ++i)
                times.push_back(cluster.molecule(i).dissociationTime.value_or(std::numeric_limits<double>::quiet_NaN()));
            return array(std::move(times));
        }, "Return float64 times in molecule order. Censored molecules have NaN.")
        .def("get_trajectory", [](const ClusterView& cluster) {
            auto curve = native([&] { return cluster.survivalTrajectory(); });
            std::vector<double> times;
            std::vector<int> counts;
            for (const auto& [time, count] : curve) {
                times.push_back(time);
                counts.push_back(count);
            }
            return py::make_tuple(array(std::move(times)), array(std::move(counts)));
        });
    py::class_<ClusterStatistics::Cursor>(module, "_ClusterIterator")
        .def("__iter__", [](ClusterStatistics::Cursor& it) -> ClusterStatistics::Cursor& { return it; },
             py::return_value_policy::reference_internal)
        .def("__next__", [](ClusterStatistics::Cursor& it) {
            auto view = it.next();
            if (!view) throw py::stop_iteration();
            return *view;
        });
    py::class_<PhysicalSamples>(module, "_PhysicalSampleIterator")
        .def("__iter__", [](PhysicalSamples& it) -> PhysicalSamples& { return it; },
             py::return_value_policy::reference_internal)
        .def("__next__", [](const py::object& self) { return self.cast<PhysicalSamples&>().next(self); });
    py::class_<ClusterSizeStatistics>(module, "ClusterSizeStatistics")
        .def_readonly("clusters", &ClusterSizeStatistics::clusters)
        .def_readonly("completed", &ClusterSizeStatistics::completed)
        .def_readonly("censored", &ClusterSizeStatistics::censored)
        .def_readonly("completed_mean", &ClusterSizeStatistics::completedMean)
        .def_readonly("mean", &ClusterSizeStatistics::mean)
        .def_readonly("median", &ClusterSizeStatistics::median)
        .def_readonly("variance", &ClusterSizeStatistics::variance)
        .def_readonly("standard_deviation", &ClusterSizeStatistics::standardDeviation)
        .def_readonly("restricted_mean", &ClusterSizeStatistics::restrictedMean);

    py::class_<ClusterStatistics>(module, "ClusterTrackingResult")
        .def_property_readonly("observed_iterations", [](const ClusterStatistics& r) { return r.snapshot().observedIterations; })
        .def_property_readonly("physical_detections", [](const ClusterStatistics& r) { return r.snapshot().physicalDetections; })
        .def_property_readonly("local_edits", [](const ClusterStatistics& r) { return r.snapshot().localEdits; })
        .def_property_readonly("detection_seconds", [](const ClusterStatistics& r) { return r.snapshot().detectionSeconds; })
        .def_property_readonly("local_tracking_seconds", [](const ClusterStatistics& r) { return r.snapshot().localTrackingSeconds; })
        .def_property_readonly("retention", [](const ClusterStatistics& r) { return r.snapshot().retention; })
        .def_property_readonly("detailed_iterations", [](const ClusterStatistics& r) { return r.snapshot().detailedIterations; })
        .def_property_readonly("aggregate_times", [](const ClusterStatistics& r) { return array(r.snapshot().aggregateTimes); })
        .def("get_clusters", &ClusterStatistics::clusters, "filter"_a = InitialClusterFilter{}, "detailed_only"_a = false,
             "Iterate over retained clusters. Records omitted by retention are unavailable.")
        .def("get_cluster", &ClusterStatistics::getCluster, "iteration_id"_a, "cluster_id"_a)
        .def("get_trajectories", [](const ClusterStatistics& r, const InitialClusterFilter& filter) {
            return r.clusters(filter, true);
        }, "filter"_a = InitialClusterFilter{}, "Iterate over detailed cluster views. Call get_trajectory on each desired view.")
        .def("get_initial_size_distribution", &ClusterStatistics::initialSizeDistribution, "iteration_id"_a = py::none())
        .def("get_physical_cluster_samples", [](const ClusterStatistics& r, std::optional<int> iteration) {
            return PhysicalSamples(r, iteration);
        }, "iteration_id"_a = py::none(), "Iterate over (iteration ID, physical sample) pairs.")
        .def("get_statistics", [](const ClusterStatistics& r, const InitialClusterFilter& filter, ClusterScope scope,
                                  std::optional<double> horizon) {
            return native([&] { return r.statistics(filter, scope, horizon); });
        }, "filter"_a = InitialClusterFilter{}, "scope"_a = ClusterScope::ALL, "horizon"_a = py::none())
        .def("get_washout_times", [](const ClusterStatistics& r, const InitialClusterFilter& filter, ClusterScope scope) {
            return array(native([&] {
                std::vector<double> times;
                for (const auto& row : r.observations(filter, scope))
                    if (row.completed) times.push_back(row.time);
                return times;
            }));
        }, "filter"_a = InitialClusterFilter{}, "scope"_a = ClusterScope::ALL, "Return observed extinction times only.")
        .def("get_extinction_observations", [](const ClusterStatistics& r, const InitialClusterFilter& filter, ClusterScope scope) {
            auto rows = native([&] { return r.observations(filter, scope); });
            std::vector<double> times, first;
            std::vector<int> iterations, clusters, sizes;
            std::vector<std::uint8_t> completed;
            for (const auto& row : rows) {
                times.push_back(row.time);
                first.push_back(row.firstDissociationTime.value_or(std::numeric_limits<double>::quiet_NaN()));
                iterations.push_back(row.iterationId);
                clusters.push_back(row.clusterId);
                sizes.push_back(row.initialSize);
                completed.push_back(row.completed);
            }
            return py::dict("time"_a = array(std::move(times)), "first_dissociation_time"_a = array(std::move(first)),
                "iteration_id"_a = array(std::move(iterations)), "cluster_id"_a = array(std::move(clusters)),
                "initial_size"_a = array(std::move(sizes)), "completed"_a = array(std::move(completed)));
        }, "filter"_a = InitialClusterFilter{}, "scope"_a = ClusterScope::ALL)
        .def("get_protein_observations", [](const ClusterStatistics& r, const InitialClusterFilter& filter, ClusterScope scope) {
            const auto rows = native([&] { return r.proteinObservations(filter, scope); });
            std::vector<double> times;
            std::vector<int> iterations, clusters, molecules, sizes;
            std::vector<std::uint8_t> completed;
            for (const auto& row : rows) {
                times.push_back(row.time);
                iterations.push_back(row.iterationId);
                clusters.push_back(row.clusterId);
                molecules.push_back(row.moleculeId);
                sizes.push_back(row.initialSize);
                completed.push_back(row.completed);
            }
            return py::dict("time"_a = array(std::move(times)), "iteration_id"_a = array(std::move(iterations)),
                "cluster_id"_a = array(std::move(clusters)), "molecule_id"_a = array(std::move(molecules)),
                "initial_size"_a = array(std::move(sizes)), "completed"_a = array(std::move(completed)));
        }, "filter"_a = InitialClusterFilter{}, "scope"_a = ClusterScope::ALL)
        .def("get_mean_washout_curves", [](const ClusterStatistics& r, std::optional<std::vector<double>> times,
                                          bool normalize, const InitialClusterFilter& filter, ClusterScope scope) {
            return curves(native([&] { return r.washoutCurves(std::move(times), normalize, filter, scope); }));
        }, "times"_a = py::none(), "normalize"_a = true, "filter"_a = InitialClusterFilter{}, "scope"_a = ClusterScope::ALL)
        .def("get_survival_curves", [](const ClusterStatistics& r, std::optional<std::vector<double>> times,
                                      const InitialClusterFilter& filter, ClusterScope scope) {
            return curves(native([&] { return r.survivalCurves(std::move(times), filter, scope); }));
        }, "times"_a = py::none(), "filter"_a = InitialClusterFilter{}, "scope"_a = ClusterScope::ALL);
}
