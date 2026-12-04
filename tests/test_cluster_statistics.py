import gc
import math
import unittest

import matplotlib.pyplot as plt
import numpy as np

import multitf as tf
from Visualize_Cluster_Trajectory import Visualize_Cluster_Trajectory, physical_cluster_statistics


def model(rate=1, binding=0, width=1):
    return tf.CoopTF(bind_ns_rate=binding, unbind_ns_rate=rate, bind_s_rate=0,
                     unbind_s_rate=0, slide_rate=0, switch_rate=0, width=width)


def bound(protein=1, num_proteins=1):
    return tf.encode_state(tf.StateType.BOUND_NS, protein, 1, 1, num_proteins)


def chain(proteins, initial):
    return tf.MultiTFMarkovChain(len(initial), tf.SingleStrandTopo(proteins), initial_state=initial)


def run(sim, config, iterations=1, threads=0, time=0):
    sim.set_seed(217)
    if threads:
        return sim.parallel_off_binding_test(time, iterations, threads, tf.RecordingMode.WASHOUT_ONLY,
                                             cluster_tracking=config)
    return sim.run_off_binding_test(time, iterations, tf.RecordingMode.WASHOUT_ONLY,
                                    cluster_tracking=config)


def config(**kwargs):
    return tf.ClusterTrackingConfig(enabled=True, **kwargs)


class ClusterStatisticsTests(unittest.TestCase):
    def test_native_diagnostic_exact_and_snapshot_lifetimes(self):
        def make():
            return chain([model(), model(width=2)], [bound(1, 2), bound(2, 2), 0, 0, bound(1, 2)])
        sim, diagnostic = make(), make()
        self.assertEqual([row.size for row in sim.detect_clusters()], [2, 1])
        diagnostic.set_seed(217)
        reference = diagnostic.cluster_washout_test(0, verbose=False)
        run(sim, config(record_initial_size_distribution=True, physical_sampling_times=[0, 100],
                        record_sample_boundaries=True))
        result = sim.get_cluster_tracking_results()
        self.assertEqual(result.get_initial_size_distribution(), {1: 1, 2: 1})
        self.assertEqual(result.get_initial_size_distribution(0), {1: 1, 2: 1})
        self.assertEqual(result.physical_detections, 1)
        rows = list(result.get_clusters())
        for row, native in zip(rows, reference["clusters"], strict=True):
            self.assertEqual(row.cluster_id, native["initial_cluster_id"])
            self.assertEqual(row.washout_time, native["washout_time"])
            np.testing.assert_array_equal(row.get_protein_dissociation_times(), native["dissociation_times"])
            self.assertEqual(row.protein_composition, native["protein_composition"])
        size_two = result.get_cluster(0, 0)
        times, count = size_two.get_trajectory()
        np.testing.assert_array_equal(count, [2, 1, 0])
        np.testing.assert_array_equal(times, [0, *sorted(reference["clusters"][0]["dissociation_times"])])
        stats = result.get_statistics(tf.ClusterFilter(initial_size=2))[2]
        self.assertEqual(stats.mean, size_two.washout_time)
        self.assertEqual(stats.median, size_two.washout_time)
        rows = list(result.get_clusters(tf.ClusterFilter(protein_counts={2: 1})))
        self.assertEqual(len(rows), 1)
        proteins = size_two.get_proteins()
        cursor = result.get_physical_cluster_samples()
        _, sample = next(cursor)
        self.assertEqual(sample.boundaries, [(0, 2), (4, 4)])
        self.assertEqual(next(cursor)[1].bound_proteins, 0)
        run(sim, tf.ClusterTrackingConfig())
        self.assertIsNone(sim.get_cluster_tracking_results())
        del size_two, result, sim, rows, cursor
        gc.collect()
        self.assertEqual(proteins[1].initial.width, 2)
        self.assertEqual(sample.bound_proteins, 3)

    def test_parallel_retention_scopes(self):
        grid = [0., 0.5, 1., 4., 20.]
        length = 4
        args = dict(aggregate_times=grid, record_initial_size_distribution=True, physical_sampling_times=[0, 20])
        full = chain([model(binding=500)], [0] * length)
        reduced = chain([model(binding=500)], [0] * length)
        run(full, config(**args), 27, 4, 0.1)
        run(reduced, config(retention=tf.ClusterRetention.AGGREGATE_ONLY, detailed_iterations=3, **args), 27, 4, 0.1)
        a, b = [sim.get_cluster_tracking_results() for sim in (full, reduced)]
        self.assertEqual(a.observed_iterations, b.observed_iterations)
        self.assertEqual(a.get_initial_size_distribution(), b.get_initial_size_distribution())
        self.assertEqual({row.iteration_id for row in b.get_clusters()}, {0, 1, 2})
        self.assertEqual({i for i, _ in b.get_physical_cluster_samples()}, set(range(27)))
        for size, row in a.get_mean_washout_curves()["groups"].items():
            np.testing.assert_array_equal(row["values"], b.get_mean_washout_curves(grid)["groups"][size]["values"])
        size_four = tf.ClusterFilter(initial_size=4)
        self.assertEqual(a.get_statistics(size_four)[4].clusters, b.get_statistics(size_four)[4].clusters)
        self.assertIsNone(b.get_statistics(size_four)[4].median)
        with self.assertRaises(RuntimeError):
            b.get_washout_times(size_four)
        with self.assertRaises(RuntimeError):
            b.get_mean_washout_curves([0, 0.2], filter=size_four)
        with self.assertRaises(RuntimeError):
            b.get_survival_curves(filter=size_four)
        retained = b.get_extinction_observations(size_four, tf.ClusterScope.DETAILED)
        self.assertEqual(set(retained["iteration_id"]), {0, 1, 2})
        self.assertEqual(len(b.get_protein_observations(size_four, tf.ClusterScope.DETAILED)["time"]), 12)

    def test_times_only_filter_and_censoring(self):
        sim = chain([model(), model(0)], [bound(1, 2), bound(2, 2), 0, bound(1, 2)])
        with self.assertRaises(RuntimeError):
            run(sim, config(physical_sampling_times=[0, 100]))
        results = sim.get_cluster_tracking_results()
        cohorts = list(results.get_clusters())
        self.assertEqual([row.censored for row in cohorts], [True, False])
        self.assertTrue(np.isnan(cohorts[0].get_protein_dissociation_times()[1]))
        self.assertIsNone(cohorts[0].get_proteins()[1].dissociation_time)
        self.assertEqual(len(list(results.get_physical_cluster_samples())), 1)
        size_two = tf.ClusterFilter(initial_size=2)
        observation = cohorts[0].observation_duration
        data = results.get_survival_curves([0, observation, observation + 1], size_two)
        np.testing.assert_array_equal(data["groups"][2]["values"][:2], [1, 1])
        self.assertTrue(np.isnan(data["groups"][2]["values"][-1]))
        stats = results.get_statistics(size_two, horizon=observation)[2]
        self.assertIsNone(stats.mean)
        self.assertIsNone(stats.median)
        self.assertEqual(stats.restricted_mean, observation)
        self.assertIsNone(results.get_statistics(size_two, horizon=observation + 1)[2].restricted_mean)

        sim = chain([model()], [bound(), bound(), 0, bound()])
        run(sim, config(cluster_sizes=[2], retention=tf.ClusterRetention.WASHOUT_TIMES_ONLY,
                        record_initial_size_distribution=True, aggregate_times=[0, 1, 100]))
        results = sim.get_cluster_tracking_results()
        self.assertEqual(results.get_initial_size_distribution(), {1: 1, 2: 1})
        self.assertEqual([row.initial_size for row in results.get_clusters()], [2])
        self.assertEqual(list(results.get_clusters(tf.ClusterFilter(initial_size=99))), [])
        with self.assertRaises(RuntimeError):
            results.get_cluster(0, 0).get_proteins()
        with self.assertRaises(RuntimeError):
            results.get_mean_washout_curves([0, 0.2])
        with self.assertRaises(ValueError):
            results.get_survival_curves([2, 1])
        with self.assertRaises(RuntimeError):
            results.get_physical_cluster_samples()
        sim = chain([model()], [0])
        with self.assertRaises(ValueError):
            run(sim, config(cluster_sizes=[0]))

    def test_analytical_independent_dissociation(self):
        size, mu = 5, 1.3
        sim = chain([model(mu, binding=5000)], [0] * size)
        times = np.array([0., 0.25, 0.5, 1., 2., 4.])
        args = dict(cluster_sizes=[size], aggregate_times=times)
        run(sim, config(**args), 4200, 4, 0.01)
        results = sim.get_cluster_tracking_results()
        stats = results.get_statistics()[size]
        n = stats.clusters
        self.assertGreater(n, 4000)
        rows = results.get_extinction_observations()
        expected_mean = sum(1 / (k * mu) for k in range(1, size + 1))
        mean_se = math.sqrt(sum(1 / (k * mu)**2 for k in range(1, size + 1)) / n)
        self.assertLess(abs(stats.mean - expected_mean), 5 * mean_se)
        self.assertLess(abs(rows["first_dissociation_time"].mean() - 1 / (size * mu)), 5 / (size * mu * math.sqrt(n)))
        p = np.exp(-mu * times)
        expected = 1 - (1 - p)**size
        washout = results.get_mean_washout_curves(times)["groups"][size]["values"]
        counts = results.get_mean_washout_curves(times, False)["groups"][size]["values"]
        survival = results.get_survival_curves(times)["groups"][size]["values"]
        self.assertTrue(np.all(np.abs(washout - p) <= 5 * np.sqrt(p * (1 - p) / (n * size)) + 1e-12))
        self.assertTrue(np.all(np.abs(survival - expected) <= 5 * np.sqrt(expected * (1 - expected) / n) + 1e-12))
        np.testing.assert_allclose(counts, washout * size)
        self.assertEqual((washout[0], counts[0], survival[0]), (1, size, 1))
        self.assertTrue(np.all((washout >= 0) & (washout <= 1) & (survival >= 0) & (survival <= 1)))
        self.assertTrue(np.all(np.diff(washout) <= 0) and np.all(survival + 1e-12 >= washout))
        self.assertAlmostEqual(stats.variance, np.var(rows["time"], ddof=1))
        self.assertAlmostEqual(stats.standard_deviation, np.std(rows["time"], ddof=1))

    def test_plots_and_sample_statistics(self):
        sim = chain([model()], [bound(), bound(), 0, bound()])
        run(sim, config(physical_sampling_times=[0, .1, 20], record_initial_size_distribution=True,
                        aggregate_times=[0, 1, 2]))
        results = sim.get_cluster_tracking_results()
        data = physical_cluster_statistics(results)
        self.assertEqual(data["mean_cluster_count"][0], 2)
        self.assertEqual(data["maximum_cluster_size"][0], 2)
        self.assertEqual(data["abundance_by_size"][1][0], 1)
        plot = Visualize_Cluster_Trajectory(results)
        plots = [plot.plot_trajectories, plot.plot_mean_washout, plot.plot_extinction_survival,
                 plot.plot_washout_histogram, plot.plot_initial_size_distribution, plot.plot_mean_extinction_by_size,
                 lambda **kw: plot.plot_specific_composition([0, 1], [0], **kw),
                 lambda **kw: plot.plot_physical_clusters("heatmap", data=data, **kw)]
        for draw in plots:
            fig, ax = draw(title="Test", legend=False)
            self.assertEqual(ax.get_title(), "Test")
            plt.close(fig)

    def test_aggregate_singletons_extinction_and_empty_groups(self):
        sim = chain([model()], [bound()])
        run(sim, config(retention=tf.ClusterRetention.AGGREGATE_ONLY, aggregate_times=[0, 1, 20]))
        results = sim.get_cluster_tracking_results()
        pooled = results.get_mean_washout_curves()["groups"][1]
        survival = results.get_survival_curves()["groups"][1]
        np.testing.assert_array_equal(survival["values"], pooled["values"])
        self.assertEqual(survival["counts"].size, 0)
        with self.assertRaises(RuntimeError):
            results.get_survival_curves([0, 0.25])
        self.assertEqual(results.get_statistics(tf.ClusterFilter(initial_size=2)), {})


if __name__ == "__main__":
    unittest.main()
