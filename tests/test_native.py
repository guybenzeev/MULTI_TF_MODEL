import csv
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import multitf

from Multi_Trajectory import Multi_Trajectory
from Visualize_Multi_Trajectory import Visualize_Multi_Trajectory


def make_chain(length=16, proteins=None, **kwargs):
    if proteins is None:
        proteins = [multitf.CoopTF(bind_ns_rate=0.7, slide_rate=0.8)]
    return multitf.MultiTFMarkovChain(length, multitf.SingleStrandTopo(proteins), **kwargs)


class NativeTests(unittest.TestCase):
    def test_csv_and_legacy_computations(self):
        chain = make_chain(proteins=[
            multitf.CoopTF(width=2, bind_ns_rate=0.13, slide_rate=1.0, bind_s_rate=0.45),
            multitf.CoopTF(width=1, bind_ns_rate=0.08, slide_rate=1.0, bind_s_rate=0.35),
        ])
        chain.set_seed(42)
        chain.run_simulation(80.0)
        analysis = multitf.TrajectoryAnalysis(chain)
        events = chain.get_events()
        self.assertGreater(chain.get_num_events(), 50)
        self.assertEqual(chain.get_num_sides(), 1)
        np.testing.assert_array_equal(chain.get_protein_widths(), [2, 1])
        np.testing.assert_array_equal(chain.get_event_times(), events["time"])
        np.testing.assert_array_equal(chain.get_event_indices(), events["index"])
        np.testing.assert_array_equal(chain.get_edit_types(), events["edit"])
        np.testing.assert_array_equal(chain.get_event_proteins(), events["protein"])
        np.testing.assert_array_equal(chain.get_event_sides(), events["side"])
        self.assertLess(chain.get_current_time(), chain.get_runtime())
        np.testing.assert_array_equal(analysis.get_state_at(80), chain.get_current_state())
        np.testing.assert_array_equal(
            analysis.get_state_at(80, True), chain.get_current_state(expand_widths=True)
        )
        with tempfile.TemporaryDirectory() as tmp:
            event_path = str(Path(tmp) / "events.csv")
            occupancy_path = str(Path(tmp) / "occupancy.csv")
            chain.write_to_csv(event_path)
            chain.export_occupancy(occupancy_path)
            with Multi_Trajectory(event_path) as trajectory:
                legacy = Visualize_Multi_Trajectory(trajectory)
                np.testing.assert_allclose(events["time"], [float(row[0]) for row in trajectory.lines],
                                           rtol=0, atol=5.1e-11)
                self.assertEqual([multitf.edit_type_name(x) for x in events["edit"]],
                                 [row[2] for row in trajectory.lines])
                for column, position in (("index", 1), ("protein", 3), ("side", 4)):
                    np.testing.assert_array_equal(events[column], [int(row[position]) for row in trajectory.lines])

                old_edges, old_matrix = legacy.get_state_matrix(17.1, 24.3, [2, 1])
                new_edges, new_matrix = analysis.get_state_matrix(17.1, 24.3)
                np.testing.assert_allclose(new_edges, old_edges, rtol=0, atol=5.1e-11)
                np.testing.assert_array_equal(new_matrix, old_matrix)
                self.assertEqual(new_matrix.dtype, np.uint8)
                target = np.zeros(chain.get_length(), dtype=np.int32)
                for state in (0, 1, 3):
                    np.testing.assert_allclose(analysis.get_holding_times(state), legacy.get_holding_times(state),
                                               rtol=0, atol=1.1e-10)
                np.testing.assert_allclose(analysis.get_holding_times_for_exact_state(target),
                                           legacy.get_holding_times_for_exact_state(target), atol=1.1e-10)
                np.testing.assert_allclose(analysis.get_stationary_prob(target, 17.1),
                                           legacy.get_stationary_prob(target, 17.1), atol=1e-10)
                durations, records = analysis.sample_binding_episodes(0.71)
                _, legacy_records = legacy.sample_binding_episodes(0.71)
                self.assertGreater(len(durations), 0)
                legacy_records.sort(key=lambda row: (row["switch_time"], row["index"]))
                for name in records.dtype.names:
                    np.testing.assert_allclose(records[name], [row[name] for row in legacy_records],
                                               rtol=0, atol=1.1e-10)
                self.assertTrue(np.any(events["edit"] == int(multitf.EditType.BIND_S)))
                self.assertTrue(np.any(events["edit"] == int(multitf.EditType.SLIDE_LEFT)))

            with open(occupancy_path, newline="") as file:
                rows = list(csv.reader(file))[1:]
            times, counts = analysis.get_occupancy()
            np.testing.assert_array_equal(counts, [int(row[1]) for row in rows])
            np.testing.assert_allclose(times, [float(row[0]) for row in rows], rtol=0, atol=1e-15)
            np.testing.assert_array_equal(chain.get_occupancy()["occupancy"], counts)

        i = len(events["time"]) // 2
        start, end = events["time"][i:i + 2]
        edges, state = analysis.get_state_matrix(start, end, expand_widths=False)
        np.testing.assert_array_equal(edges, [start, end])
        np.testing.assert_array_equal(state[:, 0], analysis.get_state_at(start))
        self.assertTrue(set(events["edit"]).issuperset({int(multitf.EditType.BIND_NS), int(multitf.EditType.UNBIND_NS)}))

        native = Visualize_Multi_Trajectory(analysis)
        fig, _ = native.visualize_blockwise_fast(time_range=(17.1, 24.3), filename=None, show=False)
        fig.canvas.draw()
        fig, _ = native.plot_occupancy(show=False)
        fig.canvas.draw()
        plt.close("all")

    def test_zero_runtime_absorbing_and_initial_footprints(self):
        proteins = [multitf.CoopTF(width=2, bind_ns_rate=0, unbind_ns_rate=0,
                                   bind_s_rate=0, unbind_s_rate=0, slide_rate=0)]
        chain = make_chain(5, proteins, initial_state=[0, 1, 0, 0, 0])
        self.assertEqual(chain.get_occupancy()["occupancy"].tolist(), [1])
        chain.run_simulation(0)
        analysis = multitf.TrajectoryAnalysis(chain)
        self.assertEqual(analysis.get_state_matrix()[1].shape, (5, 0))
        self.assertEqual(analysis.get_holding_times(1).size, 0)
        chain.run_simulation(25)
        self.assertEqual(chain.get_current_time(), 0)
        analysis = multitf.TrajectoryAnalysis(chain)
        np.testing.assert_array_equal(analysis.get_initial_state(True), [0, 1, 1, 0, 0])
        np.testing.assert_array_equal(analysis.get_holding_times(1), [25])
        np.testing.assert_array_equal(analysis.get_holding_times_for_exact_state([0, 1, 0, 0, 0]), [25])
        self.assertEqual(analysis.get_stationary_prob([0, 1, 0, 0, 0], 10), (1, 0))
        self.assertEqual(analysis.sample_binding_episodes(0.0001)[0].size, 0)
        for initial in ([0, 0, 0, 0, 1], [0, 1, 1, 0, 0], [0, 9, 0, 0, 0]):
            with self.assertRaises(ValueError):
                make_chain(5, proteins, initial_state=initial)
        with self.assertRaises(ValueError):
            analysis.get_stationary_prob([0] * 5, 25)
        with self.assertRaises(ValueError):
            analysis.get_state_matrix(0, 26)

    def test_censoring_and_boundary_exclusion(self):
        chain = make_chain(1, [multitf.CoopTF(bind_ns_rate=20, unbind_ns_rate=0, bind_s_rate=0)])
        chain.set_seed(7)
        chain.run_simulation(10)
        analysis = multitf.TrajectoryAnalysis(chain)
        self.assertEqual(chain.get_num_events(), 1)
        self.assertEqual(analysis.get_holding_times(1).size, 0)
        np.testing.assert_allclose(analysis.get_holding_times(1, False), [10 - chain.get_current_time()])
        self.assertEqual(analysis.sample_binding_episodes(0.05)[0].size, 0)
        binding_time = chain.get_current_time()
        burn_in = binding_time / 2
        np.testing.assert_allclose(analysis.get_stationary_prob([1], burn_in),
                                   [(10 - binding_time) / (10 - burn_in),
                                    (binding_time - burn_in) / (10 - burn_in)])

        initial = make_chain(1, [multitf.CoopTF(bind_ns_rate=0, unbind_ns_rate=2, bind_s_rate=0)],
                             initial_state=[1])
        initial.set_seed(7)
        initial.run_simulation(10)
        self.assertEqual(initial.get_num_events(), 1)
        self.assertEqual(multitf.TrajectoryAnalysis(initial).sample_binding_episodes(0.0001)[0].size, 0)

    def test_off_binding_and_snapshot(self):
        chain = make_chain(10)
        chain.set_seed(17)
        chain.parallel_off_binding_test(2, 13, 4)
        self.assertTrue(chain.is_off_binding_run())
        self.assertEqual(chain.get_on_binding_time(), 2)
        analysis = multitf.TrajectoryAnalysis(chain)
        markers = chain.get_occupancy_markers()
        self.assertEqual(markers["phase"], ["binding_off", "empty"] * 13)
        np.testing.assert_array_equal(markers["occupancy"][1::2], 0)
        self.assertEqual(chain.get_runtime(), markers["time"][-1])
        self.assertEqual(chain.get_current_time(), chain.get_runtime())
        expected = markers["time"][1::2] - markers["time"][::2]
        np.testing.assert_allclose(analysis.get_off_binding_empty_times(), expected, rtol=0, atol=1e-13)
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "off.csv")
            chain.export_occupancy(path)
            legacy = Visualize_Multi_Trajectory.from_occupancy_csv(path)
            np.testing.assert_allclose(legacy.off_binding_empty_times(), expected, atol=1e-13)
            native = Visualize_Multi_Trajectory(analysis)
            for iteration in (0, 5, 12):
                fig, ax = native.plot_occupancy(iteration=iteration, show=False)
                legacy_times, legacy_fraction = legacy._legacy_occupancy_fraction(0, iteration)
                np.testing.assert_array_equal(ax.lines[0].get_xdata(), legacy_times)
                np.testing.assert_array_equal(ax.lines[0].get_ydata(), legacy_fraction)
                plt.close(fig)
            np.testing.assert_allclose(native.plot_off_binding_empty_times(filename=None, show=False),
                                       expected, rtol=0, atol=1e-13)
            plt.close("all")

        old_times = chain.get_event_times()
        old_matrix = analysis.get_state_matrix(0, 0.5)[1]
        chain.reset_trajectory()
        self.assertEqual(chain.get_runtime(), 0)
        self.assertEqual(chain.get_num_events(), 0)
        self.assertIsNone(chain.get_on_binding_time())
        chain.run_off_binding_test(0, 3)
        np.testing.assert_array_equal(multitf.TrajectoryAnalysis(chain).get_off_binding_empty_times(), [0, 0, 0])
        del chain
        self.assertGreater(old_times.size, 0)
        np.testing.assert_array_equal(old_matrix, analysis.get_state_matrix(0, 0.5)[1])

    def test_washout_recording_modes(self):
        for parallel in (False, True):
            with self.subTest(parallel=parallel):
                chain = make_chain(8)
                run = chain.parallel_off_binding_test if parallel else chain.run_off_binding_test
                thread_args = {"num_threads": 3} if parallel else {}

                def simulate(**recording):
                    chain.set_seed(91)
                    return run(2.5, 14, **thread_args, **recording)

                full = simulate()
                self.assertFalse(full.flags.writeable)
                with self.assertRaises(ValueError):
                    full.setflags(write=True)
                self.assertEqual(chain.get_num_simulated_iterations(), 14)
                self.assertEqual(chain.get_num_full_trajectories(), 14)
                self.assertTrue(np.all(np.isfinite(full) & (full >= 0)))
                baseline = chain.get_events()
                baseline_runtime = chain.get_runtime()
                full_analysis = multitf.TrajectoryAnalysis(chain)
                # Prefix spans multiple workers under a three-thread OpenMP team.
                prefix = 7
                mixed = simulate(num_full_trajectories=prefix)
                np.testing.assert_array_equal(mixed, full)
                self.assertEqual(chain.get_runtime(), baseline_runtime)
                self.assertEqual(chain.get_num_full_trajectories(), prefix)
                analysis = multitf.TrajectoryAnalysis(chain)
                self.assertEqual(analysis.get_num_simulated_iterations(), 14)
                self.assertEqual(analysis.get_num_full_trajectories(), prefix)
                count = chain.get_num_events()
                self.assertLess(count, len(baseline["time"]))
                for field, values in chain.get_events().items():
                    np.testing.assert_array_equal(values, baseline[field][:count])
                self.assertTrue(np.shares_memory(mixed, analysis.get_off_binding_empty_times()))
                self.assertTrue(np.shares_memory(mixed, chain.get_washout_durations()))
                self.assertEqual(len(analysis.get_occupancy_markers()["phase"]), prefix * 2)
                for iteration in (0, prefix - 1):
                    for a, b in zip(analysis.get_occupancy(iteration), full_analysis.get_occupancy(iteration)):
                        np.testing.assert_array_equal(a, b)
                with self.assertRaisesRegex(RuntimeError, "iteration was not recorded"):
                    analysis.get_occupancy(prefix)
                with self.assertRaises(IndexError):
                    analysis.get_iteration_time_range(14)
                with self.assertRaisesRegex(ValueError, "outside the fully recorded"):
                    analysis.get_state_at(analysis.get_runtime())
                with self.assertRaisesRegex(RuntimeError, "all iterations"):
                    analysis.sample_binding_episodes(1)
                fig, ax = Visualize_Multi_Trajectory(analysis).plot_occupancy(show=False)
                self.assertEqual(ax.lines[0].get_xdata()[-1], analysis.get_recorded_runtime())
                plt.close(fig)
                fig, _ = Visualize_Multi_Trajectory(analysis).visualize_blockwise_fast(
                    iteration=prefix - 1, show=False, filename=None,
                )
                plt.close(fig)

                for options in ({"num_full_trajectories": 0},
                                {"recording_mode": multitf.RecordingMode.WASHOUT_ONLY}):
                    summary = simulate(**options)
                    np.testing.assert_array_equal(summary, full)
                    self.assertEqual(chain.get_num_events(), 0)
                    self.assertEqual(chain.get_num_full_trajectories(), 0)
                    summary_analysis = multitf.TrajectoryAnalysis(chain)
                    np.testing.assert_array_equal(summary_analysis.get_off_binding_empty_times(), full)
                    for method in (summary_analysis.get_occupancy, summary_analysis.get_state_matrix,
                                   chain.get_events, chain.get_initial_state):
                        with self.assertRaisesRegex(RuntimeError, "No full trajectory"):
                            method()
                    with self.assertRaisesRegex(ValueError, "num_full_trajectories"):
                        simulate(num_full_trajectories=15)
                    np.testing.assert_array_equal(chain.get_washout_durations(), full)
                np.testing.assert_array_equal(
                    simulate(recording_mode=multitf.RecordingMode.WASHOUT_ONLY, num_full_trajectories=14),
                    full,
                )
                for field, values in chain.get_events().items():
                    np.testing.assert_array_equal(values, baseline[field])
                with self.assertRaisesRegex(ValueError, "num_full_trajectories"):
                    simulate(num_full_trajectories=-1)
                self.assertEqual(run(2.5, 0, **thread_args).size, 0)
                chain.reset_trajectory()
                np.testing.assert_array_equal(full_analysis.get_off_binding_empty_times(), full)
                np.testing.assert_array_equal(summary, full)

    def test_summary_preserves_nonempty_first_cycle(self):
        for threads in (None, 3):
            durations = []
            for mode in (multitf.RecordingMode.FULL_TRAJECTORY, multitf.RecordingMode.WASHOUT_ONLY):
                chain = make_chain(3, initial_state=[0, 1, 0])
                chain.set_seed(13)
                if threads is None:
                    result = chain.run_off_binding_test(0, 5, recording_mode=mode)
                else:
                    result = chain.parallel_off_binding_test(0, 5, threads, recording_mode=mode)
                durations.append(result)
                self.assertTrue(np.all(chain.get_current_state() == 0))
            np.testing.assert_array_equal(*durations)
            self.assertGreater(durations[0][0], 0)
            np.testing.assert_array_equal(durations[0][1:], 0)

    def test_configuration_lifetime_and_serial_seed(self):
        for kwargs in ({"w": 0}, {"theta_b": 2}, {"theta_s": float("nan")}, {"width": 0},
                       {"interaction_radius": 1}, {"slide_rate": -1}, {"bind_s_rate": float("inf")}):
            with self.assertRaises(ValueError):
                multitf.CoopTF(**kwargs)
        required = [multitf.CoopTF(bind_s_rate=None)]
        with self.assertRaises(ValueError):
            make_chain(2, required)
        with self.assertRaises(ValueError):
            make_chain(2, required, sequence=[0])
        topology = multitf.SingleStrandTopo([multitf.CoopTF(w=3, theta_b=0.4, theta_s=0.7, width=2)])
        first = multitf.MultiTFMarkovChain(9, topology)
        second = multitf.MultiTFMarkovChain(9, topology)
        del topology
        for chain in (first, second):
            chain.set_seed(101)
            chain.run_simulation(25)
        for name, column in first.get_events().items():
            np.testing.assert_array_equal(column, second.get_events()[name])
        previous_state = first.get_current_state()
        first.run_simulation(0)
        np.testing.assert_array_equal(first.get_initial_state(), previous_state)
        with ThreadPoolExecutor(2) as pool:
            results = [pool.submit(second.run_simulation, time) for time in (1, 2)]
            for result in results:
                result.result()
        self.assertIn(second.get_runtime(), (1, 2))
        with self.assertRaises(ValueError):
            first.run_simulation(-1)

    def test_switch_at_event_observes_post_event(self):
        chain = make_chain(1, [multitf.CoopTF(bind_ns_rate=20, unbind_ns_rate=1,
                                             bind_s_rate=0, slide_rate=0)])
        chain.set_seed(91)
        chain.run_simulation(15)
        times = chain.get_event_times()
        analysis = multitf.TrajectoryAnalysis(chain)
        _, records = analysis.sample_binding_episodes(times[0])
        self.assertEqual(records[0]["switch_time"], times[0])
        self.assertEqual(records[0]["binding_time"], times[0])
        _, records = analysis.sample_binding_episodes(times[1])
        self.assertFalse(np.any(records["switch_time"] == times[1]))
        self.assertFalse(np.any(records["switch_time"] >= analysis.get_runtime()))

    def test_matrix_dtype_covers_all_state_ids(self):
        protein = multitf.CoopTF(bind_ns_rate=0, unbind_s_rate=0)
        chain = make_chain(1, [protein] * 128, initial_state=[256])
        chain.run_simulation(1)
        edges, states = multitf.TrajectoryAnalysis(chain).get_state_matrix()
        np.testing.assert_array_equal(edges, [0, 1])
        np.testing.assert_array_equal(states, [[256]])
        self.assertEqual(states.dtype, np.uint16)

    def test_specific_binding_fallback_and_sequence_override(self):
        protein = multitf.CoopTF(bind_ns_rate=0, unbind_ns_rate=0, bind_s_rate=1000,
                                 unbind_s_rate=0, slide_rate=0)
        fallback = make_chain(1, [protein], initial_state=[1])
        override = make_chain(1, [protein], initial_state=[1], sequence=[0.0])
        for chain in (fallback, override):
            chain.set_seed(42)
            chain.run_simulation(1)
        np.testing.assert_array_equal(fallback.get_edit_types(), [int(multitf.EditType.BIND_S)])
        self.assertEqual(override.get_num_events(), 0)
        label = multitf.encode_state(multitf.StateType.BOUND_S, 3, 2, 2, 3)
        self.assertEqual(multitf.decode_state(label, 2, 3), (multitf.StateType.BOUND_S, 3, 2))


if __name__ == "__main__":
    unittest.main()
