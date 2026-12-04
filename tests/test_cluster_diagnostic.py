import contextlib
import io
import re
import unittest

import multitf
import numpy as np


def make_chain(length, initial=None, **protein_params):
    protein = multitf.CoopTF(**protein_params)
    topology = multitf.SingleStrandTopo([protein])
    chain = multitf.MultiTFMarkovChain(length, topology, initial_state=initial)
    chain.set_seed(42)
    return chain


class ClusterDiagnosticTests(unittest.TestCase):
    def test_internal_switch_preserves_wide_molecule_then_dissociation(self):
        options = dict(width=2, bind_ns_rate=0, slide_rate=0, bind_s_rate=0)
        chain = make_chain(4, [0, 2, 0, 0], **options)
        text = io.StringIO()
        with contextlib.redirect_stdout(text):
            result = chain.cluster_washout_test(0)
        output = text.getvalue()
        self.assertTrue(result["validation_passed"])
        self.assertEqual(result["termination_reason"], "complete")
        self.assertEqual(result["event_count"], 2)
        self.assertEqual(output.count("Tracking invariants: PASS"), 3)
        self.assertEqual(output.count("=== EVENT "), 2)
        self.assertIn("=== WASHOUT START ===", output)
        self.assertRegex(output, r"Binding states:\n\s+\.\s+S\s+\+\s+\.")
        self.assertIn("Edit: UNBIND_S", output)
        self.assertIn("Edit: UNBIND_NS", output)
        self.assertEqual(output.count("Molecule ID: 0"), 2)
        self.assertEqual(result["initial_cluster_size_distribution"], {1: 1})
        group = result["initial_physical_clusters"][0]
        self.assertEqual((group["left"], group["right"], group["size"]), (1, 2, 1))
        self.assertEqual(group["molecules"][0]["width"], 2)
        self.assertEqual(group["specific_count"], 1)
        self.assertEqual(result["clusters"][0]["washout_time"], result["molecules"][0]["dissociation_time"])
        self.assertEqual(result["clusters"][0]["dissociation_times"], result["completed_washout_times"])
        self.assertFalse(result["clusters"][0]["censored"])
        self.assertEqual(result["molecules"][0]["initial_head"], 1)
        self.assertEqual(result["molecules"][0]["initial_width"], 2)
        self.assertGreater(result["validation_checks"], 2)
        self.assertEqual(result["failed_checks"], 0)

        truncated = make_chain(4, [0, 2, 0, 0], **options)
        text = io.StringIO()
        with contextlib.redirect_stdout(text):
            result = truncated.cluster_washout_test(0, max_events=1, verbose=False)
        self.assertEqual(text.getvalue(), "")
        self.assertEqual(result["termination_reason"], "max_events")
        self.assertEqual(result["event_count"], 1)
        self.assertEqual(result["molecules"][0]["current_binding_state"], multitf.StateType.BOUND_NS)
        self.assertEqual(result["molecules"][0]["current_head"], 1)
        self.assertIsNone(result["molecules"][0]["dissociation_time"])
        self.assertIsNone(result["clusters"][0]["washout_time"])
        self.assertTrue(result["clusters"][0]["censored"])
        self.assertEqual(result["censored_cluster_count"], 1)
        self.assertEqual(result["completed_cluster_count"], 0)

    def test_initial_size_selection_and_empty_chain(self):
        initial = [1, 1, 0, 1, 0]
        for selection, expected in [
            ({"cluster_sizes": 1}, [1]),
            ({"cluster_sizes": [1, 2]}, [0, 1]),
            ({"min_cluster_size": 2, "max_cluster_size": 2}, [0]),
            ({"min_cluster_size": 5}, []),
        ]:
            chain = make_chain(5, initial, w=1)
            result = chain.cluster_washout_test(0, max_events=0, verbose=False, **selection)
            self.assertEqual(result["observation_duration"], 0)
            self.assertEqual(result["event_count"], 0)
            self.assertEqual(result["initial_bound_proteins"], 3)
            self.assertEqual(result["initial_cluster_size_distribution"], {1: 1, 2: 1})
            self.assertEqual([row["initial_cluster_id"] for row in result["clusters"]], expected)
            self.assertEqual(result["censored_cluster_count"], len(expected))
        empty = make_chain(4).cluster_washout_test(0, max_events=0, verbose=False)
        self.assertEqual(empty["event_count"], 0)
        self.assertEqual(empty["termination_reason"], "complete")
        self.assertEqual(empty["initial_cluster_count"], 0)
        stalled = make_chain(1, [1], bind_s_rate=0, unbind_ns_rate=0)
        stalled_result = stalled.cluster_washout_test(0, verbose=False)
        self.assertEqual(stalled_result["termination_reason"], "no_enabled_events")
        self.assertEqual(stalled_result["censored_cluster_count"], 1)
        self.assertIsNone(stalled_result["clusters"][0]["washout_time"])

    def test_invalid_arguments(self):
        chain = make_chain(5)
        for options in ({"max_events": -1}, {"cluster_sizes": [2, 2]}, {"cluster_sizes": []},
                        {"cluster_sizes": [0]}, {"min_cluster_size": 3, "max_cluster_size": 2},
                        {"cluster_sizes": [1], "max_cluster_size": 2}):
            with self.assertRaises(ValueError):
                chain.cluster_washout_test(0, verbose=False, **options)
        with self.assertRaises(ValueError):
            chain.cluster_washout_test(float("nan"), verbose=False)

    def test_fixed_seed_matches_production_washout_event_sequence(self):
        settings = dict(bind_ns_rate=0.35, bind_s_rate=0.25, unbind_s_rate=0.6,
                        slide_rate=1.3, w=2, width=2)
        production = make_chain(16, **settings)
        diagnostic = make_chain(16, **settings)
        durations = production.run_off_binding_test(8, 1)
        marker = production.get_occupancy_markers()
        first = int(marker["event_count"][0])
        events = production.get_events()
        expected = [(multitf.edit_type_name(int(edit)), int(head))
                    for edit, head in zip(events["edit"][first:], events["index"][first:])]
        capture = io.StringIO()
        with contextlib.redirect_stdout(capture):
            actual = diagnostic.cluster_washout_test(8)
        seen = [(edit, int(head)) for edit, head in
                re.findall(r"Edit: ([A-Z_]+)\([^\n]+\)\nPosition: (\d+)", capture.getvalue())]
        self.assertGreater(len(expected), 1)
        self.assertEqual(seen, expected)
        self.assertEqual(actual["washout_start_time"], marker["time"][0])
        self.assertEqual(actual["observation_duration"], durations[0])
        self.assertEqual(actual["event_count"], len(expected))
        self.assertEqual(actual["initial_bound_proteins"], marker["occupancy"][0])
        self.assertEqual(actual["remaining_bound_proteins"], 0)
        np.testing.assert_array_equal(production.get_current_state(), diagnostic.get_current_state())
        for cluster in actual["clusters"]:
            self.assertEqual(cluster["washout_time"], max(cluster["dissociation_times"]))
        # A subsequent run samples the same RNG stream as well.
        for chain in (production, diagnostic):
            chain.run_simulation(1)
        for column, values in production.get_events().items():
            np.testing.assert_array_equal(values, diagnostic.get_events()[column])


if __name__ == "__main__":
    unittest.main()
