"""Inspect an actual washout on a small chain and repeat with size selection."""

import multitf


def make_chain():
    length = 12
    protein = multitf.CoopTF(
        bind_ns_rate=0.35,
        bind_s_rate=0.2,
        unbind_s_rate=0.6,
        slide_rate=1.3,
        w=2.0,
        width=2,
    )
    topology = multitf.SingleStrandTopo([protein])
    chain = multitf.MultiTFMarkovChain(length, topology)
    chain.set_seed(43)
    return chain


if __name__ == "__main__":
    result = make_chain().cluster_washout_test(on_binding_time=8, max_events=25)
    print("Cluster sizes at shutdown", result["initial_cluster_size_distribution"])
    print("Observed cluster washout times", result["completed_washout_times"])

    selected = make_chain().cluster_washout_test(
        on_binding_time=8, max_events=25, cluster_sizes=[2, 3, 5], verbose=False
    )
    print("Selected initial clusters", selected["selected_cluster_count"])
    print("Selected observed washout times", selected["completed_washout_times"])
