#!/usr/bin/env python3
"""Measure snapshot retrieval and pooled grid analysis in isolated processes."""

import argparse
import json
import resource
import subprocess
import sys
import time
import tracemalloc


def peak_mib():
    scale = 1024**2 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale


def measure(iterations):
    import multitf as tf

    topology = tf.SingleStrandTopo([tf.CoopTF(bind_ns_rate=.2, bind_s_rate=.05, w=1.6)])
    sim = tf.MultiTFMarkovChain(256, topology)
    sim.set_seed(42)
    config = tf.ClusterTrackingConfig(enabled=True, retention=tf.ClusterRetention.AGGREGATE_ONLY,
                                     aggregate_times=[0, 1, 3, 6, 10])
    sim.parallel_off_binding_test(12, iterations, 4, tf.RecordingMode.WASHOUT_ONLY, cluster_tracking=config)
    before = peak_mib()
    tracemalloc.start()
    start = time.perf_counter()
    results = sim.get_cluster_tracking_results()
    stats = results.get_statistics()
    curves = results.get_mean_washout_curves()
    elapsed = time.perf_counter() - start
    _, python_peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert results.observed_iterations == iterations
    assert set(stats) == set(curves["groups"])
    try:
        list(results.get_clusters())
    except RuntimeError:
        pass
    else:
        raise AssertionError("Aggregate-only results exposed individual records.")
    print(json.dumps(dict(iterations=iterations, events=sim.get_num_applied_events(),
                          pooled_sizes=len(stats), rss_before_analysis_mib=before,
                          rss_after_analysis_mib=peak_mib(), traced_analysis_bytes=python_peak,
                          analysis_ms=elapsed * 1000)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--iterations", type=int, nargs="+", default=[100, 10000])
    parser.add_argument("--worker", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        measure(args.worker)
    else:
        for count in args.iterations:
            subprocess.run([sys.executable, __file__, "--worker", str(count)], check=True)
