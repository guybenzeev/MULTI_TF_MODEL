"""Compare native and CSV-backed analysis of one recorded trajectory."""

import argparse
import resource
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import multitf
from Multi_Trajectory import Multi_Trajectory
from Visualize_Multi_Trajectory import Visualize_Multi_Trajectory


def timed(label, work):
    start = perf_counter()
    result = work()
    elapsed = perf_counter() - start
    print(f"{label:32} {elapsed:10.6f} s")
    return result, elapsed


def benchmark(length, runtime):
    protein = multitf.CoopTF(bind_ns_rate=0.2)
    topology = multitf.SingleStrandTopo([protein])
    chain = multitf.MultiTFMarkovChain(length, topology)
    chain.set_seed(42)
    timed("C++ simulation (both paths)", lambda: chain.run_simulation(runtime))
    print(f"Events: {chain.get_num_events():,}")
    analysis, _ = timed("Native snapshot", lambda: multitf.TrajectoryAnalysis(chain))
    events, _ = timed("Copy event columns to NumPy", chain.get_events)
    print(f"NumPy event columns: {sum(column.nbytes for column in events.values()):,} bytes")
    del events

    window = (runtime * 0.6, runtime * 0.625)
    target = analysis.get_state_at(runtime * 0.2)
    with TemporaryDirectory() as temp:
        path = Path(temp) / "trajectory.csv"
        timed("C++ event CSV writing", lambda: chain.write_to_csv(str(path)))
        trajectory, _ = timed("Python CSV loading", lambda: Multi_Trajectory(str(path)))
        print(f"Event CSV: {path.stat().st_size:,} bytes")
        with trajectory:
            legacy = Visualize_Multi_Trajectory(trajectory)
            computations = (
                ("State matrix", lambda: legacy.get_state_matrix(*window),
                 lambda: analysis.get_state_matrix(*window)),
                ("Stationary probability", lambda: legacy.get_stationary_prob(target, runtime * 0.1),
                 lambda: analysis.get_stationary_prob(target, runtime * 0.1)),
                ("Holding times", lambda: legacy.get_holding_times(0),
                 lambda: analysis.get_holding_times(0)),
                ("Binding episodes", lambda: legacy.sample_binding_episodes(3.1),
                 lambda: analysis.sample_binding_episodes(3.1)),
            )
            for label, old_job, new_job in computations:
                old, old_time = timed(f"{label} / CSV Python", old_job)
                new, new_time = timed(f"{label} / native C++", new_job)
                print(f"  speedup: {old_time / new_time:.2f}x")
                if label == "State matrix":
                    print(f"  matrix buffers: {old[1].nbytes:,} B CSV Python, {new[1].nbytes:,} B native")
                del old, new

    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        peak *= 1024
    print(f"Process peak RSS, both paths combined: {peak / 1024**2:.1f} MiB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, default=128)
    parser.add_argument("--runtime", type=float, default=800)
    args = parser.parse_args()
    if args.length <= 0 or not 0 < args.runtime < float("inf"):
        parser.error("length and runtime must be finite and positive")
    benchmark(args.length, args.runtime)
