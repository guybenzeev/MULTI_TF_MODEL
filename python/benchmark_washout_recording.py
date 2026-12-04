"""Measure washout recording modes in fresh processes with the same seed."""

import argparse
import hashlib
import json
import resource
import subprocess
import sys
from pathlib import Path
from time import perf_counter


def run_case(args):
    import multitf

    topology = multitf.SingleStrandTopo([multitf.CoopTF(bind_ns_rate=0.2)])
    chain = multitf.MultiTFMarkovChain(args.length, topology)
    chain.set_seed(42)
    options = {"num_full_trajectories": args.full}
    start = perf_counter()
    if args.executor == "serial":
        durations = chain.run_off_binding_test(args.on_binding_time, args.iterations, **options)
    else:
        durations = chain.parallel_off_binding_test(
            args.on_binding_time, args.iterations, args.threads, **options
        )
    elapsed = perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        peak *= 1024
    result = {
        "seconds": elapsed,
        "peak_mib": peak / 1024**2,
        "events": chain.get_num_events(),
        "digest": hashlib.sha256(durations).hexdigest(),
    }
    print("RESULT " + json.dumps(result), flush=True)


def benchmark(args):
    print(f"Length {args.length}, on-binding time {args.on_binding_time:g}, "
          f"{args.iterations} cycles, seed 42, {args.threads} OpenMP threads")
    print(f"{'Executor':10} {'Full cycles':>12} {'Events stored':>15} {'Seconds':>10} {'Peak MiB':>10}")
    for executor in ("serial", "parallel"):
        expected = None
        for full in sorted({0, min(5, args.iterations), args.iterations}):
            output = subprocess.check_output([
                sys.executable, str(Path(__file__).resolve()),
                "--executor", executor, "--full", str(full),
                "--length", str(args.length), "--iterations", str(args.iterations),
                "--on-binding-time", str(args.on_binding_time), "--threads", str(args.threads),
            ], text=True)
            payload = next(line[len("RESULT "):] for line in output.splitlines() if line.startswith("RESULT "))
            result = json.loads(payload)
            if expected is None:
                expected = result["digest"]
            elif expected != result["digest"]:
                raise RuntimeError(f"{executor} durations changed with the recording configuration")
            print(f"{executor:10} {full:12,d} {result['events']:15,d} "
                  f"{result['seconds']:10.3f} {result['peak_mib']:10.1f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, default=128)
    parser.add_argument("--iterations", type=int, default=400)
    parser.add_argument("--on-binding-time", type=float, default=200.0)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--executor", choices=("serial", "parallel"), help=argparse.SUPPRESS)
    parser.add_argument("--full", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.executor:
        run_case(args)
    else:
        benchmark(args)
