#!/usr/bin/env python3
"""Run and summarize separate-process cluster washout benchmarks."""

import argparse
import os
from pathlib import Path
import statistics
import subprocess


ROOT = Path(__file__).resolve().parent.parent
MODES = ("off", "detailed", "times", "aggregate", "prefix", "prefix100")


def measure(executable, case, repeats, initial_size=0):
    mode, threads, length, iterations, slide = case
    command = [str(executable), mode, str(threads)]
    arguments = [str(length), str(iterations), str(slide), "0" if initial_size else "12", str(initial_size)]
    env = {**os.environ, "OMP_DYNAMIC": "FALSE"}

    def run(instrumentation):
        line = subprocess.check_output([*command, instrumentation, *arguments], env=env, text=True)
        return {key: float(value) for key, value in (field.split("=") for field in line.split()[1:])}

    plain = [run("plain") for _ in range(repeats)]
    instrumented = run("timing") if mode != "off" else plain[0]
    for metric in ("events", "scans", "retained_molecules", "retained_clusters", "actual_threads"):
        if any(row[metric] != instrumented[metric] for row in plain):
            raise RuntimeError(f"Reproducibility mismatch for {metric} in {case}")
    return {**instrumented, **{
        metric: statistics.median(row[metric] for row in plain)
        for metric in ("seconds", "peak_MiB")
    }}


def show(case, result, baseline):
    mode, requested, length, iterations, slide = case
    memory = result["peak_MiB"]
    delta = f"{memory - baseline['peak_MiB']:+.2f}" if memory else "n/a"
    peak = f"{memory:.2f}" if memory else "n/a"
    print(f"{mode:>9} {length:>5} {iterations:>6} {requested:>3}/{int(result['actual_threads']):<3} "
          f"{slide:>5g} {result['seconds']:>8.4f} {peak:>8} {delta:>8} "
          f"{int(result['events']):>9} {int(result['local_edits']):>8} "
          f"{int(result['initial_scans']):>6} {int(result['scans'] - result['initial_scans']):>6} "
          f"{result['scan_cpu_seconds'] * 1000:>8.2f} {result['local_cpu_seconds'] * 1000:>8.2f} "
          f"{int(result['retained_clusters']):>8} {int(result['retained_molecules']):>8} "
          f"{int(result['grid_entries']):>6} {int(result['detailed_iterations']):>5} "
          f"{int(result['duration_bytes']):>8}", flush=True)


def check_scaling(rows):
    series = {}
    for (mode, threads, length, iterations, slide), row in rows.items():
        if mode in {"aggregate", "prefix", "prefix100"}:
            series.setdefault((mode, threads, length, slide), []).append((iterations, row))
    for (mode, _, length, _), values in series.items():
        limit = {"aggregate": 0, "prefix": 5, "prefix100": 100}[mode]
        for count, result in values:
            if result["detailed_iterations"] != min(limit, count):
                raise RuntimeError(f"Invalid prefix retention count for {mode}")
            if not 0 <= result["retained_clusters"] <= result["retained_molecules"] <= min(limit, count) * length:
                raise RuntimeError(f"Unexpected record growth for {mode}")
            if result["grid_entries"] > 2 * 5 * length or result["initial_scans"] != count:
                raise RuntimeError(f"Unexpected grid size or detection count for {mode}")
        if len(values) > 1:
            first = min(values)[1]
            for _, later in values:
                for key in ("retained_clusters", "retained_molecules"):
                    if later[key] != first[key] and mode == "aggregate":
                        raise RuntimeError(f"Aggregate-only retained an individual {key} record")
    print("PASS: aggregate and prefix modes retained only the configured records and grid counters")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", default=os.environ.get("BUILD_DIR", "build"))
    parser.add_argument("--cxx", default=os.environ.get("CXX"))
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--stress", action="store_true", help="run the full representative matrix")
    parser.add_argument("--lengths", type=int, nargs="+")
    parser.add_argument("--iterations", type=int, nargs="+")
    parser.add_argument("--threads", type=int, nargs="+", help="use zero for the serial entry point")
    parser.add_argument("--modes", nargs="+", choices=(*MODES, "sampled"))
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    if any(value < 1 for value in (*(args.lengths or []), *(args.iterations or []))):
        parser.error("--lengths and --iterations must be positive")
    if any(value < 0 for value in (args.threads or [])):
        parser.error("--threads must be nonnegative")
    build = Path(args.build_dir)
    if not build.is_absolute():
        build = ROOT / build
    binary = build / "benchmark-cluster-washout"
    make = ["make", f"BUILD_DIR={build}"]
    if args.cxx:
        make.append(f"CXX={args.cxx}")
    subprocess.run([*make, str(binary)], cwd=ROOT, check=True)
    if args.stress or any((args.lengths, args.iterations, args.threads, args.modes)):
        cases = [(mode, threads, length, iterations, 2)
                 for length in args.lengths or (256, 1000)
                 for iterations in args.iterations or ((100, 1000, 10000) if args.stress else (100,))
                 for threads in args.threads or ((1, 4, 11) if args.stress else (4,))
                 for mode in args.modes or MODES]
    else:
        cases = [(mode, 4, 256, n, 2) for n in (100, 1000) for mode in MODES]
        cases += [(mode, 4, 1000, 100, 2) for mode in ("off", "aggregate")]
        cases += [(mode, t, 256, 1000, 2) for t in (0, 1, 11) for mode in ("off", "aggregate")]

    print("Runtime is the median of fresh-process runs. RSS is the median of process peaks (MiB).")
    print("Scan and tracker times sum elapsed intervals across workers in a separate instrumented run.")
    print("     Mode   DNA Cycles Req/Act Slide      Sec  RSS MiB    Delta    Events   OffEdits   Init Sample   ScanMs  TrackMs Clusters Molecules   Grid  Full WashBytes")
    rows = {}
    for case in sorted(set(cases), key=lambda row: (row[2], row[3], row[1], MODES.index(row[0]) if row[0] in MODES else len(MODES))):
        baseline_case = ("off", *case[1:])
        if baseline_case not in rows:
            rows[baseline_case] = measure(binary, baseline_case, args.repeats)
        if case not in rows:
            rows[case] = measure(binary, case, args.repeats)
        show(case, rows[case], rows[baseline_case])
    check_scaling(rows)

    print("\nEvent scaling: same 10-molecule initial cluster, binding disabled")
    low, high = [measure(binary, ("detailed", 0, 256, 1, slide), args.repeats, initial_size=10)
                 for slide in (0, 128)]
    for slide, result in zip((0, 128), (low, high)):
        print(f"slide={slide}: events={result['events']:.0f}, clusters={result['retained_clusters']:.0f}, "
              f"molecules={result['retained_molecules']:.0f}, scans={result['scans']:.0f}, "
              f"median seconds={result['seconds']:.4f}, peak RSS MiB={result['peak_MiB']:.2f}")
    if high["events"] <= low["events"] * 10 or any(
        result["retained_molecules"] != 10 or result["retained_clusters"] != 1 or result["scans"] != 1
        for result in (low, high)
    ):
        raise RuntimeError("Sliding event scaling changed retained cluster data dimensions")
    print("PASS: retained record counts stayed constant with increased sliding")

    for mode in ("off", "aggregate"):
        serial = rows.get((mode, 0, 256, 1000, 2))
        if serial:
            for threads in (1, 4, 11):
                parallel = rows.get((mode, threads, 256, 1000, 2))
                if parallel:
                    print(f"{mode} at {int(parallel['actual_threads'])} workers: "
                          f"{serial['seconds'] / parallel['seconds']:.2f}x serial throughput, "
                          f"{parallel['peak_MiB'] - serial['peak_MiB']:+.2f} MiB versus serial")


if __name__ == "__main__":
    main()
