# Multi-TF Model

Multi-TF Model simulates multiple protein types binding to, unbinding from, and
sliding along a DNA strand. The C++ simulator uses a Gillespie-style
continuous-time Markov chain. Local rate recalculation and a Fenwick tree keep
event selection efficient as the strand grows.

The repository also contains Python utilities for reconstructing trajectories
from the simulator's CSV output and creating state and holding-time plots.

## Requirements

- A C++17 compiler with OpenMP support
- Doxygen (optional, for API documentation)
- Python 3 with NumPy and Matplotlib (optional, for visualization)

## Build

From the repository root:

```sh
make CXX=g++
```

On macOS, use Homebrew GCC (replace the suffix with the installed version):

```sh
brew install gcc
make CXX=g++-14
```

Apple Clang can also build with Homebrew's `libomp`:

```sh
brew install libomp
libomp_prefix="$(brew --prefix libomp)"
make CXX=clang++ OPENMP_CXXFLAGS="-Xpreprocessor -fopenmp -I${libomp_prefix}/include" \
  OPENMP_LDLIBS="-L${libomp_prefix}/lib -lomp -Wl,-rpath,${libomp_prefix}/lib"
```

Use the same compiler and OpenMP flags with `make test` or `make benchmark`.
The benchmark compares sequential execution with OpenMP using 1, 2, 4, and 8
threads.

`MultiTFMarkovChain::parallelOffBindingTest(onBindingTime, iterations, numThreads)`
runs independent off-binding cycles on deep copies of the topology and its
proteins. Implement `clone()` for custom topology or protein models used in
parallel runs. Each clone must own its mutable state. Workers receive
contiguous blocks of logical iterations. A nonempty first cycle is always
simulated first. Fully recorded trajectories use the existing CSV methods.

## Run

```sh
./build/multitf-model [length] [on_binding_time] [output.csv] [num_threads]
```

For example:

```sh
./build/multitf-model 10 5 data/occupancy.csv 4
```

Arguments are optional and positional:

1. `length` is the number of sites in the strand.
2. `on_binding_time` is the time with new binding enabled in each cycle.
3. `output.csv` is the occupancy CSV output path.
4. `num_threads` is the requested OpenMP thread count (default 4).

The executable runs 1,000 off-binding cycles with a single-sided `CoopTF` model.
The occupancy CSV includes the strand length, binding-on interval, and cycle
markers.

## API documentation

The public headers in `include/` use Doxygen conventions. Generate the HTML
reference with:

```sh
cd docs
doxygen Doxyfile
```

Open `docs/html/index.html` after generation.

`open docs/html/index.html`

## Python simulation and analysis

Use a Python environment with the same architecture as your C++ compiler.
This matters on Apple Silicon, where an Intel Python running under Rosetta
cannot load a native arm64 extension. Activate the environment, then run from
the repository root:

```sh
python -m pip install pybind11 numpy matplotlib
make CXX=g++-16 PYTHON=python python  # macOS with Homebrew GCC 16
export PYTHONPATH="$PWD/build:$PWD/python${PYTHONPATH:+:$PYTHONPATH}"
python python/example_native.py
```

Use `make python` with the default compiler and `python3`, or specify
`CXX`, `PYTHON`, and the OpenMP flags as needed. The extension is built
in `build/` with the selected interpreter's extension suffix. Start Jupyter
from the same environment with that `PYTHONPATH` to import `multitf`
from a notebook. `make clean` removes the generated binaries and extension.

```python
import multitf
from Visualize_Multi_Trajectory import Visualize_Multi_Trajectory

protein = multitf.CoopTF(bind_ns_rate=0.2, unbind_ns_rate=1.0,
                         bind_s_rate=0.05, theta_b=0.5, w=2.0, width=2)
topology = multitf.SingleStrandTopo(proteins=[protein])
chain = multitf.MultiTFMarkovChain(length=48, topology=topology)
chain.set_seed(42)
chain.run_simulation(100.0)

analysis = multitf.TrajectoryAnalysis(chain)
times, state_matrix = analysis.get_state_matrix(time_start=20, time_end=30)
durations, records = analysis.sample_binding_episodes(sample_length=2.5)
Visualize_Multi_Trajectory(analysis).plot_occupancy()

chain.parallel_off_binding_test(on_binding_time=10, iterations=20, num_threads=4)
washout = multitf.TrajectoryAnalysis(chain)
empty_times = washout.get_off_binding_empty_times()
times, bound_fraction = washout.get_occupancy_fraction(iteration=0)
```

A topology may contain multiple differently configured proteins. Width and
interaction radius are configurable, with defaults of one site and two sites
respectively. The cooperative formulas still use the same neighbor positions.
`switch_rate` remains a model parameter, while the one-sided topology has no
side-switching transition. Supply `sequence` with one specific-binding rate
per site to override `bind_s_rate`. Python defaults to a uniform fallback
of `0.01`. Set `bind_s_rate=None` to require a sequence explicitly, as the
default C++ constructor does.

The chain exposes event columns, occupancy and phase markers, metadata, and
initial and current state IDs from memory. State IDs identify protein heads
by default. Use `expand_widths=True` for physical footprints. You can seed a
configuration with `initial_state=[...]` using head-only IDs. A new run or
`reset_trajectory()` captures the current configuration as its initial state.
`get_runtime()` returns the observation horizon. `get_current_time()` retains
the simulator clock, which can stop at the last event in an ordinary run.

`TrajectoryAnalysis` holds an immutable snapshot that shares the recorded
C++ data. Rerunning or deleting the chain leaves that snapshot valid. Arrays
own their output buffers and can outlive both objects. A state matrix contains
only the requested window and uses the smallest supported unsigned dtype.
Holding-time samples include the final observed interval, which can be
right-censored. Binding-episode sampling returns complete episodes only,
omitting episodes with unknown binding or unbinding times. Stationary
probability estimates are intended for time-homogeneous runs.

Python chains clone their topology and proteins. Calls on the same chain are
serialized, and simulations and computational analyses release the GIL.
Snapshots can be analyzed independently while the chain runs again. On the
same build, runs reproduce with the same seed, parameters, and initial
configuration. OpenMP runs also require the same actual team size. The earlier
dynamic scheduler assigned cycles to worker RNG streams at runtime, so older
multi-threaded runs may produce different seeded trajectories. For direct C++
use, synchronize concurrent access to a chain and any mutable topology it shares.

### Washout recording and memory

Both off-binding methods return a read-only NumPy array with one duration per
logical iteration. Full trajectory recording is the default. Use
`multitf.RecordingMode.WASHOUT_ONLY` to keep only the durations, or specify
`num_full_trajectories` to override the mode and retain events only for the
first N iterations. The recording choice does not change simulated events or
durations for a fixed seed and actual team size.

```python
durations = chain.parallel_off_binding_test(
    on_binding_time=100, iterations=10_000, num_threads=11,
    num_full_trajectories=5,
)
analysis = multitf.TrajectoryAnalysis(chain)
print(analysis.get_num_full_trajectories(), analysis.get_num_simulated_iterations())
visualizer = Visualize_Multi_Trajectory(analysis)
visualizer.plot_off_binding_empty_times()  # All 10,000 durations.
visualizer.plot_occupancy(iteration=0)     # Original iteration numbering.
visualizer.visualize_blockwise_fast(iteration=0)
```

`get_runtime()` describes the entire run. `get_recorded_runtime()` ends at
the last fully recorded iteration. Occupancy, state windows, and CSV exports
in a mixed run cover the recorded prefix. Whole-run analyses such as holding
times and binding-episode sampling require complete history. Asking for an
unrecorded iteration raises an error. Use the returned duration array or
`analysis.get_off_binding_empty_times()` for summary-only runs. In C++, the
same mode and optional count follow the original method arguments, and
`getWashoutDurations()` returns a shared const vector.

Starting another run releases the chain's previous trajectory buffers.
Existing analysis snapshots keep their history alive. Duration arrays share
only the compact duration buffer, so keeping one does not retain the full
trajectory. Benchmark time and peak process memory in fresh processes with
`python python/benchmark_washout_recording.py`.

The legacy CSV workflow is still available through `Multi_Trajectory`,
`Visualize_Multi_Trajectory.from_occupancy_csv`, and `python/main.py`.
`write_to_csv` and `export_occupancy` remain optional exports. Legacy event
CSV files do not encode the initial configuration, so the original Python
reader still assumes an empty start when reconstructing such files.

Run the regression suite and the no-rendering benchmark with:

```sh
make CXX=g++-16 PYTHON=python test test-python
python python/benchmark_native.py
```

## Phase 1 cluster washout diagnostic

Run the serial diagnostic from Python or Jupyter after rebuilding the extension.
The example runs the same seeded configuration twice, once tracking all initial
clusters and once selecting specific sizes.

```sh
make CXX=g++-16 PYTHON=python python
PYTHONPATH=build:python python python/example_cluster_washout.py
make CXX=g++-16 PYTHON=python test test-python
```

```python
result = chain.cluster_washout_test(
    on_binding_time=8, max_events=25, cluster_sizes=[2, 3, 5], verbose=True
)
print(result["termination_reason"], result["completed_washout_times"])
```

Omit `cluster_sizes` to track every initial cluster. Pass a single positive
integer, a nonempty list of distinct sizes, or the inclusive bounds
`min_cluster_size` and `max_cluster_size`. The list and bounds apply only to
initial size and cannot be combined. Absolute simulation time is reported
separately from all dissociation and washout times, which are relative to
binding shutdown. An event limit or a state with no enabled events censors
survivors and leaves their times unset (`None` in Python). Empty DNA is a
successful zero-event washout. `verbose=False` suppresses normal output
while keeping every validation check active.

The reusable C++ entry points are `ClusterDetector::detect`,
`ClusterTracker::initialize`, `ClusterTracker::observe`,
`ClusterTracker::finish`, and `MultiTFMarkovChain::clusterWashoutTest`.
The detector scans expanded site states from left to right, counting heads
and validating continuation sites. Adjacent occupied footprints form one
physical cluster, irrespective of protein type, binding state, or cooperation.
The chain still permits only one occupant per DNA site. The Python diagnostic
uses the existing single-sided topology.

The tracker uses a head-indexed table and assigns IDs only to selected
constituents. Initial cluster IDs are physical-cluster ordinals at shutdown,
so selected IDs may have gaps. Slides relocate the table entry, internal
specific/nonspecific and side switches update the existing entry, and only
`UNBIND_NS` records departure. `UNBIND_S` returns a molecule to its
nonspecific state. A later `BIND_NS` creates an untracked head. A cluster's
washout time is the maximum observed departure time of its original members,
regardless of physical fragmentation or merging.

Phase 1 acceptance checks include independent detector and tracker fixtures,
scripted CTMC edits covering fragmentation and merging, a deliberate
validation failure, and a Python-accessible seeded diagnostic that matches
the production washout's physical events. The diagnostic rescans DNA after
each event and compares the tracked IDs and departures with a separate
reference derived from the pre- and post-edit configurations. Failure reports
include the edit and both configurations. The test leaves the chain at the
last observed configuration and does not save a diagnostic event history.

Detection and tracker setup are linear in chain length plus the number of
requested sizes (expected time for hash lookups). Local tracker updates take
constant time. Persistent tracker storage is O(L + B + C) for chain length L,
B tracked molecules and C tracked initial clusters, with compact records
O(B + C). The diagnostic additionally scans O(L + B + C) per event and prints
one checkpoint at a time. The reference validator, per-event rescans, and
diagnostic printing stay outside the production tracking path.

## Phase 2 production cluster washout

Enable the optional trailing `ClusterTrackingConfig` argument independently
of the existing Gillespie trajectory recording mode. The production interface
is C++ only. The Python diagnostic retains its existing API.

```cpp
ClusterTrackingConfig clusters;
clusters.enabled = true;
clusters.selection.minimum = 2;
clusters.retention = ClusterRetention::AGGREGATE_ONLY;
clusters.detailedIterations = 5;
clusters.recordInitialSizeDistribution = true;
clusters.aggregateTimes = {0, 1, 5, 10, 20};
clusters.physicalSamplingTimes = {0, 1, 5, 10};

chain.parallelOffBindingTest(100, 1000, 8, RecordingMode::WASHOUT_ONLY, {}, clusters);
auto results = chain.getClusterTrackingResults();
```

`runOffBindingTest` accepts the same trailing option. Results are an immutable
snapshot; a caller that holds it can still read it after the chain starts
another run. A disabled run has no cluster results. Tracking starts once new
binding is disabled, after dropping the holding time that would cross the
phase boundary. It receives the existing local edit after each washout
event. Each OpenMP worker has its own tracker, site buffer, and accumulators.
Results are merged by logical iteration order, with the existing worker RNG
assignment and seed strategy.

| Retention | Stored results |
|---|---|
| `DETAILED` | Cluster metadata, membership and compact molecule records, including observed departures. `survivalTrajectory(clusterId)` reconstructs the step series from those departures. |
| `WASHOUT_TIMES_ONLY` | Initial cluster metadata, first departure, extinction time, surviving count and censoring, without constituent records. |
| `AGGREGATE_ONLY` | Pooled counts, completed-time sums, and any configured grid counters by selected initial size. No individual cluster or iteration records unless physical sampling is requested. |

A detailed prefix applies to global iteration IDs. An explicit prefix with
`DETAILED` keeps washout-time summaries for the rest; the other modes apply
as configured outside that prefix. The optional initial histogram counts
all physical clusters before filtering, pooled and also per retained
iteration. Phase 2 stores sufficient statistics only for the defined pooled
counts, completed-time sums, and predefined time grid. Arbitrary retrospective
statistics or a different grid require individual records.

Sampling is off by default. Specify strictly increasing relative times or a
positive interval starting at zero. Samples tied with an event see the
post-event configuration. Multiple samples in an unchanged holding interval
reuse one physical scan. Explicit times after complete washout are recorded
as empty, and periodic samples stop at the end of the observed run. Sample
data are independent of retention mode. Interval sampling has no implicit
cap; use explicit times if you need to bound the number of samples.

Tracking never ends the simulation when selected clusters empty. Production
still raises on a stalled washout. Cluster results retain that observation,
mark surviving cohorts as censored, and leave their extinction times unset.
The grid includes the last observed configuration for censored clusters,
then drops those clusters from both the observed count and survivor sum.
Completed clusters remain observable with zero survivors. Explicit physical
samples beyond a stalled observation are omitted.

Initialization is O(L) per iteration, plus the requested size filter,
and local tracking is O(1) per washout event. A detailed trajectory stores
O(B + C) data for B tracked molecules and C clusters, independent of slides
and internal state switches. Grid accumulation uses range differences and
binary searches on observed departures, O((B + C) log G) per iteration on a
grid of G times. Aggregate-only retained memory is O(K(1 + G)) for K
observed sizes, plus configured samples. Per-worker active state is
O(L + B + C) with O(K(1 + G)) counters. Optional physical scans add O(L)
per sampled state.

`make benchmark-cluster` runs serial and four-thread cases in fresh
processes with identical settings. The final instrumented run for each
executor reports detector and tracker time summed across workers. Its
per-event clock reads add overhead, so the earlier rows measure runtime
without instrumentation.

### Phase 2 validation and scaling

Run the existing C++ and Python tests, the Phase 1 diagnostic suite, and
the standalone Phase 2 validation with one command. Point `PYTHON` to an
environment with the Python test dependencies installed. Make selects
Homebrew GCC on macOS when available.

```sh
PYTHON=python3 tests/run_cluster_phase2_tests.sh
```

Use `make test-cluster-phase2` to run only the independent native validation.
It compares diagnostic records at native precision, replays full trajectories
with a separate identity tracker, and checks constant-rate dissociation against
analytical expectations. The OpenMP tests require teams of up to 11 workers.

```sh
python3 tests/run_cluster_phase2_benchmark.py
python3 tests/run_cluster_phase2_benchmark.py --lengths 256 --iterations 10000 --threads 4 --modes aggregate prefix prefix100
```

The benchmark reports medians from three fresh processes by default. It
reports process peak RSS alongside the tracking-disabled baseline and measures
scan and tracker time in a separate instrumented run. `--stress` selects the
full 256/1000-site, 100/1000/10000-cycle, and 1/4/11-worker matrix. Use
`--repeats`, `--lengths`, `--iterations`, `--threads`, and `--modes` to
limit the workload. The C++ accessors `getNumAppliedEvents()` and
`getNumWashoutWorkers()` expose the actual event count and team size without
recording complete event histories. The washout duration vector still uses
space proportional to the number of iterations.

Use a separate build directory when changing sanitizer flags.

```sh
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 \
make BUILD_DIR=/tmp/multitf-asan \
  CXXFLAGS='-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined' \
  LDFLAGS='-fsanitize=address,undefined' test-cluster-phase2
```

For ThreadSanitizer, substitute `-fsanitize=thread` with a compiler and
OpenMP runtime that support it. On the tested Apple Silicon setup, GCC 16
required the Xcode ThreadSanitizer runtime to be linked explicitly.

```sh
tsan_lib_dir="$(xcrun clang++ --print-resource-dir)/lib/darwin"
TSAN_OPTIONS=halt_on_error=1 make CXX=g++-16 BUILD_DIR=/tmp/multitf-tsan \
  CXXFLAGS='-O1 -g -fno-omit-frame-pointer -fsanitize=thread' \
  LDFLAGS="-fsanitize=thread $tsan_lib_dir/libclang_rt.tsan_osx_dynamic.dylib -Wl,-rpath,$tsan_lib_dir" \
  test-cluster-phase2
```
