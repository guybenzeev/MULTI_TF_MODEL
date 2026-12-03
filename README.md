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
parallel runs. Each clone must own its mutable state. Results are merged in
worker order, with a nonempty first cycle always kept first. Exporting the
merged history uses the existing CSV methods.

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

## Python visualization

Install the optional dependencies:

```sh
python3 -m pip install numpy matplotlib
```

`python/Multi_Trajectory.py` parses simulator output, and
`python/Visualize_Multi_Trajectory.py` provides plotting helpers. Update the
input filename and desired visualization in `python/main.py`, then run:

```sh
cd python
python3 main.py
```

Generated figures are written under `python/figures/` by default.
