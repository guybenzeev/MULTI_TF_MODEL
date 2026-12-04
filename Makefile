CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
OPENMP_CXXFLAGS ?= -fopenmp
OPENMP_LDLIBS ?= -fopenmp
BUILD_DIR ?= build
PYTHON ?= python3

ifeq ($(shell uname -s),Darwin)
PYTHON_LINK_FLAGS ?= -undefined dynamic_lookup
ifeq ($(origin CXX),default)
HOMEBREW_GXX := $(shell if command -v brew >/dev/null 2>&1; then ls "$$(brew --prefix gcc)/bin"/g++-[0-9]* 2>/dev/null | tail -n 1; fi)
ifneq ($(HOMEBREW_GXX),)
CXX := $(HOMEBREW_GXX)
endif
endif
endif

SOURCES := $(filter-out src/Main.cpp,$(wildcard src/*.cpp))
HEADERS := $(wildcard include/*.h src/*.h)

.PHONY: all test test-cluster-phase2 benchmark benchmark-cluster python test-python clean
all: $(BUILD_DIR)/multitf-model

$(BUILD_DIR):
	mkdir -p $@

$(BUILD_DIR)/multitf-model: src/Main.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

$(BUILD_DIR)/cluster-phase2-validation: tests/test_cluster_tracking_phase2.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

test-cluster-phase2: $(BUILD_DIR)/cluster-phase2-validation
	OMP_DYNAMIC=FALSE $(BUILD_DIR)/cluster-phase2-validation

$(BUILD_DIR)/parallel-off-binding-test: tests/parallel_off_binding.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

$(BUILD_DIR)/cluster-tracking-test: tests/cluster_tracking.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

$(BUILD_DIR)/cluster-washout-production-test: tests/cluster_washout_production.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

$(BUILD_DIR)/cluster-statistics-test: tests/cluster_statistics.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

test: $(BUILD_DIR)/parallel-off-binding-test $(BUILD_DIR)/cluster-tracking-test $(BUILD_DIR)/cluster-washout-production-test $(BUILD_DIR)/cluster-statistics-test
	cd $(BUILD_DIR) && ./parallel-off-binding-test
	$(BUILD_DIR)/cluster-tracking-test
	$(BUILD_DIR)/cluster-washout-production-test
	$(BUILD_DIR)/cluster-statistics-test

benchmark: $(BUILD_DIR)/parallel-off-binding-test
	$(BUILD_DIR)/parallel-off-binding-test --benchmark

$(BUILD_DIR)/benchmark-cluster-washout: tests/benchmark_cluster_washout.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

benchmark-cluster: $(BUILD_DIR)/benchmark-cluster-washout
	@for threads in 0 4; do \
		for mode in off detailed times aggregate prefix sampled; do \
			$(BUILD_DIR)/benchmark-cluster-washout $$mode $$threads || exit $$?; \
		done; \
		$(BUILD_DIR)/benchmark-cluster-washout aggregate $$threads timing || exit $$?; \
	done

ifneq ($(filter python test-python,$(MAKECMDGOALS)),)
PYTHON_SUFFIX := $(shell $(PYTHON) -c 'import sysconfig; print(sysconfig.get_config_var("EXT_SUFFIX") or ".so")')

python: $(BUILD_DIR)/multitf$(PYTHON_SUFFIX)

$(BUILD_DIR)/multitf$(PYTHON_SUFFIX): $(wildcard bindings/*.cpp) $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	@$(PYTHON) -m pybind11 --includes >/dev/null || { echo "Install pybind11 for $(PYTHON) before building."; exit 1; }
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 -fPIC -shared $(OPENMP_CXXFLAGS) \
		$$($(PYTHON) -m pybind11 --includes) $(filter %.cpp,$^) $(LDFLAGS) \
		$(PYTHON_LINK_FLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

test-python: python
	PYTHONPATH="$(BUILD_DIR):python:$$PYTHONPATH" MPLBACKEND=Agg $(PYTHON) -m unittest discover -s tests -p 'test_*.py'
endif

clean:
	$(RM) "$(BUILD_DIR)/multitf-model" "$(BUILD_DIR)/parallel-off-binding-test" \
		"$(BUILD_DIR)/cluster-tracking-test" "$(BUILD_DIR)/cluster-washout-production-test" "$(BUILD_DIR)/cluster-statistics-test" \
		"$(BUILD_DIR)/benchmark-cluster-washout" "$(BUILD_DIR)/cluster-phase2-validation" \
		"$(BUILD_DIR)"/multitf*.so
