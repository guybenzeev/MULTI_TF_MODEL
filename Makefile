CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
OPENMP_CXXFLAGS ?= -fopenmp
OPENMP_LDLIBS ?= -fopenmp
BUILD_DIR ?= build

SOURCES := $(filter-out src/Main.cpp,$(wildcard src/*.cpp))
HEADERS := $(wildcard include/*.h)

.PHONY: all test benchmark
all: $(BUILD_DIR)/multitf-model

$(BUILD_DIR):
	mkdir -p $@

$(BUILD_DIR)/multitf-model: src/Main.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

$(BUILD_DIR)/parallel-off-binding-test: tests/parallel_off_binding.cpp $(SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++17 $(OPENMP_CXXFLAGS) $(filter %.cpp,$^) $(LDFLAGS) $(OPENMP_LDLIBS) $(LDLIBS) -o $@

test: $(BUILD_DIR)/parallel-off-binding-test
	cd $(BUILD_DIR) && ./parallel-off-binding-test

benchmark: $(BUILD_DIR)/parallel-off-binding-test
	$(BUILD_DIR)/parallel-off-binding-test --benchmark
