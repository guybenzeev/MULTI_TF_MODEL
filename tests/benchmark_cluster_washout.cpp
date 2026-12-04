#include "CoopTF.h"
#include "MultiTFMarkovChain.h"
#include "SingleStrandTopo.h"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <streambuf>
#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

int main(int argc, char** argv) {
    if (argc < 3 || argc > 9) {
        std::cerr << "Usage: benchmark-cluster-washout off|detailed|times|aggregate|prefix|prefix100|sampled threads [timing|plain] [length] [iterations] [slide] [binding-time] [initial-cluster-size]\n";
        return 2;
    }
    const std::string mode(argv[1]);
    const int threads = std::stoi(argv[2]); // Zero selects the serial entry point.
    const std::string instrumentation = argc > 3 ? argv[3] : "plain";
    const int length = argc > 4 ? std::stoi(argv[4]) : 256;
    const int iterations = argc > 5 ? std::stoi(argv[5]) : 400;
    const double sliding = argc > 6 ? std::stod(argv[6]) : 2;
    const float bindingTime = argc > 7 ? std::stof(argv[7]) : 45;
    const int initialSize = argc > 8 ? std::stoi(argv[8]) : 0;
    if ((instrumentation != "timing" && instrumentation != "plain") ||
        threads < 0 || length <= 0 || iterations <= 0 ||
        initialSize < 0 || initialSize > length || (initialSize && (iterations != 1 || bindingTime != 0))) {
        throw std::invalid_argument("Invalid benchmark settings.");
    }
    ClusterTrackingConfig config;
    config.enabled = mode != "off";
    if (mode == "times") config.retention = ClusterRetention::WASHOUT_TIMES_ONLY;
    else if (mode == "aggregate" || mode == "prefix" || mode == "prefix100" || mode == "sampled") {
        config.retention = ClusterRetention::AGGREGATE_ONLY;
    } else if (mode != "off" && mode != "detailed") {
        throw std::invalid_argument("Unknown mode.");
    }
    if (mode == "prefix") config.detailedIterations = std::min(5, iterations);
    if (mode == "prefix100") config.detailedIterations = std::min(100, iterations);
    if (mode == "sampled") config.physicalSamplingTimes = {0, 1, 3, 6, 10};
    config.aggregateTimes = {0, 1, 3, 6, 10};
    config.measureTimings = instrumentation == "timing";
    CoopTFParameters params;
    params.bindSRate = 0.05;
    params.bindNsRate = 0.2;
    params.w = 1.6;
    params.slideRate = sliding;
    if (initialSize) {
        params.bindNsRate = 0;
        params.bindSRate = 0;
        params.w = 1;
    }
    std::vector<std::unique_ptr<Protein>> proteins;
    proteins.push_back(std::make_unique<CoopTF>(params));
    SingleStrandTopo topo(std::move(proteins));
    std::vector<State> initial(length);
    for (int i = 0; i < initialSize; ++i) initial[length / 2 - initialSize / 2 + i] = {StateType::BOUND_NS, 1, 1};
    MultiTFMarkovChain chain(length, topo, initial);
    chain.setSeed(42);
    struct Sink : std::streambuf {
        int overflow(int c) override { return traits_type::not_eof(c); }
    } sink;
    auto* stream = std::cout.rdbuf(&sink);
    const auto start = std::chrono::steady_clock::now();
    if (threads) chain.parallelOffBindingTest(bindingTime, iterations, threads, RecordingMode::WASHOUT_ONLY, {}, config);
    else chain.runOffBindingTest(bindingTime, iterations, RecordingMode::WASHOUT_ONLY, {}, config);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout.rdbuf(stream);
    double peakMiB = 0;
#if defined(__APPLE__) || defined(__linux__)
    struct rusage resources {};
    if (getrusage(RUSAGE_SELF, &resources) == 0) {
#if defined(__APPLE__)
        peakMiB = resources.ru_maxrss / (1024.0 * 1024.0);
#else
        peakMiB = resources.ru_maxrss / 1024.0;
#endif
    }
#endif
    const auto result = chain.getClusterTrackingResults();
    std::size_t molecules = 0, clusters = 0, detailedIterations = 0, gridEntries = 0;
    if (result) {
        for (const auto& iteration : result->iterations) {
            molecules += iteration.molecules.size();
            clusters += iteration.clusters.size() + iteration.summaries.size();
            detailedIterations += iteration.retention == ClusterRetention::DETAILED;
        }
        for (const auto& [size, data] : result->byInitialSize) {
            gridEntries += data.observedClusters.size() + data.survivingProteins.size();
        }
    }
    if (chain.getNumEvents() != 0 || chain.getNumFullTrajectories() != 0 ||
        chain.getNumSimulatedIterations() != static_cast<std::size_t>(iterations)) {
        throw std::logic_error("Benchmark must retain only washout data.");
    }
    std::cout << std::fixed << std::setprecision(4) << mode << " threads=" << threads
              << " actual_threads=" << chain.getNumWashoutWorkers()
              << " length=" << length << " iterations=" << iterations << " slide=" << sliding
              << " events=" << chain.getNumAppliedEvents()
              << " duration_bytes=" << chain.getWashoutDurations()->capacity() * sizeof(double)
              << " seconds=" << seconds << " peak_MiB=" << peakMiB
              << " scans=" << (result ? result->physicalDetections : 0)
              << " local_edits=" << (result ? result->localEdits : 0)
              << " retained_molecules=" << molecules
              << " retained_clusters=" << clusters
              << " detailed_iterations=" << detailedIterations
              << " grid_entries=" << gridEntries
              << " initial_scans=" << (result ? result->observedIterations : 0)
              << " scan_cpu_seconds=" << (result ? result->detectionSeconds : 0)
              << " local_cpu_seconds=" << (result ? result->localTrackingSeconds : 0) << '\n';
}
