#include "MultiTFMarkovChain.h"
#include "CoopTF.h"
#include "ProteinA.h"
#include "SingleStrandTopo.h"

#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
class TestProtein : public Protein {
public:
    bool failOnSwitch = false;

    std::unique_ptr<Protein> clone() const override {
        return cloneModel<TestProtein>();
    }

    void setNoOnBinding(bool value) override {
        if (value && failOnSwitch) {
            throw std::runtime_error("Test switch failure");
        }
        Protein::setNoOnBinding(value);
    }

    double computeRate(const State&, const Edit& edit,
                       const std::vector<std::unique_ptr<SubChain>>&, int,
                       const std::vector<float>&) const override {
        if (edit.type == EditType::BIND_NS) return 2.0;
        if (edit.type == EditType::UNBIND_NS) return 1.0;
        return 0.0;
    }
};

template <class Model>
SingleStrandTopo makeTopology() {
    std::vector<std::unique_ptr<Protein>> proteins;
    proteins.push_back(std::make_unique<Model>());
    return SingleStrandTopo(std::move(proteins));
}

class QuietOutput {
public:
    QuietOutput() : previous_(std::cout.rdbuf(&sink_)) {}
    ~QuietOutput() { std::cout.rdbuf(previous_); }
private:
    struct Sink : std::streambuf {
        int overflow(int value) override { return traits_type::not_eof(value); }
    } sink_;
    std::streambuf* previous_;
};

double checkTrajectory(const MultiTFMarkovChain& chain, int iterations,
                       double interval, int initialOccupancy) {
    const std::string occupancyPath = "test-parallel-occupancy.csv";
    const std::string eventPath = "test-parallel-events.csv";
    chain.exportOccupancy(occupancyPath);
    chain.writeToCSV(eventPath, 0);
    std::ifstream occupancy(occupancyPath), events(eventPath);
    std::string row, event;
    assert(std::getline(occupancy, row));
    assert(row.find("length=1,onBindingTime=") != std::string::npos);
    assert(std::getline(events, event));
    assert(std::getline(occupancy, row));
    assert(row == "0," + std::to_string(initialOccupancy) + ",");

    int cycleCount = 0, eventCount = 0, bound = initialOccupancy;
    double previousTime = 0, cycleStart = 0, switchTime = 0, durationSum = 0;
    bool bindingOff = false;
    while (std::getline(occupancy, row)) {
        const auto separator = row.find(',');
        const auto phaseSeparator = row.find(',', separator + 1);
        const double time = std::stod(row.substr(0, separator));
        const int count = std::stoi(row.substr(separator + 1, phaseSeparator - separator - 1));
        const auto phase = row.substr(phaseSeparator + 1);
        assert(time >= previousTime);
        previousTime = time;
        if (phase == "binding_off") {
            assert(!bindingOff);
            assert(std::abs(time - cycleStart - interval) < 1e-8);
            bindingOff = true;
            switchTime = time;
        } else if (phase == "empty") {
            assert(bindingOff && count == 0);
            durationSum += time - switchTime;
            cycleStart = time;
            bindingOff = false;
            ++cycleCount;
        } else {
            assert(phase.empty() && std::getline(events, event));
            assert(std::abs(std::stod(event) - time) < 1e-8);
            if (event.find(",BIND_NS,") != std::string::npos) {
                assert(!bindingOff && bound == 0);
                ++bound;
            } else {
                assert(event.find(",UNBIND_NS,") != std::string::npos && bound == 1);
                --bound;
            }
            ++eventCount;
        }
        assert(count == bound);
    }
    assert(!std::getline(events, event));
    assert(!bindingOff && cycleCount == iterations && eventCount == chain.getNumIterations());
    occupancy.close();
    events.close();
    std::remove(occupancyPath.c_str());
    std::remove(eventPath.c_str());
    return iterations == 0 ? 0.0 : durationSum / iterations;
}

void testSequenceRates() {
    const auto defaults = CoopTF().getParameters();
    assert(defaults.bindNsRate == 0.1 && defaults.unbindNsRate == 1.0);
    assert(!defaults.bindSRate && defaults.unbindSRate == 0.1);
    assert(defaults.slideRate == 2.0 && defaults.switchRate == 0.1);
    assert(defaults.thetaB == 1.0 && defaults.thetaS == 0.5 && defaults.w == 1.0);
    assert(defaults.width == 1 && defaults.interactionRadius == 2);
    const CoopTFParameters settings{0.7, 0.3, 0.9, 0.6, 0.4, 0.2, 0.45, 0.55, 4.0, 3, 4};
    std::vector<std::unique_ptr<Protein>> models;
    models.push_back(std::make_unique<CoopTF>(settings));
    SingleStrandTopo configured(std::move(models));
    auto copied = configured.clone();
    const auto& config = dynamic_cast<const CoopTF&>(*copied->getProteinForSubChain(0)).getParameters();
    assert(config.bindNsRate == settings.bindNsRate && config.unbindNsRate == settings.unbindNsRate);
    assert(config.bindSRate == settings.bindSRate && config.unbindSRate == settings.unbindSRate);
    assert(config.slideRate == settings.slideRate && config.switchRate == settings.switchRate);
    assert(config.thetaB == settings.thetaB && config.thetaS == settings.thetaS && config.w == settings.w);
    assert(config.width == settings.width && config.interactionRadius == settings.interactionRadius);
    for (int id = 0; id <= 12; ++id) {
        assert(State::fromStateID(id, 2, 3).getStateID(2, 3) == id);
    }

    auto topology = makeTopology<CoopTF>();
    const auto* defaultProtein = topology.getProteinForSubChain(0);
    const State nonspecific{StateType::BOUND_NS, 1, 1};
    std::vector<std::unique_ptr<SubChain>> sites;
    sites.push_back(std::make_unique<SubChain>(topology, 0, nonspecific));
    sites.push_back(std::make_unique<SubChain>(topology, 1));
    const std::vector<float> uniform{0.01f, 0.01f};
    assert(defaultProtein->computeRate({}, {EditType::BIND_NS, 1, 1}, sites, 1, uniform) == 0.1);
    assert(defaultProtein->computeRate(nonspecific, {EditType::UNBIND_NS, 1, 1}, sites, 0, uniform) == 1.0);
    assert(defaultProtein->computeRate(nonspecific, {EditType::SLIDE_RIGHT, 1, 1}, sites, 0, uniform) == 2.0);
    assert(defaultProtein->computeRate(nonspecific, {EditType::SLIDE_LEFT, 1, 1}, sites, 0, uniform) == 0.0);

    for (const std::vector<float>& invalid : {std::vector<float>{}, std::vector<float>{0.0f}}) {
        bool threw = false;
        try {
            MultiTFMarkovChain chain(2, topology, invalid);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        assert(threw);
    }

    const std::vector<float> sequence{0.0f, 0.25f};
    const State bound{StateType::BOUND_NS, 1, 1};
    const Edit edit{EditType::BIND_S, 1, 1};
    const auto* protein = topology.getProteinForSubChain(0);
    assert(protein->computeRate(bound, edit, {}, 0, sequence) == 0.0);
    assert(protein->computeRate(bound, edit, {}, 1, sequence) == 0.25);
    bool missingSequence = false;
    try {
        protein->computeRate(bound, edit, {}, 0);
    } catch (const std::invalid_argument&) {
        missingSequence = true;
    }
    assert(missingSequence);

    MultiTFMarkovChain chain(2, topology, std::vector<State>{bound, State{}}, sequence);
    chain.parallelOffBindingTest(0.0f, 4, 2);
    assert(chain.getNumIterations() >= 1);
}

void test() {
    QuietOutput quiet;
    testSequenceRates();
    auto topology = makeTopology<TestProtein>();
    topology.setNoOnBinding(true);
    auto copy = topology.clone();
    copy->setNoOnBinding(false);
    assert(topology.getProteinForSubChain(0)->getNoOnBinding());
    assert(!copy->getProteinForSubChain(0)->getNoOnBinding());

    MultiTFMarkovChain chain(1, topology, {State{StateType::BOUND_NS, 1, 1}});
    chain.parallelOffBindingTest(0, 0, 8);
    checkTrajectory(chain, 0, 0, 1);
    chain.parallelOffBindingTest(0, 13, 4);
    checkTrajectory(chain, 13, 0, 1);
    assert(chain.getNumIterations() == 1);
    chain.parallelOffBindingTest(0, 3, 8);
    checkTrajectory(chain, 3, 0, 0);
    assert(topology.getProteinForSubChain(0)->getNoOnBinding());

    constexpr int samples = 6000;
    chain.runOffBindingTest(1, samples);
    const double sequentialMean = checkTrajectory(chain, samples, 1, 0);
    chain.parallelOffBindingTest(1, samples, 4);
    const double parallelMean = checkTrajectory(chain, samples, 1, 0);
    const double expectedMean = (2.0 / 3.0) * (1 - std::exp(-3.0));
    assert(std::abs(sequentialMean - expectedMean) < 0.065);
    assert(std::abs(parallelMean - expectedMean) < 0.065);
    assert(std::abs(sequentialMean - parallelMean) < 0.085);

    for (int i = 0; i < 3; ++i) {
        bool threw = false;
        try {
            chain.parallelOffBindingTest(i == 0 ? std::numeric_limits<float>::infinity() : 1,
                                         i == 1 ? -1 : 1, i == 2 ? 0 : 1);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        assert(threw);
    }

    std::vector<std::unique_ptr<Protein>> proteins;
    auto failing = std::make_unique<TestProtein>();
    failing->failOnSwitch = true;
    proteins.push_back(std::move(failing));
    SingleStrandTopo failingTopology(std::move(proteins));
    MultiTFMarkovChain failingChain(1, failingTopology);
    bool threw = false;
    try {
        failingChain.parallelOffBindingTest(0, 7, 4);
    } catch (const std::runtime_error& error) {
        threw = std::string(error.what()) == "Test switch failure";
    }
    assert(threw && failingChain.getNumIterations() == 0);
    assert(!failingTopology.getProteinForSubChain(0)->getNoOnBinding());

    std::weak_ptr<const TrajectoryData> previousHistory = chain.getTrajectoryData();
    auto previousDurations = chain.getWashoutDurations();
    chain.setSeed(44);
    chain.parallelOffBindingTest(1, 15, 4, RecordingMode::WASHOUT_ONLY);
    assert(previousHistory.expired() && previousDurations->size() == samples);
    const auto summary = chain.getTrajectoryData();
    assert(summary->events.capacity() == 0 && summary->times.capacity() == 0);
    assert(summary->initialState.capacity() == 0 && summary->occupancy.capacity() == 0);
    assert(summary->markers.capacity() == 0 && chain.getNumFullTrajectories() == 0);
    assert(chain.getNumSimulatedIterations() == 15);
    auto durations = chain.getWashoutDurations();
    chain.setSeed(44);
    chain.parallelOffBindingTest(1, 15, 4, RecordingMode::FULL_TRAJECTORY, 6);
    assert(chain.getNumFullTrajectories() == 6);
    assert(chain.getOccupancyMarkers().size() == 12);
    assert(*durations == *chain.getWashoutDurations());
}

void benchmark() {
    constexpr int length = 128;
    constexpr int iterations = 1600;
    constexpr float interval = 40;
    std::cout << "length=" << length << ", iterations=" << iterations
              << ", on-binding time=" << interval << '\n';
    for (int threads : {0, 1, 2, 4, 8}) {
        auto topology = makeTopology<ProteinA>();
        MultiTFMarkovChain chain(length, topology);
        double seconds;
        {
            QuietOutput quiet;
            const auto start = std::chrono::steady_clock::now();
            if (threads == 0) chain.runOffBindingTest(interval, iterations);
            else chain.parallelOffBindingTest(interval, iterations, threads);
            seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }
        std::cout << (threads ? "OpenMP threads=" + std::to_string(threads) : "Sequential")
                  << ", seconds=" << seconds << ", events=" << chain.getNumIterations() << '\n';
    }
}
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--benchmark") {
        benchmark();
    } else {
        test();
        std::cout << "Parallel off-binding tests passed.\n";
    }
}
