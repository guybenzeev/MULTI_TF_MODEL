// MultiTFMarkovChain.cpp
#include "MultiTFMarkovChain.h"
#include "ClusterWashoutRecorder.h"
#include "FenwickTree.h"
#include "TrajectoryAnalysis.h"
#include <iostream>
#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <exception>
#include <type_traits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
std::shared_ptr<ClusterTrackingResult> makeClusterResult(const ClusterTrackingConfig& config) {
    auto result = std::make_shared<ClusterTrackingResult>();
    result->retention = config.retention;
    result->detailedIterations = config.detailedIterations;
    result->initialSizeDistributionRecorded = config.recordInitialSizeDistribution;
    result->physicalSamplingEnabled = config.physicalSamplingInterval.has_value() || !config.physicalSamplingTimes.empty();
    result->aggregateTimes = config.aggregateTimes;
    return result;
}

int fullTrajectoryCount(int iterations, RecordingMode mode, std::optional<int> requested) {
    if (iterations < 0) throw std::invalid_argument("Iterations must be nonnegative.");
    if (mode != RecordingMode::FULL_TRAJECTORY && mode != RecordingMode::WASHOUT_ONLY) {
        throw std::invalid_argument("Invalid recording mode.");
    }
    if (requested && (*requested < 0 || *requested > iterations)) {
        throw std::invalid_argument("num_full_trajectories must be between zero and iterations.");
    }
    return requested.value_or(mode == RecordingMode::FULL_TRAJECTORY ? iterations : 0);
}
}

double MultiTFMarkovChain::findHoldingTime() {
    if (totalExitRate_ <= 0.0) {
        throw std::runtime_error("Total exit rate is zero or negative, cannot sample holding time.");
    }

    std::exponential_distribution<double> dist(totalExitRate_);
    return dist(rng_);
}

int MultiTFMarkovChain::selectSubChainFromTree(double& threshold) {
    int index = ratesTree_.findIndex(threshold);

    if (index < 0 || index >= length_) {
        return -1;
    }

    double previousCumulativeRate = 0.0;

    if (index > 0) {
        previousCumulativeRate = ratesTree_.prefixSum(index - 1);
    }

    threshold -= previousCumulativeRate;

    return index;
}

void MultiTFMarkovChain::initializeExitRates(){
    subChainExitRates_.clear();
    subChainExitRates_.reserve(length_);

    totalExitRate_ = 0.0;
    ratesTree_.reset(length_);

    for(int i = 0; i < length_; ++i){
        double rate = currentChain_[i]->getTotalExitRate(currentChain_, sequence);
        subChainExitRates_.push_back(rate);
        totalExitRate_ += rate;

        ratesTree_.add(i, rate);

    }
}

void MultiTFMarkovChain::updateExitRates(int editHeadIndex, int proteinWidth) {
    
    const int largestWidth = topo_.getLargestProteinWidth();
    const int largestRadius = topo_.getLargestRadius();

    const auto bottom = std::max(0LL, static_cast<long long>(editHeadIndex) - largestWidth - largestRadius);
    const auto top = std::min<long long>(length_, static_cast<long long>(editHeadIndex) + proteinWidth + largestRadius);

    for(int i = bottom; i < top; ++i){
        double oldRate = subChainExitRates_[i];
        double newRate = currentChain_[i]->getTotalExitRate(currentChain_, sequence);
        subChainExitRates_[i] = newRate;
        totalExitRate_ += (newRate - oldRate);
        ratesTree_.add(i, newRate - oldRate);
    }   

}

void MultiTFMarkovChain::applyEdit(Edit& nextEdit) {
        Edit slidToEdit;
        slidToEdit.type = EditType::BIND_NS;
        int slidingProtein = currentChain_[selectedSubChainIndex_]->getCurrentState().protein;
        /*
        std::cout << "STATE selected_subchain_before_apply="
                  << currentChain_[selectedSubChainIndex_]->getCurrentState().getStateID(topo_.getNumSides(), topo_.getNumProteins())
                  << ", sliding_protein=" << slidingProtein
                  << "\n";
        */
        int width = topo_.getProteinWidth(nextEdit.protein - 1);

        for(int i = 0; i < width; ++i) {
            currentChain_[selectedSubChainIndex_ + i]->applyEdit(nextEdit, selectedSubChainIndex_);
        }

        //CHECK THIS PART FOR SLIDING UPDATES
        if(nextEdit.type == EditType::SLIDE_LEFT) {
            slidToEdit.strandSide = nextEdit.strandSide;
            slidToEdit.protein = slidingProtein;
            for(int i = 0; i < width; ++i) {
                currentChain_[selectedSubChainIndex_ - 1 + i]->applyEdit(slidToEdit, selectedSubChainIndex_-1);
            }
            /*
            std::cout << "SLIDE destination_index=" << (selectedSubChainIndex_ - 1)
                      << ", destination_state="
                      << currentChain_[selectedSubChainIndex_ - 1]->getCurrentState().getStateID(topo_.getNumSides(), topo_.getNumProteins())
                      << "\n";

            */
            updateExitRates(selectedSubChainIndex_ - 1, width);
        }
        else if(nextEdit.type == EditType::SLIDE_RIGHT) {
            slidToEdit.strandSide = nextEdit.strandSide;
            slidToEdit.protein = slidingProtein;
            for(int i = 0; i < width; ++i) {
                currentChain_[selectedSubChainIndex_ + 1 + i]->applyEdit(slidToEdit, selectedSubChainIndex_+1);
            }
            /*
            std::cout << "SLIDE destination_index=" << (selectedSubChainIndex_ + 1)
                      << ", destination_state="
                      << currentChain_[selectedSubChainIndex_ + 1]->getCurrentState().getStateID(topo_.getNumSides(), topo_.getNumProteins())
                      << "\n";
            */
            updateExitRates(selectedSubChainIndex_ + 1, width);
        }
        if(nextEdit.type == EditType::SLIDE_LEFT || nextEdit.type == EditType::SLIDE_RIGHT){
            //std::cout << "STATE after_slide=";
            //printCurrentStates();
        }
}

int MultiTFMarkovChain::countBoundMolecules() const {
    int occupancy = 0;

    for (const auto& subChain : currentChain_) {
        const State& state = subChain->getCurrentState();
        if (!state.isFree() && !state.isOccupied()) {
            ++occupancy;
        }
    }

    return occupancy;
}

// ---------- Constructors / Destructor ----------

MultiTFMarkovChain::MultiTFMarkovChain(int length, const SubChainTopo& topo, std::vector<float> sequence)
    : MultiTFMarkovChain(length, topo, std::move(sequence), true) {}

MultiTFMarkovChain::MultiTFMarkovChain(int length, const SubChainTopo& topo,
                                      std::vector<float> sequence, bool record)
    : topo_(topo),
      length_(length),
      sequence(std::move(sequence)),
      currentTime_(0),
      subChainExitRates_(),
      totalExitRate_(0.0),
      rng_(std::random_device{}())
      {
        validateSequence();
        currentChain_.reserve(length_);

        for (int i = 0; i < length_; ++i) {
            currentChain_.push_back(
                std::make_unique<SubChain>(
                    topo_,
                    i
                )
            );
        }

        initializeExitRates();
        if (record) captureInitialState();
      }

MultiTFMarkovChain::MultiTFMarkovChain(int length, const SubChainTopo& topo,
                                       const std::vector<State>& initialStates, std::vector<float> sequence)
    : MultiTFMarkovChain(length, topo, initialStates, std::move(sequence), true) {}

MultiTFMarkovChain::MultiTFMarkovChain(int length, const SubChainTopo& topo,
                                       const std::vector<State>& initialStates, std::vector<float> sequence,
                                       bool record)
    : topo_(topo),
      length_(length),
      sequence(std::move(sequence)),
      currentTime_(0),
      subChainExitRates_(),
      totalExitRate_(0.0),
      rng_(std::random_device{}())
      {
        validateSequence();
        if (initialStates.size() != static_cast<size_t>(length)) {
            throw std::invalid_argument("Initial chain size does not match specified length.");
        }

        std::vector<int> heads;
        heads.reserve(length_);
        for (const auto& state : initialStates) {
            heads.push_back(state.isOccupied() ? 0 : state.getStateID(getNumSides(), getNumProteins()));
        }
        const auto expanded = TrajectoryAnalysis::expandState(heads, getNumSides(), getProteinWidths());
        currentChain_.reserve(length_);

        for (int i = 0; i < length_; ++i) {
            if (initialStates[i].isOccupied() &&
                (!expanded[i] || (!initialStates[i].isFree() &&
                                  initialStates[i].getStateID(getNumSides(), getNumProteins()) != expanded[i]))) {
                throw std::invalid_argument("Initial footprint does not match its protein head.");
            }
            auto state = State::fromStateID(expanded[i], getNumSides(), getNumProteins());
            if (expanded[i] && !heads[i]) state.occupy();
            currentChain_.push_back(
                std::make_unique<SubChain>(
                    topo_,
                    i,
                    state
                )
            );
        }

        initializeExitRates();
        currentOccupancy_ = countBoundMolecules();
        if (record) captureInitialState();
      }

void MultiTFMarkovChain::validateSequence() const {
    if (length_ < 0) {
        throw std::invalid_argument("Chain length must be nonnegative.");
    }
    if (!sequence.empty()) {
        if (sequence.size() != static_cast<std::size_t>(length_)) {
            throw std::invalid_argument("Sequence length must match chain length.");
        }
        return;
    }
    for (int i = 0; i < topo_.getNumProteins(); ++i) {
        const auto* protein = topo_.getProteinForSubChain(i);
        if (protein && protein->requiresSequence()) {
            throw std::invalid_argument("A protein in this topology requires a per-site sequence.");
        }
    }
}

MultiTFMarkovChain::~MultiTFMarkovChain() = default;

// ---------- Public API ----------

void MultiTFMarkovChain::runSimulation(double runTime) {
    if (!std::isfinite(runTime) || runTime < 0.0) {
        throw std::invalid_argument("Run time must be finite and nonnegative.");
    }
    resetTrajectory();
    initializeExitRates();
    observationTime_ = runTime;
    while (currentTime_ < runTime && totalExitRate_ > 0.0) {
        const double nextEventTime = currentTime_ + findHoldingTime();
        if (nextEventTime > runTime) {
            break;
        }
        currentTime_ = nextEventTime;
        applyNextEvent();
    }
}

void MultiTFMarkovChain::runOffBindingTest(float onBindingTime, int iterations,
                                          RecordingMode mode, std::optional<int> numFullTrajectories,
                                          const ClusterTrackingConfig& clusters) {
    if (!std::isfinite(onBindingTime) || onBindingTime < 0.0f) {
        throw std::invalid_argument("On-binding time must be finite and nonnegative.");
    }
    const int fullCount = fullTrajectoryCount(iterations, mode, numFullTrajectories);
    ClusterWashoutRecorder::validate(clusters, iterations);

    clearTrajectory();
    offBindingRun_ = true;
    onBindingTime_ = onBindingTime;
    auto durations = std::make_shared<std::vector<double>>(iterations);
    if (iterations == 0) {
        if (mode == RecordingMode::FULL_TRAJECTORY && !numFullTrajectories) captureInitialState();
        washoutDurations_ = std::move(durations);
        if (clusters.enabled) {
            auto result = makeClusterResult(clusters);
            clusterResults_ = std::move(result);
        }
        return;
    }
    std::optional<ClusterWashoutRecorder> recorder;
    if (clusters.enabled) recorder.emplace(clusters, getProteinWidths(), getNumSides());
    const auto publishClusters = [&] {
        if (!recorder) return;
        auto result = makeClusterResult(clusters);
        recorder->mergeInto(*result);
        ClusterWashoutRecorder::finalize(*result);
        clusterResults_ = std::move(result);
    };
    const auto originalBindingFlags = bindingFlags();

    try {
        for (int iteration = 0; iteration < iterations; ++iteration) {
            std::cout << "Off-binding test iteration " << (iteration + 1) << "/" << iterations << "\n";
            (*durations)[iteration] = runOffBindingCycle(onBindingTime, iteration < fullCount, iteration,
                                                        recorder ? &*recorder : nullptr);
        }
    } catch (...) {
        restoreBindingFlags(originalBindingFlags);
        publishClusters();
        throw;
    }
    restoreBindingFlags(originalBindingFlags);
    washoutDurations_ = std::move(durations);
    washoutWorkers_ = 1;
    publishClusters();
}

std::vector<bool> MultiTFMarkovChain::bindingFlags() const {
    std::vector<bool> flags;
    for (int i = 0; i < topo_.getNumProteins(); ++i) {
        flags.push_back(topo_.getProteinForSubChain(i)->getNoOnBinding());
    }
    return flags;
}

void MultiTFMarkovChain::restoreBindingFlags(const std::vector<bool>& flags) const {
    for (int i = 0; i < topo_.getNumProteins(); ++i) topo_.setNoOnBinding(i, flags[i]);
}

double MultiTFMarkovChain::beginWashout(float onBindingTime, bool record) {
    if (record && history_->occupancy.empty()) captureInitialState();
    topo_.setNoOnBinding(false);
    initializeExitRates();
    const double bindingEndTime = currentTime_ + onBindingTime;
    while (currentTime_ < bindingEndTime && totalExitRate_ > 0.0) {
        const double nextEventTime = currentTime_ + findHoldingTime();
        if (nextEventTime >= bindingEndTime) {
            break;
        }
        currentTime_ = nextEventTime;
        applyNextEvent(record);
    }
    currentTime_ = bindingEndTime;

    topo_.setNoOnBinding(true);
    initializeExitRates();
    if (record) history_->markers.push_back({history_->times.size(), currentTime_, "binding_off"});
    return bindingEndTime;
}

double MultiTFMarkovChain::advanceWashoutClock() {
    if (totalExitRate_ <= 0.0) {
        throw std::runtime_error("Cannot empty the chain: bound molecules remain with zero exit rate.");
    }
    const double holdingTime = findHoldingTime();
    currentTime_ += holdingTime;
    return holdingTime;
}

double MultiTFMarkovChain::runOffBindingCycle(float onBindingTime, bool record, int iteration,
                                             ClusterWashoutRecorder* clusters) {
    const double bindingEndTime = beginWashout(onBindingTime, record);
    if (clusters) clusters->begin(iteration, currentChain_, bindingEndTime, currentOccupancy_);
    while (currentOccupancy_ > 0) {
        // Retain censored results for a stalled cycle, then preserve the
        // original simulation error from advanceWashoutClock().
        if (clusters && totalExitRate_ <= 0) {
            clusters->finish(currentChain_, currentTime_, currentOccupancy_, false);
        }
        advanceWashoutClock();
        if (clusters) clusters->beforeEdit(currentChain_, currentTime_);
        const auto event = applyNextEvent(record);
        if (clusters) clusters->observe(event, currentTime_);
    }
    if (clusters) clusters->finish(currentChain_, currentTime_, currentOccupancy_, true);
    if (record) history_->markers.push_back({history_->times.size(), currentTime_, "empty"});
    return currentTime_ - bindingEndTime;
}

void MultiTFMarkovChain::parallelOffBindingTest(float onBindingTime, int iterations, int numThreads,
                                               RecordingMode mode, std::optional<int> numFullTrajectories,
                                               const ClusterTrackingConfig& clusters) {
    if (!std::isfinite(onBindingTime) || onBindingTime < 0.0f) {
        throw std::invalid_argument("On-binding time must be finite and nonnegative.");
    }
    const int fullCount = fullTrajectoryCount(iterations, mode, numFullTrajectories);
    if (numThreads <= 0) {
        throw std::invalid_argument("Threads must be positive.");
    }
    if (iterations == 0) {
        runOffBindingTest(onBindingTime, 0, mode, numFullTrajectories, clusters);
        return;
    }
#ifndef _OPENMP
    throw std::runtime_error("parallelOffBindingTest requires an OpenMP build.");
#else
    ClusterWashoutRecorder::validate(clusters, iterations);
    struct Worker {
        std::unique_ptr<SubChainTopo> topology;
        std::unique_ptr<MultiTFMarkovChain> chain;
        std::exception_ptr error;
        std::optional<ClusterWashoutRecorder> recorder;
        std::size_t eventOffset = 0;
        double timeOffset = 0;
    };

    clearTrajectory(); // Release an unshared previous history before allocating worker buffers.
    auto durations = std::make_shared<std::vector<double>>(iterations);
    const bool nonemptyStart = currentOccupancy_ > 0;
    const int firstParallelIteration = nonemptyStart ? 1 : 0;
    const int workerCount = std::min(numThreads, std::max(1, iterations - firstParallelIteration));
    std::vector<Worker> workers(workerCount);
    const auto publishClusters = [&] {
        if (!clusters.enabled) return;
        auto result = makeClusterResult(clusters);
        for (auto& worker : workers) {
            if (worker.recorder) worker.recorder->mergeInto(*result);
        }
        ClusterWashoutRecorder::finalize(*result);
        clusterResults_ = std::move(result);
    };
    auto seedSource = rng_;
    const auto seedWord1 = seedSource();
    const auto seedWord2 = seedSource();
    const auto initializeWorker = [&](int id) {
        auto& worker = workers[id];
        worker.topology = topo_.clone();
        if (!worker.topology) {
            throw std::logic_error("Topology clone returned null.");
        }
        if (id == 0 && nonemptyStart) {
            std::vector<State> initialStates;
            initialStates.reserve(length_);
            for (const auto& subChain : currentChain_) {
                initialStates.push_back(subChain->getCurrentState());
            }
            worker.chain.reset(new MultiTFMarkovChain(length_, *worker.topology, initialStates, sequence, false));
            worker.chain->rng_ = rng_;
        } else {
            worker.chain.reset(new MultiTFMarkovChain(length_, *worker.topology, sequence, false));
            std::seed_seq seed{seedWord1, seedWord2, static_cast<std::mt19937::result_type>(id)};
            worker.chain->rng_.seed(seed);
        }
        if (clusters.enabled) {
            worker.recorder.emplace(clusters, worker.chain->getProteinWidths(), worker.chain->getNumSides());
        }
    };

    const auto simulateIteration = [&](Worker& worker, int iteration) {
        (*durations)[iteration] = worker.chain->runOffBindingCycle(
            onBindingTime, iteration < fullCount, iteration, worker.recorder ? &*worker.recorder : nullptr);
    };
    if (nonemptyStart) {
        try {
            initializeWorker(0);
            simulateIteration(workers[0], 0);
        } catch (...) {
            publishClusters();
            throw;
        }
    }

    int actualWorkers = 1;
    if (firstParallelIteration < iterations) {
        #pragma omp parallel num_threads(workerCount)
        {
            // Clone serially so custom clone implementations need no concurrent access.
            #pragma omp single
            {
                actualWorkers = omp_get_num_threads();
                for (int id = firstParallelIteration; id < actualWorkers; ++id) {
                    try {
                        initializeWorker(id);
                    } catch (...) {
                        workers[id].error = std::current_exception();
                    }
                }
            }

            auto& worker = workers[omp_get_thread_num()];
            // Contiguous fixed blocks preserve logical order and RNG assignments across modes.
            #pragma omp for schedule(static)
            for (int iteration = firstParallelIteration; iteration < iterations; ++iteration) {
                if (!worker.error) {
                    try {
                        simulateIteration(worker, iteration);
                    } catch (...) {
                        worker.error = std::current_exception();
                    }
                }
            }
        }
    }

    std::size_t eventCount = 0;
    double totalTime = 0;
    publishClusters();
    for (auto& worker : workers) {
        if (worker.error) {
            std::rethrow_exception(worker.error);
        }
        if (worker.chain) {
            worker.eventOffset = eventCount;
            worker.timeOffset = totalTime;
            eventCount += worker.chain->history_->events.size();
            appliedEvents_ += worker.chain->appliedEvents_;
            totalTime += worker.chain->currentTime_;
        }
    }

    auto& merged = *workers.front().chain;
    if (fullCount > 0) {
        // Flatten one column at a time and release its source buffers immediately.
        // A prefix contained in worker 0 requires no copies.
        const auto mergeColumn = [&](auto member, std::size_t size, auto append) {
            auto& destination = merged.history_.get()->*member;
            destination.reserve(size);
            for (int id = 1; id < workerCount; ++id) {
                auto& worker = workers[id];
                if (!worker.chain) continue;
                auto& source = worker.chain->history_.get()->*member;
                if (!source.empty()) {
                    append(destination, source, worker);
                    using Column = std::decay_t<decltype(source)>;
                    Column{}.swap(source);
                }
            }
        };
        mergeColumn(&TrajectoryData::events, eventCount, [](auto& dst, auto& src, const Worker&) {
            dst.insert(dst.end(), src.begin(), src.end());
        });
        mergeColumn(&TrajectoryData::times, eventCount, [](auto& dst, auto& src, const Worker& worker) {
            for (double time : src) dst.push_back(worker.timeOffset + time);
        });
        mergeColumn(&TrajectoryData::occupancy, eventCount + 1, [](auto& dst, auto& src, const Worker&) {
            dst.insert(dst.end(), src.begin() + 1, src.end());
        });
        mergeColumn(&TrajectoryData::markers, static_cast<std::size_t>(fullCount) * 2,
                    [](auto& dst, auto& src, const Worker& worker) {
            for (auto marker : src) {
                marker.eventCount += worker.eventOffset;
                marker.time += worker.timeOffset;
                dst.push_back(marker);
            }
        });
    }

    for (int i = 0; i < length_; ++i) {
        currentChain_[i]->currentState = merged.currentChain_[i]->getCurrentState();
    }
    rng_ = merged.rng_;
    history_.swap(merged.history_);
    currentTime_ = totalTime;
    currentOccupancy_ = merged.currentOccupancy_;
    washoutDurations_ = std::move(durations);
    washoutWorkers_ = actualWorkers;
    offBindingRun_ = true;
    onBindingTime_ = onBindingTime;
#endif
}

void MultiTFMarkovChain::resetTrajectory() {
    clearTrajectory();
    captureInitialState();
}

void MultiTFMarkovChain::clearTrajectory() {
    history_ = std::make_shared<TrajectoryData>();
    washoutDurations_.reset();
    clusterResults_.reset();
    appliedEvents_ = 0;
    washoutWorkers_ = 0;
    currentOccupancy_ = countBoundMolecules();
    offBindingRun_ = false;
    onBindingTime_ = 0.0;
    observationTime_ = 0.0;
    currentTime_ = 0;
}

void MultiTFMarkovChain::captureInitialState() {
    history_->initialState = getCurrentState();
    history_->occupancy.push_back(currentOccupancy_);
}

void MultiTFMarkovChain::requireTrajectory() const {
    if (history_->occupancy.empty()) {
        throw std::logic_error("No full trajectory was recorded for this run.");
    }
}

std::vector<PhysicalCluster> MultiTFMarkovChain::detectClusters() const {
    std::vector<State> sites;
    sites.reserve(length_);
    for (const auto& site : currentChain_) sites.push_back(site->getCurrentState());
    return ClusterDetector::detect(sites, getProteinWidths(), getNumSides());
}

std::vector<int> MultiTFMarkovChain::getCurrentState() const {
    std::vector<int> result;
    result.reserve(length_);
    const int sides = getNumSides();
    const int proteins = getNumProteins();
    for (const auto& site : currentChain_) {
        const auto& state = site->getCurrentState();
        result.push_back(state.isOccupied() ? 0 : state.getStateID(sides, proteins));
    }
    return result;
}

std::vector<int> MultiTFMarkovChain::getProteinWidths() const {
    std::vector<int> widths;
    widths.reserve(getNumProteins());
    for (int i = 0; i < getNumProteins(); ++i) widths.push_back(topo_.getProteinWidth(i));
    return widths;
}

PastEvent MultiTFMarkovChain::applyNextEvent(bool record) {
    std::uniform_real_distribution<double> dist(0.0, totalExitRate_);
    double threshold = dist(rng_);
    selectedSubChainIndex_ = selectSubChainFromTree(threshold);
    if (selectedSubChainIndex_ < 0) {
        throw std::runtime_error("selectSubChain failed (threshold out of range?)");
    }

    Edit nextEdit = currentChain_[selectedSubChainIndex_]->findNextEdit(threshold, currentChain_, sequence);
    applyEdit(nextEdit);
    updateExitRates(selectedSubChainIndex_, topo_.getProteinWidth(nextEdit.protein - 1));

    if (nextEdit.type == EditType::BIND_NS) {
        ++currentOccupancy_;
    } else if (nextEdit.type == EditType::UNBIND_NS) {
        --currentOccupancy_;
    }
    const PastEvent event{selectedSubChainIndex_, nextEdit};
    ++appliedEvents_;
    if (record) {
        history_->times.push_back(currentTime_);
        history_->events.push_back(event);
        history_->occupancy.push_back(currentOccupancy_);
    }
    return event;
}

void MultiTFMarkovChain::writeToCSV(const std::string& filename, double runTime) const {
    requireTrajectory();
    if (getNumFullTrajectories() < getNumSimulatedIterations()) runTime = getRecordedRuntime();
    std::ofstream out(filename);

    if (!out) {
        throw std::runtime_error("Failed to open CSV file: " + filename);
    }

    // Header
   // out << "time,index,edit_type,protein,side\n";
   out << "time,index,edit,protein,side,length=" << length_
    << ",num_sides=" << topo_.getNumSides() << ",num_proteins=" << topo_.getNumProteins() << ",runTime=" << runTime << "\n";

    for (size_t i = 0; i < history_->times.size(); ++i) {
        const auto& ev = history_->events[i];

        out << std::fixed << std::setprecision(10) << history_->times[i] << ","
            << ev.index << ","
            //<< static_cast<int>(ev.edit.type) << ","
            << ev.edit.typeAsString() << ","
            << ev.edit.protein << ","
            << ev.edit.strandSide << "\n";
    }

    out.close();

    std::cout << "Done. Wrote CSV to: " << filename << "\n";

}

void MultiTFMarkovChain::exportOccupancy(const std::string& filename) const {
    requireTrajectory();
    std::ofstream out(filename);

    if (!out) {
        throw std::runtime_error("Failed to open occupancy CSV file: " + filename);
    }

    out << std::setprecision(17) << "time,occupancy,phase,length=" << length_;
    if (offBindingRun_) {
        out << ",onBindingTime=" << onBindingTime_;
    }
    out << "\n";

    auto marker = history_->markers.begin();
    for (std::size_t i = 0; i < history_->occupancy.size(); ++i) {
        const double time = i == 0 ? 0.0 : history_->times[i - 1];
        out << time << "," << history_->occupancy[i] << ",\n";
        while (marker != history_->markers.end() && marker->eventCount == i) {
            out << marker->time << "," << history_->occupancy[i] << "," << marker->phase << "\n";
            ++marker;
        }
    }

    std::cout << "Done. Wrote occupancy CSV to: " << filename << "\n";
}
