// MultiTFMarkovChain.cpp
#include "MultiTFMarkovChain.h"
#include "FenwickTree.h"
#include <iostream>
#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <exception>

#ifdef _OPENMP
#include <omp.h>
#endif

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

    int bottom = editHeadIndex - largestWidth - largestRadius;
    int top = editHeadIndex + proteinWidth + largestRadius;

    if (bottom < 0) {
        bottom = 0;
    }

    if (top > length_) {
        top = length_;
    }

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
    : topo_(topo),
      length_(length),
      sequence(std::move(sequence)),
      pastOccupancy_(),
      currentTime_(0),
      pastEvents_(),
      pastTimes_(),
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
        pastOccupancy_.push_back(countBoundMolecules());
      }

MultiTFMarkovChain::MultiTFMarkovChain(int length, const SubChainTopo& topo,
                                       const std::vector<State>& initialStates, std::vector<float> sequence)
    : topo_(topo),
      length_(length),
      sequence(std::move(sequence)),
      pastOccupancy_(),
      currentTime_(0),
      pastEvents_(),
      pastTimes_(),
      subChainExitRates_(),
      totalExitRate_(0.0),
      rng_(std::random_device{}())
      {
        validateSequence();
        if (initialStates.size() != static_cast<size_t>(length)) {
            throw std::invalid_argument("Initial chain size does not match specified length.");
        }

        currentChain_.reserve(length_);

        for (int i = 0; i < length_; ++i) {
            currentChain_.push_back(
                std::make_unique<SubChain>(
                    topo_,
                    i,
                    initialStates[i]
                )
            );
        }

        initializeExitRates();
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
    resetTrajectory();
    initializeExitRates();
    while (currentTime_ < runTime) {
        const double nextEventTime = currentTime_ + findHoldingTime();
        if (nextEventTime > runTime) {
            break;
        }
        currentTime_ = nextEventTime;
        applyNextEvent();
    }
}

void MultiTFMarkovChain::runOffBindingTest(float onBindingTime, int iterations) {
    if (!std::isfinite(onBindingTime) || onBindingTime < 0.0f) {
        throw std::invalid_argument("On-binding time must be finite and nonnegative.");
    }
    if (iterations < 0) {
        throw std::invalid_argument("Number of iterations must be nonnegative.");
    }

    resetTrajectory();
    offBindingRun_ = true;
    onBindingTime_ = onBindingTime;
    if (iterations == 0) {
        return;
    }
    std::vector<bool> originalBindingFlags;
    for (int i = 0; i < topo_.getNumProteins(); ++i) {
        originalBindingFlags.push_back(topo_.getProteinForSubChain(i)->getNoOnBinding());
    }
    const auto restoreBindingFlags = [&] {
        for (int i = 0; i < topo_.getNumProteins(); ++i) {
            topo_.setNoOnBinding(i, originalBindingFlags[i]);
        }
    };

    try {
        for (int iteration = 0; iteration < iterations; ++iteration) {
            std::cout << "Off-binding test iteration " << (iteration + 1) << "/" << iterations << "\n";
            runOffBindingCycle(onBindingTime);
        }
    } catch (...) {
        restoreBindingFlags();
        throw;
    }
    restoreBindingFlags();
}

void MultiTFMarkovChain::runOffBindingCycle(float onBindingTime) {
    topo_.setNoOnBinding(false);
    initializeExitRates();
    const double bindingEndTime = currentTime_ + onBindingTime;
    while (currentTime_ < bindingEndTime && totalExitRate_ > 0.0) {
        const double nextEventTime = currentTime_ + findHoldingTime();
        if (nextEventTime >= bindingEndTime) {
            break;
        }
        currentTime_ = nextEventTime;
        applyNextEvent();
    }
    currentTime_ = bindingEndTime;

    topo_.setNoOnBinding(true);
    initializeExitRates();
    occupancyMarkers_.push_back({pastTimes_.size(), currentTime_, "binding_off"});
    while (pastOccupancy_.back() > 0) {
        if (totalExitRate_ <= 0.0) {
            throw std::runtime_error("Cannot empty the chain: bound molecules remain with zero exit rate.");
        }
        currentTime_ += findHoldingTime();
        applyNextEvent();
    }
    occupancyMarkers_.push_back({pastTimes_.size(), currentTime_, "empty"});
}

void MultiTFMarkovChain::parallelOffBindingTest(float onBindingTime, int iterations, int numThreads) {
    if (!std::isfinite(onBindingTime) || onBindingTime < 0.0f) {
        throw std::invalid_argument("On-binding time must be finite and nonnegative.");
    }
    if (iterations < 0 || numThreads <= 0) {
        throw std::invalid_argument("Iterations must be nonnegative and threads must be positive.");
    }
    if (iterations == 0) {
        runOffBindingTest(onBindingTime, 0);
        return;
    }
#ifndef _OPENMP
    throw std::runtime_error("parallelOffBindingTest requires an OpenMP build.");
#else
    struct Worker {
        std::unique_ptr<SubChainTopo> topology;
        std::unique_ptr<MultiTFMarkovChain> chain;
        std::exception_ptr error;
    };

    const bool nonemptyStart = countBoundMolecules() > 0;
    const int firstParallelIteration = nonemptyStart ? 1 : 0;
    const int workerCount = std::min(numThreads, std::max(1, iterations - firstParallelIteration));
    std::vector<Worker> workers(workerCount);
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
            worker.chain = std::make_unique<MultiTFMarkovChain>(length_, *worker.topology, initialStates, sequence);
            worker.chain->rng_ = rng_;
        } else {
            worker.chain = std::make_unique<MultiTFMarkovChain>(length_, *worker.topology, sequence);
            std::seed_seq seed{seedWord1, seedWord2, static_cast<std::mt19937::result_type>(id)};
            worker.chain->rng_.seed(seed);
        }
        worker.chain->resetTrajectory();
    };

    if (nonemptyStart) {
        initializeWorker(0);
        workers[0].chain->runOffBindingCycle(onBindingTime);
    }

    if (firstParallelIteration < iterations) {
        #pragma omp parallel num_threads(workerCount)
        {
            // Clone serially so custom clone implementations need no concurrent access.
            #pragma omp single
            {
                for (int id = firstParallelIteration; id < omp_get_num_threads(); ++id) {
                    try {
                        initializeWorker(id);
                    } catch (...) {
                        workers[id].error = std::current_exception();
                    }
                }
            }

            auto& worker = workers[omp_get_thread_num()];
            #pragma omp for schedule(dynamic, 1)
            for (int iteration = firstParallelIteration; iteration < iterations; ++iteration) {
                if (!worker.error) {
                    try {
                        worker.chain->runOffBindingCycle(onBindingTime);
                    } catch (...) {
                        worker.error = std::current_exception();
                    }
                }
            }
        }
    }

    std::size_t eventCount = 0;
    std::size_t markerCount = 0;
    for (const auto& worker : workers) {
        if (worker.error) {
            std::rethrow_exception(worker.error);
        }
        if (worker.chain) {
            eventCount += worker.chain->pastEvents_.size();
            markerCount += worker.chain->occupancyMarkers_.size();
        }
    }

    auto& merged = *workers.front().chain;
    merged.pastEvents_.reserve(eventCount);
    merged.pastTimes_.reserve(eventCount);
    merged.pastOccupancy_.reserve(eventCount + 1);
    merged.occupancyMarkers_.reserve(markerCount);
    for (int id = 1; id < workerCount; ++id) {
        auto& worker = workers[id];
        if (!worker.chain) {
            continue;
        }
        const auto& chunk = *worker.chain;
        const auto eventOffset = merged.pastEvents_.size();
        const double timeOffset = merged.currentTime_;
        merged.pastEvents_.insert(merged.pastEvents_.end(), chunk.pastEvents_.begin(), chunk.pastEvents_.end());
        for (double time : chunk.pastTimes_) {
            merged.pastTimes_.push_back(timeOffset + time);
        }
        merged.pastOccupancy_.insert(merged.pastOccupancy_.end(),
                                    chunk.pastOccupancy_.begin() + 1, chunk.pastOccupancy_.end());
        for (auto marker : chunk.occupancyMarkers_) {
            marker.eventCount += eventOffset;
            marker.time += timeOffset;
            merged.occupancyMarkers_.push_back(marker);
        }
        merged.currentTime_ += chunk.currentTime_;
        worker.chain.reset();
    }

    for (int i = 0; i < length_; ++i) {
        currentChain_[i]->currentState = merged.currentChain_[i]->getCurrentState();
    }
    rng_ = merged.rng_;
    pastEvents_.swap(merged.pastEvents_);
    pastTimes_.swap(merged.pastTimes_);
    pastOccupancy_.swap(merged.pastOccupancy_);
    occupancyMarkers_.swap(merged.occupancyMarkers_);
    currentTime_ = merged.currentTime_;
    offBindingRun_ = true;
    onBindingTime_ = onBindingTime;
#endif
}

void MultiTFMarkovChain::resetTrajectory() {
    pastEvents_.clear();
    pastTimes_.clear();
    pastOccupancy_.clear();
    pastOccupancy_.push_back(countBoundMolecules());
    occupancyMarkers_.clear();
    offBindingRun_ = false;

    currentTime_ = 0;
}

void MultiTFMarkovChain::applyNextEvent() {
    std::uniform_real_distribution<double> dist(0.0, totalExitRate_);
    double threshold = dist(rng_);
    selectedSubChainIndex_ = selectSubChainFromTree(threshold);
    if (selectedSubChainIndex_ < 0) {
        throw std::runtime_error("selectSubChain failed (threshold out of range?)");
    }

    Edit nextEdit = currentChain_[selectedSubChainIndex_]->findNextEdit(threshold, currentChain_, sequence);
    applyEdit(nextEdit);
    updateExitRates(selectedSubChainIndex_, topo_.getProteinWidth(nextEdit.protein - 1));

    pastTimes_.push_back(currentTime_);
    pastEvents_.push_back(PastEvent{selectedSubChainIndex_, nextEdit});

    int occupancy = pastOccupancy_.back();
    if (nextEdit.type == EditType::BIND_NS) {
        ++occupancy;
    } else if (nextEdit.type == EditType::UNBIND_NS) {
        --occupancy;
    }
    pastOccupancy_.push_back(occupancy);
}

void MultiTFMarkovChain::writeToCSV(const std::string& filename, double runTime) const {
    std::ofstream out(filename);

    if (!out) {
        throw std::runtime_error("Failed to open CSV file: " + filename);
    }

    // Header
   // out << "time,index,edit_type,protein,side\n";
   out << "time,index,edit,protein,side,length=" << length_
    << ",num_sides=" << topo_.getNumSides() << ",num_proteins=" << topo_.getNumProteins() << ",runTime=" << runTime << "\n";

    for (size_t i = 0; i < pastTimes_.size(); ++i) {
        const auto& ev = pastEvents_[i];

        out << std::fixed << std::setprecision(10) << pastTimes_[i] << ","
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
    std::ofstream out(filename);

    if (!out) {
        throw std::runtime_error("Failed to open occupancy CSV file: " + filename);
    }

    out << std::setprecision(17) << "time,occupancy,phase,length=" << length_;
    if (offBindingRun_) {
        out << ",onBindingTime=" << onBindingTime_;
    }
    out << "\n";

    auto marker = occupancyMarkers_.begin();
    for (std::size_t i = 0; i < pastOccupancy_.size(); ++i) {
        const double time = i == 0 ? 0.0 : pastTimes_[i - 1];
        out << time << "," << pastOccupancy_[i] << ",\n";
        while (marker != occupancyMarkers_.end() && marker->eventCount == i) {
            out << marker->time << "," << pastOccupancy_[i] << "," << marker->phase << "\n";
            ++marker;
        }
    }

    std::cout << "Done. Wrote occupancy CSV to: " << filename << "\n";
}
