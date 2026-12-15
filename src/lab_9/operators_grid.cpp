/**
 * @file operators_grid.cpp
 * @brief Lab 9, tuning experiment 1: recombination operators x mutations.
 *
 * Recombination: operator 1 (common subpaths), operator 2 (repair), order crossover (OX), edge recombination (ERX),
 * all with local search on every offspring (plus operator 2 without it), each without mutation and with each of the
 * 3 best ILS perturbations of lab 6 (double bridge, segment relocation, segment exchange; strength 1) applied with
 * probability 0.1 or 0.5. Population 20, uniform selection, steady state replacement. Time limit: average MSLS time
 * (or --time-ms N).
 *
 * Build and run from the repository root:
 *   g++ -std=c++17 -O2 -Wall -Wextra src/lab_9/operators_grid.cpp -o build/lab_9_operators_grid.exe
 *   ./build/lab_9_operators_grid.exe
 *
 * Result: data/lab_9/results/operators_grid.csv (or operators_grid_<N>ms.csv)
 */

#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "experiment.hpp"

#include "../utils/performance/high_performance.hpp"

const std::vector<PerturbationType> MUTATIONS = {
    PerturbationType::DOUBLE_BRIDGE, PerturbationType::SEGMENT_RELOCATION, PerturbationType::SEGMENT_EXCHANGE};
const std::vector<double> MUTATION_PROBABILITIES = {0.1, 0.5};

std::vector<method_t> make_methods() {
    const auto none = std::make_shared<NoMutation>();
    const std::vector<std::shared_ptr<Recombination>> recombinations = {
        std::make_shared<CommonSubpathsRecombination>(), std::make_shared<RepairRecombination>(),
        std::make_shared<OrderCrossover>(), std::make_shared<EdgeRecombination>()};
    std::vector<method_t> methods;
    for (const auto& recombination : recombinations) methods.push_back(make_method(recombination, none));
    methods.push_back(make_method(std::make_shared<RepairRecombination>(), none, config(20, 0, false)));
    for (const auto& recombination : recombinations) {
        for (const PerturbationType type : MUTATIONS) {
            for (const double p : MUTATION_PROBABILITIES) {
                methods.push_back(make_method(recombination, std::make_shared<PerturbationMutation>(type, 1, p)));
            }
        }
    }
    return methods;
}

int main(int argc, char** argv) {
    std::cout << "Performance setup: " << request_high_performance() << '\n';
    const long long time_ms = time_ms_argument(argc, argv);
    const std::vector<instance_t> instances = load_instances(time_ms);
    const std::vector<method_t> methods = make_methods();
    const auto stats = run_all(methods, instances);
    std::filesystem::create_directories("data/lab_9/results");
    const std::string suffix = time_ms > 0 ? "_" + std::to_string(time_ms) + "ms" : "";
    write_statistics("data/lab_9/results/operators_grid" + suffix + ".csv", methods, instances, stats);
    return 0;
}
