/**
 * @file improvements.cpp
 * @brief Lab 9, tuning experiment 2: improvement schemes of the hybrid evolutionary algorithm.
 *
 * Baseline: the best version of operators_grid.cpp, OX + segment exchange mutation (strength 1, p = 0.5), uniform
 * selection, steady state replacement of the worst member, population 20, LS on every offspring. Each other version
 * changes one thing:
 *  - population size 10 / 40,
 *  - tournament selection (size 2),
 *  - crowding replacement (the offspring replaces the most similar worse member),
 *  - restart after 2000 / 10000 offspring without a new best solution (the best member is kept),
 *  - mixed recombination (OX or common subpaths, chosen at random for each offspring),
 *  - operator 2 (repair) + double bridge mutation (p = 0.5): deterministic vs randomised repair (RCL 3),
 *  - combinations of the diversity schemes that helped: population 40 + crowding, crowding + restart 2000.
 *
 * Build and run from the repository root:
 *   g++ -std=c++17 -O2 -Wall -Wextra src/lab_9/improvements.cpp -o build/lab_9_improvements.exe
 *   ./build/lab_9_improvements.exe                  time limit = average MSLS time (as ILS / LNS)
 *   ./build/lab_9_improvements.exe --time-ms 2000   time limit = 2 s
 *
 * Result: data/lab_9/results/improvements_msls.csv / improvements_<N>ms.csv
 */

#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "experiment.hpp"

#include "../utils/performance/high_performance.hpp"

std::vector<method_t> make_methods() {
    const auto uniform = std::make_shared<UniformSelection>();
    const auto steady = std::make_shared<SteadyStateReplacement>();
    const auto crowding = std::make_shared<CrowdingReplacement>();
    const auto ox = std::make_shared<OrderCrossover>();
    const auto segment_exchange = std::make_shared<PerturbationMutation>(PerturbationType::SEGMENT_EXCHANGE, 1, 0.5);
    const auto double_bridge = std::make_shared<PerturbationMutation>(PerturbationType::DOUBLE_BRIDGE, 1, 0.5);
    const auto mixed = std::make_shared<MixedRecombination>(
        std::vector<std::shared_ptr<Recombination>>{ox, std::make_shared<CommonSubpathsRecombination>()});

    return {
        make_method(ox, segment_exchange),  // baseline
        make_method(ox, segment_exchange, config(10)),
        make_method(ox, segment_exchange, config(40)),
        make_method(ox, segment_exchange, config(), std::make_shared<TournamentSelection>(2), steady),
        make_method(ox, segment_exchange, config(), uniform, crowding),
        make_method(ox, segment_exchange, config(20, 2000)),
        make_method(ox, segment_exchange, config(20, 10000)),
        make_method(mixed, segment_exchange),
        make_method(std::make_shared<RepairRecombination>(1), double_bridge),
        make_method(std::make_shared<RepairRecombination>(3), double_bridge),
        make_method(ox, segment_exchange, config(40), uniform, crowding),
        make_method(ox, segment_exchange, config(20, 2000), uniform, crowding),
    };
}

int main(int argc, char** argv) {
    std::cout << "Performance setup: " << request_high_performance() << '\n';
    const long long time_ms = time_ms_argument(argc, argv);
    const std::vector<instance_t> instances = load_instances(time_ms);
    const std::vector<method_t> methods = make_methods();
    const auto stats = run_all(methods, instances);
    std::filesystem::create_directories("data/lab_9/results");
    const std::string suffix = time_ms > 0 ? std::to_string(time_ms) + "ms" : std::string("msls");
    write_statistics("data/lab_9/results/improvements_" + suffix + ".csv", methods, instances, stats);
    return 0;
}
