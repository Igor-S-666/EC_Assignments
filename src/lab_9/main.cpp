/**
 * @file main.cpp
 * @brief Lab 9: hybrid evolutionary algorithm (HEA), the final experiment.
 *
 * All versions: steady state, uniform parent selection, no copies in the population, population 20 unless stated.
 * Required versions:
 *  - HEA_common_subpaths_LS - recombination operator 1, local search on every offspring,
 *  - HEA_repair_LS          - recombination operator 2, local search on every offspring,
 *  - HEA_repair_noLS        - recombination operator 2, no local search after recombination.
 * The 8 best versions of the tuning experiments (operators_grid.cpp, improvements.cpp), all with order crossover
 * (OX) and local search on every offspring:
 *  - no mutation; segment exchange mutation (strength 1) with probability 0.1 / 0.5,
 *  - with the 0.5 mutation: population 40; crowding replacement; restart after 2000 offspring without a new best;
 *    crowding + population 40; crowding + restart.
 * NUMBER_OF_RUNS runs per instance each, time limit = the average MSLS time of the instance (lab 6), as for ILS and
 * LNS. Option --time-ms N: time limit of N ms instead (results then go to results/statistics_<N>ms.csv only).
 *
 * Results:
 *  data/lab_9/output/<instance>_<method>.txt   best solution of each method
 *  data/lab_9/results/statistics.csv           objective, time, offspring and restart statistics
 *  data/lab_9/results/runs.csv                 every single run (objective, time, offspring)
 */

#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "experiment.hpp"

#include "../utils/performance/high_performance.hpp"

std::vector<method_t> make_methods() {
    const auto none = std::make_shared<NoMutation>();
    const auto ox = std::make_shared<OrderCrossover>();
    auto segment_exchange = [](double p) {
        return std::make_shared<PerturbationMutation>(PerturbationType::SEGMENT_EXCHANGE, 1, p);
    };
    const auto mutation = segment_exchange(0.5);
    const auto uniform = std::make_shared<UniformSelection>();
    const auto crowding = std::make_shared<CrowdingReplacement>();

    return {
        // required
        make_method(std::make_shared<CommonSubpathsRecombination>(), none),
        make_method(std::make_shared<RepairRecombination>(), none),
        make_method(std::make_shared<RepairRecombination>(), none, config(20, 0, false)),
        // best
        make_method(ox, none),
        make_method(ox, segment_exchange(0.1)),
        make_method(ox, mutation),
        make_method(ox, mutation, config(40)),
        make_method(ox, mutation, config(), uniform, crowding),
        make_method(ox, mutation, config(20, 2000)),
        make_method(ox, mutation, config(40), uniform, crowding),
        make_method(ox, mutation, config(20, 2000), uniform, crowding),
    };
}

int main(int argc, char** argv) {
    std::cout << "Performance setup: " << request_high_performance() << '\n';
    const long long time_ms = time_ms_argument(argc, argv);
    const std::vector<instance_t> instances = load_instances(time_ms);
    const std::vector<method_t> methods = make_methods();

    const std::string output_dir = "data/lab_9/output";
    const std::string results_dir = "data/lab_9/results";
    std::filesystem::create_directories(output_dir);
    std::filesystem::create_directories(results_dir);

    std::ofstream runs;
    if (time_ms <= 0) {
        runs.open(results_dir + "/runs.csv");
        if (!runs) throw std::runtime_error("Could not open runs.csv");
        runs << "instance;method;run;objective;time(microsec);iterations\n";
    }
    const auto stats = run_all(methods, instances, [&](std::size_t k, std::size_t d, int run, const hea_result& r) {
        if (runs.is_open()) {
            runs << instances[d].name << ';' << methods[k].name << ';' << run + 1 << ';' << r.best.total_weight
                 << ';' << r.elapsed_microseconds << ';' << r.iterations << '\n';
        }
    });

    const std::string suffix = time_ms > 0 ? "_" + std::to_string(time_ms) + "ms" : "";
    write_statistics(results_dir + "/statistics" + suffix + ".csv", methods, instances, stats);
    if (time_ms <= 0) {
        LocalSearchSteepestFast saver(SEED);
        for (std::size_t d = 0; d < instances.size(); ++d) {
            for (std::size_t k = 0; k < methods.size(); ++k) {
                saver.save_result_to_file(stats[k][d].best,
                                          output_dir + "/" + instances[d].name + "_" + methods[k].name + ".txt",
                                          instances[d].input_file);
            }
        }
    }
    std::cout << "All experiments completed. All solutions passed the solution checker.\n";
    return 0;
}
