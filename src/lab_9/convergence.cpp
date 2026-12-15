/**
 * @file convergence.cpp
 * @brief Lab 9, additional experiment: how the best solution of the hybrid evolutionary algorithm improves with the
 * number of offspring and with time, compared with ILS under the same, longer time limit.
 *
 * Methods: OX + segment exchange mutation (p = 0.5) with the default population (20, steady state), with crowding +
 * population 40 and with crowding + restart after 2000 offspring; ILS with double bridge (strength 4, the best ILS
 * of lab 6 on TSPA). NUMBER_OF_RUNS runs per instance with a time limit of 2 s (--time-ms N to change it), the same
 * seeds and interleaving as the main experiment. Every run records each improvement of the best solution (HEA: also
 * while the initial population is built, as iteration 0; ILS: the initial local optimum), plus a final point.
 *
 * Build and run from the repository root:
 *   g++ -std=c++17 -O2 -Wall -Wextra src/lab_9/convergence.cpp -o build/lab_9_convergence.exe
 *   ./build/lab_9_convergence.exe [--time-ms 2000]
 *   uv run src/utils/plotting/plot_convergence.py data/lab_9 --no-show
 *
 * Result: data/lab_9/results/convergence.csv (instance;method;run;iteration;time(microsec);objective)
 */

#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../lab_6/algorithms/ils.hpp"
#include "experiment.hpp"

#include "../utils/performance/high_performance.hpp"

constexpr int ILS_STRENGTH = 4;  // as in lab 6

int main(int argc, char** argv) {
    std::cout << "Performance setup: " << request_high_performance() << '\n';
    long long time_ms = time_ms_argument(argc, argv);
    if (time_ms <= 0) time_ms = 2000;
    const std::vector<instance_t> instances = load_instances(time_ms);

    const auto ox = std::make_shared<OrderCrossover>();
    const auto mutation = std::make_shared<PerturbationMutation>(PerturbationType::SEGMENT_EXCHANGE, 1, 0.5);
    const auto uniform = std::make_shared<UniformSelection>();
    const auto crowding = std::make_shared<CrowdingReplacement>();
    const std::vector<method_t> methods = {
        make_method(ox, mutation),
        make_method(ox, mutation, config(40), uniform, crowding),
        make_method(ox, mutation, config(20, 2000), uniform, crowding),
    };
    const std::string ils_name = "ILS_double_bridge";
    const std::size_t method_count = methods.size() + 1;  // + ILS (last)

    const std::string output = "data/lab_9/results/convergence.csv";
    std::filesystem::create_directories("data/lab_9/results");
    std::ofstream out(output);
    if (!out) throw std::runtime_error("Could not open " + output);
    out << "instance;method;run;iteration;time(microsec);objective\n";

    std::vector<std::vector<LocalSearchSteepestFast>> local_searches(
        method_count, std::vector<LocalSearchSteepestFast>(instances.size(), LocalSearchSteepestFast(SEED)));

    for (int run = 0; run < NUMBER_OF_RUNS; ++run) {
        std::cout << "Run " << run + 1 << '/' << NUMBER_OF_RUNS << "...\n";
        const unsigned seed = SEED + static_cast<unsigned>(run);
        for (std::size_t k = 0; k < method_count; ++k) {
            for (std::size_t d = 0; d < instances.size(); ++d) {
                const instance_t& inst = instances[d];
                std::vector<progress_point> progress;
                algorithm_result best;
                int iterations = 0;
                long long elapsed = 0;
                std::string name;
                if (k < methods.size()) {
                    const method_t& m = methods[k];
                    HybridEvolutionary hea(local_searches[k][d], *m.selection, *m.recombination, *m.replacement,
                                           *m.mutation);
                    const hea_result r = hea.run(inst.data, inst.time_limit, m.config, seed, &progress);
                    best = r.best, iterations = r.iterations, elapsed = r.elapsed_microseconds, name = m.name;
                } else {
                    ILS ils(local_searches[k][d]);
                    const ils_result r = ils.run(inst.data, inst.time_limit, PerturbationType::DOUBLE_BRIDGE,
                                                 ILS_STRENGTH, seed, &progress);
                    best = r.best, iterations = r.local_search_runs - 1, elapsed = r.elapsed_microseconds;
                    name = ils_name;
                }
                validate(inst.data, best, inst.name + " " + name);
                progress.push_back({iterations, elapsed, best.total_weight});  // end of the run
                for (const progress_point& p : progress) {
                    out << inst.name << ';' << name << ';' << run + 1 << ';' << p.iteration << ';' << p.microseconds
                        << ';' << p.objective << '\n';
                }
                std::cout << "  " << inst.name << ' ' << name << ": " << best.total_weight << " (" << iterations
                          << " iterations)\n";
            }
        }
    }
    std::cout << "Done: " << output << '\n';
    return 0;
}
