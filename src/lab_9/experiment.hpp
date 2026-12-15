/**
 * @file experiment.hpp
 * @brief Shared by the lab 9 experiments (main.cpp, operators_grid.cpp, improvements.cpp): HEA versions, the
 * interleaved runs, statistics, the MSLS time limit and the solution check.
 */

#pragma once

#include <algorithm>
#include <chrono>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "algorithms/hybrid_evolutionary.hpp"

#include "../utils/checker/solution_checker.hpp"
#include "../utils/parsing/data_parser.hpp"

constexpr unsigned SEED = 42;
constexpr int NUMBER_OF_RUNS = 20;
const std::string MSLS_STATISTICS = "data/lab_6/results/statistics.csv";

// ---- HEA versions ----------------------------------------------------------------------------------------------

struct method_t {
    std::string name;
    std::shared_ptr<ParentSelection> selection;
    std::shared_ptr<Recombination> recombination;
    std::shared_ptr<Replacement> replacement;
    std::shared_ptr<Mutation> mutation;
    hea_config config;
};

/// Name: HEA_<recombination>_<LS|noLS>[_<mutation>][_<selection>][_<replacement>][_pop<size>][_restart<n>]
/// (the parts equal to the defaults - uniform selection, steady state, population 20, no restart - are left out).
inline method_t make_method(std::shared_ptr<Recombination> recombination, std::shared_ptr<Mutation> mutation,
                            const hea_config& cfg = {},
                            std::shared_ptr<ParentSelection> selection = std::make_shared<UniformSelection>(),
                            std::shared_ptr<Replacement> replacement = std::make_shared<SteadyStateReplacement>()) {
    std::string name = "HEA_" + recombination->name() + (cfg.local_search ? "_LS" : "_noLS");
    if (!mutation->name().empty()) name += "_" + mutation->name();
    if (selection->name() != "uniform") name += "_" + selection->name();
    if (replacement->name() != "steady_state") name += "_" + replacement->name();
    if (cfg.population_size != 20) name += "_pop" + std::to_string(cfg.population_size);
    if (cfg.restart_after > 0) name += "_restart" + std::to_string(cfg.restart_after);
    return {name, std::move(selection), std::move(recombination), std::move(replacement), std::move(mutation), cfg};
}

inline hea_config config(int population_size = 20, int restart_after = 0, bool local_search = true) {
    hea_config cfg;
    cfg.population_size = population_size;
    cfg.restart_after = restart_after;
    cfg.local_search = local_search;
    return cfg;
}

// ---- statistics ------------------------------------------------------------------------------------------------

struct run_statistics {
    int runs = 0;

    long long total_time = 0;
    long long min_time = std::numeric_limits<long long>::max();
    long long max_time = 0;

    long long sum_weight = 0;
    int max_weight = std::numeric_limits<int>::min();

    long long total_iterations = 0;
    int min_iterations = std::numeric_limits<int>::max();
    int max_iterations = 0;

    long long total_restarts = 0;

    algorithm_result best{{}, std::numeric_limits<int>::max()};

    void add(const hea_result& result) {
        ++runs;
        total_time += result.elapsed_microseconds;
        min_time = std::min(min_time, result.elapsed_microseconds);
        max_time = std::max(max_time, result.elapsed_microseconds);

        sum_weight += result.best.total_weight;
        max_weight = std::max(max_weight, result.best.total_weight);

        total_iterations += result.iterations;
        min_iterations = std::min(min_iterations, result.iterations);
        max_iterations = std::max(max_iterations, result.iterations);

        total_restarts += result.restarts;

        if (result.best.total_weight < best.total_weight) best = result.best;
    }

    double average_time() const { return static_cast<double>(total_time) / runs; }
    double average_weight() const { return static_cast<double>(sum_weight) / runs; }
    double average_iterations() const { return static_cast<double>(total_iterations) / runs; }
    double average_restarts() const { return static_cast<double>(total_restarts) / runs; }
};

// average MSLS time of `instance` (column avg_time of the lab 6 statistics)
inline std::chrono::microseconds msls_time(const std::string& instance) {
    std::ifstream in(MSLS_STATISTICS);
    if (!in) throw std::runtime_error("Could not open " + MSLS_STATISTICS + " (run lab 6 first).");
    std::string line;
    std::getline(in, line);  // header: instance;method;best;max;average;avg_time(microsec);...
    while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::vector<std::string> cols;
        for (std::string col; std::getline(ss, col, ';');) cols.push_back(col);
        if (cols.size() > 5 && cols[0] == instance && cols[1] == "MSLS") {
            return std::chrono::microseconds(static_cast<long long>(std::stod(cols[5])));
        }
    }
    throw std::runtime_error("No MSLS time for " + instance + " in " + MSLS_STATISTICS);
}

// Fails the whole experiment on an invalid solution (checked outside the timed sections).
inline void validate(const algorithm_data& data, const algorithm_result& result, const std::string& what) {
    const std::string error = check_solution(data, result);
    if (!error.empty()) throw std::runtime_error("Invalid solution (" + what + "): " + error);
}

// ---- running ---------------------------------------------------------------------------------------------------

struct instance_t {
    std::string name;
    std::string input_file;
    algorithm_data data;
    std::chrono::microseconds time_limit;
};

/// TSPA and TSPB; time limit: `time_ms` milliseconds, or the average MSLS time if time_ms <= 0.
inline std::vector<instance_t> load_instances(long long time_ms = 0) {
    std::vector<instance_t> instances;
    for (const std::string name : {"TSPA", "TSPB"}) {
        const std::string file = "data/input/" + name + ".csv";
        const auto limit = time_ms > 0 ? std::chrono::microseconds(std::chrono::milliseconds(time_ms))
                                       : msls_time(name);
        instances.push_back({name, file, parse_csv(file), limit});
        std::cout << name << ": time limit = " << limit.count() << " us\n";
    }
    return instances;
}

/// `--time-ms N` from the command line (0 if absent).
inline long long time_ms_argument(int argc, char** argv) {
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--time-ms") return std::stoll(argv[i + 1]);
    }
    return 0;
}

/**
 * NUMBER_OF_RUNS runs of every method on every instance. The runs are interleaved (run r of every method on every
 * instance before run r + 1 of any of them), so a slowdown of the machine affects all methods equally (see lab 7).
 * One local search object per (method, instance), all with the same seed: every method gets the same sequence of
 * random starting solutions. Every result is checked. `on_run(k, d, run, result)` is called after each run.
 * @return stats[k][d] of method k on instance d
 */
inline std::vector<std::vector<run_statistics>> run_all(
    const std::vector<method_t>& methods, const std::vector<instance_t>& instances,
    const std::function<void(std::size_t, std::size_t, int, const hea_result&)>& on_run = {}) {
    std::vector<std::vector<LocalSearchSteepestFast>> local_searches(
        methods.size(), std::vector<LocalSearchSteepestFast>(instances.size(), LocalSearchSteepestFast(SEED)));
    std::vector<std::vector<run_statistics>> stats(methods.size(), std::vector<run_statistics>(instances.size()));
    for (int run = 0; run < NUMBER_OF_RUNS; ++run) {
        std::cout << "Run " << run + 1 << '/' << NUMBER_OF_RUNS << "...\n";
        const unsigned seed = SEED + static_cast<unsigned>(run);
        for (std::size_t k = 0; k < methods.size(); ++k) {
            const method_t& m = methods[k];
            for (std::size_t d = 0; d < instances.size(); ++d) {
                HybridEvolutionary hea(local_searches[k][d], *m.selection, *m.recombination, *m.replacement,
                                       *m.mutation);
                const hea_result r = hea.run(instances[d].data, instances[d].time_limit, m.config, seed);
                validate(instances[d].data, r.best, instances[d].name + " " + m.name);
                stats[k][d].add(r);
                if (on_run) on_run(k, d, run, r);
            }
        }
    }
    return stats;
}

/// Statistics of all methods, grouped by instance, to `path` (and a summary to stdout).
inline void write_statistics(const std::string& path, const std::vector<method_t>& methods,
                             const std::vector<instance_t>& instances,
                             const std::vector<std::vector<run_statistics>>& stats) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Could not open " + path);
    out << "instance;method;best;max;average;avg_time(microsec);min_time(microsec);max_time(microsec);"
           "average_offspring;min_offspring;max_offspring;average_restarts\n";
    out << std::fixed << std::setprecision(2);
    std::cout << std::fixed << std::setprecision(2);
    for (std::size_t d = 0; d < instances.size(); ++d) {
        for (std::size_t k = 0; k < methods.size(); ++k) {
            const run_statistics& s = stats[k][d];
            out << instances[d].name << ';' << methods[k].name << ';' << s.best.total_weight << ';' << s.max_weight
                << ';' << s.average_weight() << ';' << s.average_time() << ';' << s.min_time << ';' << s.max_time
                << ';' << s.average_iterations() << ';' << s.min_iterations << ';' << s.max_iterations << ';'
                << s.average_restarts() << '\n';
            std::cout << instances[d].name << ' ' << methods[k].name << ": best = " << s.best.total_weight
                      << ", average = " << s.average_weight() << ", max = " << s.max_weight
                      << ", offspring = " << s.average_iterations() << ", restarts = " << s.average_restarts()
                      << '\n';
        }
    }
}
