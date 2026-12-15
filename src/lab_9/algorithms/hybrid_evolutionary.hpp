/**
 * @file hybrid_evolutionary.hpp
 * @brief Hybrid evolutionary algorithm (HEA): steady state, elite population, local search on every offspring.
 *
 *   P := population_size different local optima (LocalSearch(random solution), copies rejected)
 *   repeat until the time limit:
 *       (x, y) := Selection(P)              (operators/selection.hpp)
 *       z := Recombination(x, y)            (operators/recombination.hpp)
 *       z := Mutation(z)                    (operators/mutation.hpp, with some probability; NoMutation by default)
 *       z := LocalSearch(z)                 (only in the LS version)
 *       Replacement(P, z)                   (operators/replacement.hpp: z replaces the worst member if it is better
 *                                            and not a copy)
 *       optional restart: after restart_after offspring without improving the best solution, keep the best member
 *                         and replace the others with new local optima of random solutions
 *
 * The class only connects the operators; each of them is an interface with its own variants, so a new variant
 * doesn't change anything here.
 *
 * The local search is the one from lab 6/7 (LM-based steepest, 2-opt + node exchange). Every member of the
 * population that is a local search result keeps its final LM, so the search after recombination can start with
 * run_from_perturbation from parent x (the offspring is seen as a perturbation of x). It ends in the same local
 * optimum as a full search, just faster.
 */

#pragma once

#include <chrono>
#include <limits>
#include <random>
#include <utility>
#include <vector>

#include "../../lab_6/algorithms/local_steepest_fast.hpp"
#include "operators/mutation.hpp"
#include "operators/recombination.hpp"
#include "operators/replacement.hpp"
#include "operators/selection.hpp"
#include "population.hpp"

struct hea_config {
    int population_size = 20;
    bool local_search = true;  // apply LS to each offspring (it's always applied to the initial population)
    bool reuse_memory = true;  // LS after recombination via run_from_perturbation (same result, faster)
    int restart_after = 0;     // > 0: restart after this many offspring without a new best solution (0: never)
};

struct hea_result {
    algorithm_result best;
    int iterations = 0;  // offspring created (iterations of the main loop)
    int restarts = 0;
    long long elapsed_microseconds = 0;
};

class HybridEvolutionary {
public:
    HybridEvolutionary(LocalSearchSteepestFast& local_search, ParentSelection& selection,
                       Recombination& recombination, Replacement& replacement, Mutation& mutation)
        : local_search(local_search), selection(selection), recombination(recombination),
          replacement(replacement), mutation(mutation) {}

    /**
     * @param time_limit stopping condition (the average running time of MSLS), includes building the population
     * @param seed       seed of selection and recombination; the random initial solutions come from
     *                   local_search's own generator, as in ILS and LNS
     * @param progress   if given, gets a point for every improvement of the best solution in the population,
     *                   including while the initial population is built (iteration 0)
     */
    hea_result run(const algorithm_data& data, std::chrono::microseconds time_limit, const hea_config& cfg,
                   unsigned seed, std::vector<progress_point>* progress = nullptr,
                   int max_iterations = std::numeric_limits<int>::max()) {
        using clock_type = std::chrono::steady_clock;
        const auto start = clock_type::now();
        std::mt19937 rng(seed);
        int best_objective = std::numeric_limits<int>::max();
        int iterations = 0, restarts = 0;
        int last_improvement = 0;  // iteration of the last new best solution
        // true if `objective` is a new best solution
        auto record = [&](int objective) {
            if (objective >= best_objective) return false;
            best_objective = objective;
            last_improvement = iterations;
            if (progress) {
                const auto us = std::chrono::duration_cast<std::chrono::microseconds>(clock_type::now() - start);
                progress->push_back({iterations, us.count(), objective});
            }
            return true;
        };

        // fills the population up to population_size with different local optima of random solutions; a refill
        // after a restart stops at the time limit (with at least 2 members, enough to select parents)
        population_t population;
        population.reserve(cfg.population_size);
        auto fill = [&](bool timed) {
            while (static_cast<int>(population.size()) < cfg.population_size) {
                if (timed && population.size() >= 2 && clock_type::now() - start >= time_limit) break;
                individual_t ind;
                ind.solution = local_search.run_random(data, &ind.memory);
                if (contains_objective(population, ind.solution.total_weight)) continue;
                record(ind.solution.total_weight);
                population.push_back(std::move(ind));
            }
        };
        fill(false);

        while (clock_type::now() - start < time_limit && iterations < max_iterations) {
            if (cfg.restart_after > 0 && iterations - last_improvement >= cfg.restart_after) {
                std::swap(population[0], population[best_index(population)]);
                population.resize(1);
                fill(true);
                last_improvement = iterations;
                ++restarts;
            }

            const auto [i, j] = selection.select(population, rng);
            const individual_t& x = population[i];
            const individual_t& y = population[j];

            individual_t child;
            child.solution = recombination.recombine(data, x.solution, y.solution, rng);
            mutation.mutate(data, child.solution, rng);
            if (cfg.local_search) {
                child.solution = cfg.reuse_memory
                    ? local_search.run_from_perturbation(data, child.solution, x.solution, x.memory, &child.memory)
                    : local_search.run_from_solution(data, child.solution, &child.memory);
            }
            ++iterations;
            const int objective = child.solution.total_weight;
            if (replacement.update(population, std::move(child))) record(objective);
        }

        const long long elapsed =
            std::chrono::duration_cast<std::chrono::microseconds>(clock_type::now() - start).count();
        return {population[best_index(population)].solution, iterations, restarts, elapsed};
    }

private:
    LocalSearchSteepestFast& local_search;
    ParentSelection& selection;
    Recombination& recombination;
    Replacement& replacement;
    Mutation& mutation;
};
