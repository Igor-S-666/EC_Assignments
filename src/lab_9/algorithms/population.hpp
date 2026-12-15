/**
 * @file population.hpp
 * @brief Population of the hybrid evolutionary algorithm.
 */

#pragma once

#include <vector>

#include "../../lab_6/algorithms/local_steepest_fast.hpp"

struct individual_t {
    algorithm_result solution;
    // final LM of the local search that produced `solution` (empty if it isn't a local search result). Lets the
    // search after recombination start with LocalSearchSteepestFast::run_from_perturbation from this parent.
    LocalSearchSteepestFast::Memory memory;
};

using population_t = std::vector<individual_t>;

// Duplicates are detected by the objective value (allowed by the assignment): two different solutions with exactly
// the same objective are very unlikely, and rejecting one of them does no harm.
inline bool contains_objective(const population_t& population, int objective) {
    for (const individual_t& ind : population) {
        if (ind.solution.total_weight == objective) return true;
    }
    return false;
}

inline int best_index(const population_t& population) {
    int best = 0;
    for (int i = 1; i < static_cast<int>(population.size()); ++i) {
        if (population[i].solution.total_weight < population[best].solution.total_weight) best = i;
    }
    return best;
}

inline int worst_index(const population_t& population) {
    int worst = 0;
    for (int i = 1; i < static_cast<int>(population.size()); ++i) {
        if (population[i].solution.total_weight > population[worst].solution.total_weight) worst = i;
    }
    return worst;
}
