/**
 * @file replacement.hpp
 * @brief Population update operators of the hybrid evolutionary algorithm.
 */

#pragma once

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include "../population.hpp"

class Replacement {
public:
    virtual ~Replacement() = default;
    /// Tries to put `offspring` into `population`; returns true if it was accepted.
    virtual bool update(population_t& population, individual_t&& offspring) = 0;
    virtual std::string name() const = 0;
};

/// Steady state, elite: the offspring replaces the worst member if it is better than it and not a copy of any member.
class SteadyStateReplacement : public Replacement {
public:
    bool update(population_t& population, individual_t&& offspring) override {
        const int objective = offspring.solution.total_weight;
        const int worst = worst_index(population);
        if (objective >= population[worst].solution.total_weight) return false;
        if (contains_objective(population, objective)) return false;
        population[worst] = std::move(offspring);
        return true;
    }
    std::string name() const override { return "steady_state"; }
};

/**
 * Crowding: the offspring replaces, among the members worse than it, the one most similar to it (most common
 * edges, ties -> the worse one); copies are rejected. A good offspring then pushes out its own "relative" instead of
 * the worst member, which may come from a different region of the search space, so the population stays diverse.
 */
class CrowdingReplacement : public Replacement {
public:
    bool update(population_t& population, individual_t&& offspring) override {
        const int objective = offspring.solution.total_weight;
        if (contains_objective(population, objective)) return false;

        const std::vector<int>& child = offspring.solution.path;
        const int m = static_cast<int>(child.size());
        const int max_node = *std::max_element(child.begin(), child.end());
        next.assign(max_node + 1, -1);
        prev.assign(max_node + 1, -1);
        for (int i = 0; i < m; ++i) {
            const int a = child[i], b = child[i + 1 == m ? 0 : i + 1];
            next[a] = b;
            prev[b] = a;
        }

        int target = -1, target_common = -1;
        for (int i = 0; i < static_cast<int>(population.size()); ++i) {
            const algorithm_result& member = population[i].solution;
            if (member.total_weight <= objective) continue;
            const int common = common_edges(member.path);
            if (common > target_common ||
                (common == target_common && member.total_weight > population[target].solution.total_weight)) {
                target = i;
                target_common = common;
            }
        }
        if (target < 0) return false;  // worse than every member
        population[target] = std::move(offspring);
        return true;
    }
    std::string name() const override { return "crowding"; }

private:
    std::vector<int> next, prev;

    // number of (undirected) edges of `path` that the offspring (next/prev) also has
    int common_edges(const std::vector<int>& path) const {
        const int m = static_cast<int>(path.size());
        int common = 0;
        for (int i = 0; i < m; ++i) {
            const int a = path[i], b = path[i + 1 == m ? 0 : i + 1];
            if (a < static_cast<int>(next.size())) common += next[a] == b || prev[a] == b;
        }
        return common;
    }
};
