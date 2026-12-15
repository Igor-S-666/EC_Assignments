/**
 * @file selection.hpp
 * @brief Parent selection operators of the hybrid evolutionary algorithm.
 */

#pragma once

#include <random>
#include <string>
#include <utility>

#include "../population.hpp"

class ParentSelection {
public:
    virtual ~ParentSelection() = default;
    /// Indices (in `population`) of the two parents.
    virtual std::pair<int, int> select(const population_t& population, std::mt19937& rng) = 0;
    virtual std::string name() const = 0;
};

/// Two different parents, each population member equally likely.
class UniformSelection : public ParentSelection {
public:
    std::pair<int, int> select(const population_t& population, std::mt19937& rng) override {
        const int size = static_cast<int>(population.size());
        const int first = std::uniform_int_distribution<int>(0, size - 1)(rng);
        // uniform over the other size - 1 members
        int second = std::uniform_int_distribution<int>(0, size - 2)(rng);
        if (second >= first) ++second;
        return {first, second};
    }
    std::string name() const override { return "uniform"; }
};

/// Each parent is the best of `size` members drawn uniformly (with repetition); the two parents are different.
class TournamentSelection : public ParentSelection {
public:
    explicit TournamentSelection(int size) : size(size) {}

    std::pair<int, int> select(const population_t& population, std::mt19937& rng) override {
        const int first = tournament(population, rng, -1);
        return {first, tournament(population, rng, first)};
    }
    std::string name() const override { return "tournament" + std::to_string(size); }

private:
    int size;

    // best of `size` random members other than `excluded`
    int tournament(const population_t& population, std::mt19937& rng, int excluded) const {
        const int count = static_cast<int>(population.size());
        std::uniform_int_distribution<int> pick(0, count - (excluded >= 0 ? 2 : 1));
        int best = -1;
        for (int k = 0; k < size; ++k) {
            int i = pick(rng);
            if (excluded >= 0 && i >= excluded) ++i;
            if (best < 0 || population[i].solution.total_weight < population[best].solution.total_weight) best = i;
        }
        return best;
    }
};
