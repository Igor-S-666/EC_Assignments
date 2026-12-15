/**
 * @file mutation.hpp
 * @brief Mutation operators of the hybrid evolutionary algorithm (applied to the offspring after recombination,
 * before the local search).
 */

#pragma once

#include <random>
#include <string>

#include "../../../lab_6/algorithms/perturbations.hpp"
#include "../../../types.hpp"

class Mutation {
public:
    virtual ~Mutation() = default;
    /// Mutates `solution` in place (or not, e.g. with some probability).
    virtual void mutate(const algorithm_data& data, algorithm_result& solution, std::mt19937& rng) = 0;
    /// Suffix of the method name ("" = no mutation).
    virtual std::string name() const = 0;
};

class NoMutation : public Mutation {
public:
    void mutate(const algorithm_data&, algorithm_result&, std::mt19937&) override {}
    std::string name() const override { return ""; }
};

/// With probability `probability`, applies an ILS perturbation (lab 6) of the given strength.
class PerturbationMutation : public Mutation {
public:
    PerturbationMutation(PerturbationType type, int strength, double probability)
        : type(type), strength(strength), probability(probability) {}

    void mutate(const algorithm_data& data, algorithm_result& solution, std::mt19937& rng) override {
        if (std::bernoulli_distribution(probability)(rng)) {
            solution = Perturbations::apply(data, solution, type, strength, rng);
        }
    }

    std::string name() const override {
        return "mut_" + perturbation_name(type) + "_s" + std::to_string(strength) + "_p" +
               std::to_string(static_cast<int>(probability * 100 + 0.5));
    }

private:
    PerturbationType type;
    int strength;
    double probability;
};
