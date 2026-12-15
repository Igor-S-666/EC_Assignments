/**
 * @file recombination.hpp
 * @brief Recombination operators of the hybrid evolutionary algorithm.
 *
 * Every operator builds one offspring with ceil(n / 2) nodes from two parents. The offspring is treated as a
 * perturbation of parent1: the local search after recombination may start from parent1's final LM
 * (see HybridEvolutionary).
 *
 *  - CommonSubpathsRecombination (operator 1): the common subpaths of the parents (common edges and common nodes,
 *    see common_subpaths.hpp) plus random unselected nodes as extra single-node subpaths, up to ceil(n / 2) nodes.
 *    The subpaths are joined in random order, each in a random direction (= a random choice of the connected end).
 *  - RepairRecombination (operator 2): parent1 without the nodes that parent2 doesn't select, in parent1's order and
 *    direction, repaired with the LNS repair (weighted 2-regret greedy cycle, deterministic).
 *
 * Classic TSP crossovers, adapted to selecting ceil(n / 2) of the n nodes (the parents may select different nodes):
 *  - OrderCrossover (OX, two-point): a random cyclic segment of parent1 is copied, the rest is filled with parent2's
 *    nodes in parent2's cyclic order (skipping the copied ones), starting after the segment's last node if parent2
 *    has it, until ceil(n / 2) nodes. Enough nodes are always left: parent2 has ceil(n / 2) nodes and at most
 *    len of them are skipped. (One-point crossover is the special case where the segment starts at a fixed position;
 *    on a cycle with an arbitrary starting point it is the same operator.)
 *  - EdgeRecombination (ERX, the enhanced version): edge map = union of the parents' (undirected) edges. Starting
 *    from a random node of parent1, the next node is an unvisited neighbour in the edge map: one joined by an edge
 *    present in both parents first, then the one with the fewest unvisited neighbours left, ties at random. With no
 *    unvisited neighbour, a random unvisited node of either parent. Stops at ceil(n / 2) nodes, so the edge map also
 *    decides which of the parents' nodes are selected.
 */

#pragma once

#include <algorithm>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "../../../lab_7/algorithms/utils/repair_methods.hpp"
#include "../../../types.hpp"
#include "../utils/common_subpaths.hpp"

class Recombination {
public:
    virtual ~Recombination() = default;
    virtual algorithm_result recombine(const algorithm_data& data, const algorithm_result& parent1,
                                       const algorithm_result& parent2, std::mt19937& rng) = 0;
    virtual std::string name() const = 0;
};

/// Operator 1: common subpaths + random nodes, joined at random.
class CommonSubpathsRecombination : public Recombination {
public:
    algorithm_result recombine(const algorithm_data& data, const algorithm_result& parent1,
                               const algorithm_result& parent2, std::mt19937& rng) override {
        const int n = data.nodes_num;
        const int target = (n + 1) / 2;
        common.find(parent1.path, parent2.path, n, subpaths);

        // fill up to `target` nodes with random unselected nodes (partial Fisher-Yates over the free ones)
        used.assign(n, 0);
        for (const int v : subpaths.nodes) used[v] = 1;
        free_nodes.clear();
        for (int v = 0; v < n; ++v) {
            if (!used[v]) free_nodes.push_back(v);
        }
        const int missing = target - static_cast<int>(subpaths.nodes.size());
        for (int i = 0; i < missing; ++i) {
            const int j = std::uniform_int_distribution<int>(i, static_cast<int>(free_nodes.size()) - 1)(rng);
            std::swap(free_nodes[i], free_nodes[j]);
            subpaths.push_node(free_nodes[i]);
            subpaths.close_subpath();
        }

        // join the subpaths: random order, each one forwards or backwards
        order.resize(subpaths.count());
        for (int s = 0; s < subpaths.count(); ++s) order[s] = s;
        std::shuffle(order.begin(), order.end(), rng);
        std::bernoulli_distribution reverse(0.5);

        algorithm_result child;
        child.path.reserve(target);
        for (const int s : order) {
            const auto first = subpaths.nodes.begin() + subpaths.begin[s];
            const auto last = subpaths.nodes.begin() + subpaths.begin[s + 1];
            if (subpaths.size(s) > 1 && reverse(rng)) {
                child.path.insert(child.path.end(), std::make_reverse_iterator(last),
                                  std::make_reverse_iterator(first));
            } else {
                child.path.insert(child.path.end(), first, last);
            }
        }
        child.total_weight = Repair::cycle_cost(data, child.path);
        return child;
    }

    std::string name() const override { return "common_subpaths"; }

private:
    CommonSubpaths common;
    // scratch buffers, kept between calls
    subpaths_t subpaths;
    std::vector<char> used;
    std::vector<int> free_nodes, order;
};

/// Operator 2: parent1 restricted to the nodes of parent2, repaired as in LNS (rcl = 1: deterministic repair;
/// rcl > 1: randomised repair, a random node among the rcl best).
class RepairRecombination : public Recombination {
public:
    explicit RepairRecombination(int rcl = 1, repair_config repair = {}) : rcl(rcl), repair(repair) {}

    algorithm_result recombine(const algorithm_data& data, const algorithm_result& parent1,
                               const algorithm_result& parent2, std::mt19937& rng) override {
        in2.assign(data.nodes_num, 0);
        for (const int v : parent2.path) in2[v] = 1;
        kept.clear();
        for (const int v : parent1.path) {
            if (in2[v]) kept.push_back(v);
        }
        // the repair needs a non-empty partial cycle (practically never happens: no common node at all)
        if (kept.empty()) kept.push_back(parent1.path.front());

        local_search_state state(kept, data.nodes_num);
        const int weight = rcl > 1 ? Repair::apply_randomized(data, state, repair, rcl, rng)
                                   : Repair::apply(data, state, repair);
        return {state.cycle(), weight};
    }

    std::string name() const override { return rcl > 1 ? "repair_rcl" + std::to_string(rcl) : "repair"; }

private:
    int rcl;
    repair_config repair;
    std::vector<char> in2;
    std::vector<int> kept;
};

/// OX: segment of parent1 + the rest in parent2's order.
class OrderCrossover : public Recombination {
public:
    algorithm_result recombine(const algorithm_data& data, const algorithm_result& parent1,
                               const algorithm_result& parent2, std::mt19937& rng) override {
        const int target = (data.nodes_num + 1) / 2;
        const std::vector<int>& p1 = parent1.path;
        const std::vector<int>& p2 = parent2.path;
        const int m1 = static_cast<int>(p1.size());
        const int m2 = static_cast<int>(p2.size());

        const int len = std::uniform_int_distribution<int>(1, std::min(m1, target) - 1)(rng);
        const int start = std::uniform_int_distribution<int>(0, m1 - 1)(rng);
        in_child.assign(data.nodes_num, 0);
        algorithm_result child;
        child.path.reserve(target);
        for (int k = 0; k < len; ++k) {
            const int v = p1[(start + k) % m1];
            child.path.push_back(v);
            in_child[v] = 1;
        }

        // continue in parent2 after the segment's last node (if parent2 has it), otherwise from a random position
        pos2.assign(data.nodes_num, -1);
        for (int i = 0; i < m2; ++i) pos2[p2[i]] = i;
        const int last = child.path.back();
        int from = pos2[last] >= 0 ? pos2[last] + 1 : std::uniform_int_distribution<int>(0, m2 - 1)(rng);
        for (int k = 0; k < m2 && static_cast<int>(child.path.size()) < target; ++k) {
            const int v = p2[(from + k) % m2];
            if (!in_child[v]) child.path.push_back(v);
        }
        child.total_weight = Repair::cycle_cost(data, child.path);
        return child;
    }

    std::string name() const override { return "OX"; }

private:
    std::vector<char> in_child;
    std::vector<int> pos2;
};

/// ERX: a tour built from the union of the parents' edges, common edges first.
class EdgeRecombination : public Recombination {
public:
    algorithm_result recombine(const algorithm_data& data, const algorithm_result& parent1,
                               const algorithm_result& parent2, std::mt19937& rng) override {
        const int n = data.nodes_num;
        const int target = (n + 1) / 2;

        // edge map: up to 4 distinct neighbours per node, `common` if the edge is in both parents
        neighbours.assign(n, {});
        unvisited_degree.assign(n, 0);
        pool.clear();
        pool_pos.assign(n, -1);
        auto add_cycle = [&](const std::vector<int>& cycle) {
            const int m = static_cast<int>(cycle.size());
            for (int i = 0; i < m; ++i) {
                const int a = cycle[i], b = cycle[i + 1 == m ? 0 : i + 1];
                add_edge(a, b);
                add_edge(b, a);
                if (pool_pos[a] < 0) {
                    pool_pos[a] = static_cast<int>(pool.size());
                    pool.push_back(a);
                }
            }
        };
        add_cycle(parent1.path);
        add_cycle(parent2.path);
        for (int v = 0; v < n; ++v) unvisited_degree[v] = neighbours[v].count;

        algorithm_result child;
        child.path.reserve(target);
        auto random_of = [&rng](const std::vector<int>& v) {
            return v[std::uniform_int_distribution<int>(0, static_cast<int>(v.size()) - 1)(rng)];
        };
        int current = random_of(parent1.path);
        while (true) {
            visit(current, child.path);
            if (static_cast<int>(child.path.size()) == target) break;

            // best unvisited neighbour: common edge first, then fewest unvisited neighbours, ties at random
            int best = -1, best_common = 0, best_degree = 0, ties = 0;
            const node_neighbours& nb = neighbours[current];
            for (int k = 0; k < nb.count; ++k) {
                const int w = nb.node[k];
                if (pool_pos[w] < 0) continue;  // visited
                const int c = nb.common[k], d = unvisited_degree[w];
                if (best < 0 || c > best_common || (c == best_common && d < best_degree)) {
                    best = w, best_common = c, best_degree = d, ties = 1;
                } else if (c == best_common && d == best_degree &&
                           std::uniform_int_distribution<int>(0, ties++)(rng) == 0) {
                    best = w;  // reservoir sampling among the tied ones
                }
            }
            current = best >= 0 ? best : random_of(pool);
        }
        child.total_weight = Repair::cycle_cost(data, child.path);
        return child;
    }

    std::string name() const override { return "ERX"; }

private:
    struct node_neighbours {
        int node[4];
        char common[4];
        int count = 0;
    };
    std::vector<node_neighbours> neighbours;
    std::vector<int> unvisited_degree;
    // unvisited nodes of either parent; pool_pos[v] = index of v in `pool`, -1 = visited / in neither parent
    std::vector<int> pool, pool_pos;

    void add_edge(int a, int b) {
        node_neighbours& nb = neighbours[a];
        for (int k = 0; k < nb.count; ++k) {
            if (nb.node[k] == b) {  // the second parent has it too
                nb.common[k] = 1;
                return;
            }
        }
        nb.node[nb.count] = b;
        nb.common[nb.count] = 0;
        ++nb.count;
    }

    void visit(int v, std::vector<int>& path) {
        path.push_back(v);
        const int i = pool_pos[v];
        pool_pos[pool.back()] = i;
        pool[i] = pool.back();
        pool.pop_back();
        pool_pos[v] = -1;
        for (int k = 0; k < neighbours[v].count; ++k) --unvisited_degree[neighbours[v].node[k]];
    }
};

/// Each offspring is made by one of the given operators, chosen uniformly at random.
class MixedRecombination : public Recombination {
public:
    explicit MixedRecombination(std::vector<std::shared_ptr<Recombination>> operators)
        : operators(std::move(operators)) {}

    algorithm_result recombine(const algorithm_data& data, const algorithm_result& parent1,
                               const algorithm_result& parent2, std::mt19937& rng) override {
        const int k = std::uniform_int_distribution<int>(0, static_cast<int>(operators.size()) - 1)(rng);
        return operators[k]->recombine(data, parent1, parent2, rng);
    }

    std::string name() const override {
        std::string name = "mixed";
        for (const auto& op : operators) name += "_" + op->name();
        return name;
    }

private:
    std::vector<std::shared_ptr<Recombination>> operators;
};
