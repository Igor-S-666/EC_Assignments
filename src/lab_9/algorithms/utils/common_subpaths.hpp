/**
 * @file common_subpaths.hpp
 * @brief Common subpaths of two solutions (used by recombination operator 1).
 *
 * A common subpath is a maximal sequence of nodes selected in both parents whose consecutive nodes are joined by an
 * edge present in both parents. Edges are undirected: a -> b in one parent matches b -> a in the other. A common
 * node without any common incident edge is a single-node subpath.
 *
 * O(n): the subpaths are read off parent1 in its cyclic order. The scan starts right after an edge of parent1 that is
 * not common (a "break"), so no subpath wraps around the end of the vector and each one is built with push_back only
 * (no insertion at the front, which would make it O(n^2)). If every edge of parent1 is common, the parents are the
 * same cycle and the result is a single subpath with all nodes.
 */

#pragma once

#include <vector>

/// Subpaths stored in one flat vector: subpath s is nodes[begin[s] .. begin[s + 1]).
struct subpaths_t {
    std::vector<int> nodes;
    std::vector<int> begin{0};

    int count() const { return static_cast<int>(begin.size()) - 1; }
    int size(int s) const { return begin[s + 1] - begin[s]; }

    void clear() {
        nodes.clear();
        begin.assign(1, 0);
    }
    void push_node(int node) { nodes.push_back(node); }
    void close_subpath() { begin.push_back(static_cast<int>(nodes.size())); }
};

class CommonSubpaths {
public:
    /**
     * @brief Writes all common subpaths of parent1 and parent2 to `out`.
     * Scratch arrays are kept between calls (sized to nodes_num), so repeated calls don't allocate.
     */
    void find(const std::vector<int>& parent1, const std::vector<int>& parent2, int nodes_num, subpaths_t& out) {
        out.clear();
        next2.assign(nodes_num, -1);
        prev2.assign(nodes_num, -1);
        const int m1 = static_cast<int>(parent1.size());
        const int m2 = static_cast<int>(parent2.size());
        for (int i = 0; i < m2; ++i) {
            const int a = parent2[i], b = parent2[i + 1 == m2 ? 0 : i + 1];
            next2[a] = b;
            prev2[b] = a;
        }
        auto in2 = [&](int v) { return next2[v] >= 0; };
        // edge a - b (in either direction) present in parent2
        auto common_edge = [&](int a, int b) { return next2[a] == b || prev2[a] == b; };
        auto at = [&](int i) { return parent1[(i % m1 + m1) % m1]; };

        // start after a break: the edge entering parent1[start] is not common
        int start = -1;
        for (int i = 0; i < m1 && start < 0; ++i) {
            if (!common_edge(at(i - 1), at(i))) start = i;
        }
        if (start < 0) {  // identical cycles
            for (const int v : parent1) out.push_node(v);
            out.close_subpath();
            return;
        }

        // A subpath is extended while the edge to the next node is common, and closed at the first edge that is not.
        // The last edge looked at enters parent1[start], which is not common, so the last subpath is closed too.
        for (int k = 0; k < m1; ++k) {
            const int v = at(start + k);
            if (!in2(v)) continue;  // only common nodes; a common edge never touches a node missing in parent2
            out.push_node(v);
            if (!common_edge(v, at(start + k + 1))) out.close_subpath();
        }
    }

private:
    std::vector<int> next2, prev2;
};
