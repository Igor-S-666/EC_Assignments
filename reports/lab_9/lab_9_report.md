---
title: "Evolutionary Computation – Lab 9"
author: "Julia Mirońska, Igor Szymczak"
---

## Problem Description

We are given three columns of integers, with one row for each node. The first two columns contain the \(x\) and \(y\) coordinates of the node positions in a plane. The third column contains node costs. The goal is to select exactly 50% of the nodes (if the number of nodes is odd, we round the number of selected nodes up) and form a Hamiltonian cycle through this set of nodes such that the sum of the total length of the cycle and the total cost of the selected nodes is minimized.

The distances between nodes are calculated as Euclidean distances rounded mathematically to integer values. The distance matrix is calculated just after reading an instance, so the optimization methods can use the distance matrix without accessing node coordinates.

Formally, let $V$ be a set of $n$ nodes, each node $j \in V$ having coordinates $(x_j, y_j)$ and a cost $c_j$, and let $d(i,j)$ be the distance between nodes $i$ and $j$. The task is to find a cycle $P = (p_0, \dots, p_{k-1})$ of distinct nodes, $k = \lceil n/2 \rceil$, that minimizes

$$f(P) = \sum_{i=0}^{k-1} d(p_i, p_{i+1}) + \sum_{i=0}^{k-1} c_{p_i}, \qquad p_k = p_0.$$

Both TSPA and TSPB contain 200 nodes, so each solution contains 100 nodes.

## Algorithms

### Local search

\(\text{LS}(P)\) is the steepest local search of Lab 5 (two-edge exchange, node exchange, list of improving moves). As in ILS and LNS, the search after recombination reuses the final list of improving moves of the first parent, which only speeds it up (the local optimum is the same).

### Hybrid evolutionary algorithm (HEA)

HEA keeps an elite population of \(\mu\) local optima with different objective values (\(\mu = 20\) unless stated otherwise). It is steady-state: each iteration creates one offspring from two parents chosen uniformly at random, which may replace one member. It stops after the average running time of MSLS, as ILS and LNS.

**Mutation.** As mutation, we use the three best ILS perturbations of Lab 6, each applied once (strength 1) with probability \(p_m\):

- **double bridge**: the cycle is cut into \(A\,B\,C\,D\) and reconnected as \(A\,C\,B\,D\);
- **segment relocation**: a block of 2 to \(k/3\) nodes is moved elsewhere;
- **segment exchange**: two disjoint blocks of 2 to \(k/4\) nodes are swapped.

**Replacement.** In the basic (steady-state) version, \(z\) replaces the worst member of \(\mathcal{P}\) if it is better than it and no member has the same objective value. In the **crowding** version, \(z\) replaces the member *most similar* to it (the most common edges) among the members worse than \(z\). A good offspring then pushes out its own close relative, not the worst member, which often lies in a different region of the search space. This keeps the population diverse.

```latex
\begin{algorithm}
\caption{Hybrid evolutionary algorithm}
\begin{algorithmic}
\STATE $\mathcal{P} \gets \mu$ local optima $\text{LS}(\text{random solution})$ with different objective values
\WHILE{the running time is below the time limit}
    \STATE choose two different parents $x, y \in \mathcal{P}$ uniformly at random
    \STATE $z \gets \text{Recombine}(x, y)$
    \STATE with probability $p_m$: $z \gets \text{Mutate}(z)$ \COMMENT{versions with mutation only}
    \IF{the version with local search}
        \STATE $z \gets \text{LS}(z)$
    \ENDIF
    \STATE $\text{Replace}(\mathcal{P}, z)$
    \IF{restart version \AND no new best solution in the last $R$ offspring}
        \STATE keep the best member of $\mathcal{P}$, replace the others with new $\text{LS}(\text{random solution})$
    \ENDIF
\ENDWHILE
\RETURN the best solution in $\mathcal{P}$
\end{algorithmic}
\end{algorithm}
```

### Recombination operators

**Operator 1 (common subpaths).** The offspring keeps everything the parents share. Common edges are undirected (\(a \to b\) in one parent matches \(b \to a\) in the other). Common edges form common subpaths, and common nodes without a common edge are single-node subpaths. Random unselected nodes are added as further single-node subpaths until there are \(k\) nodes. The subpaths are then joined in a random order, each in a random direction.

```latex
\begin{algorithm}
\caption{Operator 1: common subpaths}
\begin{algorithmic}
\STATE $S \gets$ maximal subpaths of edges present in both $x$ and $y$, plus common nodes without a common edge
\WHILE{$S$ contains fewer than $k$ nodes}
    \STATE add a random node not in $S$ to $S$ as a single-node subpath
\ENDWHILE
\STATE shuffle $S$; reverse each subpath of $S$ with probability $1/2$
\RETURN the concatenation of the subpaths of $S$ (closed into a cycle)
\end{algorithmic}
\end{algorithm}
```

The subpaths are found in \(O(n)\): parent \(x\) is scanned once, starting just after an edge that is not common. So no subpath wraps around the end of the sequence, and each one is built by appending nodes only.

**Operator 2 (repair).** The offspring is parent \(x\) without the nodes that \(y\) does not select, keeping the order and direction of \(x\). It is completed with the LNS repair: the weighted 2-regret greedy cycle (criterion \(0.3 \cdot \text{regret} - 0.7 \cdot \text{insertion cost}\)), which inserts nodes until the cycle has \(k\) nodes. Since \(x\) is a random member, this is a random choice of the starting parent.

**Order crossover (OX, custom).** A classic TSP crossover, adapted to selecting \(k\) of the \(n\) nodes. A random cyclic segment of \(x\) is copied. The rest is filled with the nodes of \(y\) in \(y\)'s cyclic order, skipping the copied ones, until there are \(k\) nodes. So the selected nodes come from both parents. Enough nodes are always left, because \(y\) has \(k\) nodes and at most \(L\) of them are skipped. One-point crossover is the special case with a fixed segment start, which is the same operator on a cycle.

```latex
\begin{algorithm}
\caption{Order crossover (OX)}
\begin{algorithmic}
\STATE choose $L \in \{1, \dots, k - 1\}$ and a start $i$ uniformly; $z \gets (x_i, x_{i+1}, \dots, x_{i+L-1})$
\STATE $j \gets$ position in $y$ just after the last node of $z$ (a random position if $y$ does not contain it)
\FORALL{nodes $v$ of $y$ in cyclic order starting at position $j$}
    \IF{$v \notin z$ \AND $|z| < k$}
        \STATE append $v$ to $z$
    \ENDIF
\ENDFOR
\RETURN $z$
\end{algorithmic}
\end{algorithm}
```

**Edge recombination (ERX, custom).** The edge map is the union of the parents' edges. Starting from a random node of \(x\), the next node is an unvisited neighbour in the edge map. It prefers an edge present in both parents, then the neighbour with the fewest unvisited neighbours left, with ties broken at random. If there is no unvisited neighbour, it takes a random unvisited node of either parent. It stops at \(k\) nodes, so the edge map also decides which of the parents' nodes are selected.

## Computational Experiment

Each version was run 20 times on each instance. Each run stops after the average running time of MSLS: **191.0 ms on TSPA and 184.4 ms on TSPB**. All versions get the same sequence of random initial solutions. All measurements were taken on one machine (Intel Core i7-12700, g++ 13.2 with `-O2`).

**Tuning** (same setup): (1) all 4 operators without mutation and with each mutation at \(p_m \in \{0.1, 0.5\}\) (Table 3); (2) improvement schemes on top of OX + segment exchange, \(p_m = 0.5\) (Table 4). The 3 required and 8 best versions were then rerun together (Tables 1–2).

### Objective function values

Previous methods: greedy cycle (Lab 1), steepest LS (Lab 5), MSLS and the two best ILS (Lab 6), the best LNS (Lab 7). All 8 best HEA versions use OX with LS; "SE" is the segment exchange mutation. The best HEA value of each column is in bold.

**Required versions.** Operator 1 is clearly better than operator 2 and, on TSPA, already better than ILS. Operator 2 converges prematurely: elite parents share most nodes, so the offspring is \(x\) with a few nodes removed, the deterministic repair rebuilds it close to \(x\), and LS often returns a known optimum (rejected as a copy). Mutation, which breaks this, improves it by 600–800 (Table 3). LS after operator 2 gains about 150 at the cost of only 6–11% of the offspring.

**Best versions.** OX alone already beats the best ILS on both instances, and the diversity schemes improve it further. The best version (crowding, population 40) has all 40 runs within 13 of the best solutions found (71484, 48149): 0.18% / 0.39% better than the best ILS and 0.28% / 1.30% better than the best LNS.

![Objective of each of the 20 runs (dots) and the average (line)](../../data/lab_9/plots/objective_runs.png){width=85%}

```latex
\begin{table}[H]
\centering
\small
\caption{Objective function values}
\begin{tabular}{lrrrrrr}
\toprule
 & \multicolumn{3}{c}{TSPA} & \multicolumn{3}{c}{TSPB} \\
\cmidrule(lr){2-4} \cmidrule(lr){5-7}
Method & avg & min & max & avg & min & max \\
\midrule
Greedy cycle & 73797.39 & 72590 & 75281 & 59709.47 & 53016 & 63736 \\
Steepest LS, edges, random start, LM & 76191.55 & 73440 & 79726 & 52575.82 & 50091 & 54983 \\
MSLS & 73638.00 & 72790 & 73966 & 50239.35 & 49600 & 50617 \\
ILS, double bridge & 71616.55 & 71484 & 71850 & 48366.90 & 48151 & 49541 \\
ILS, segment relocation & 71624.25 & 71484 & 71764 & 48339.40 & 48149 & 49818 \\
LNS, 3--5 subpaths, LS & 71684.15 & 71592 & 71725 & 48782.80 & 48185 & 49688 \\
\midrule
\multicolumn{7}{l}{\textit{HEA, required versions}} \\
Operator 1, LS & 71559.05 & \textbf{71484} & 71800 & 48396.40 & 48195 & 48652 \\
Operator 2, LS & 72445.20 & 72013 & 72790 & 49055.90 & 48485 & 49616 \\
Operator 2, no LS & 72592.80 & 72083 & 73141 & 49204.10 & 48628 & 49654 \\
\midrule
\multicolumn{7}{l}{\textit{HEA, 8 best versions (OX, LS)}} \\
OX & 71514.05 & \textbf{71484} & 71744 & 48180.45 & \textbf{48149} & 48397 \\
OX + SE ($p_m = 0.1$) & 71505.75 & \textbf{71484} & 71535 & 48185.20 & \textbf{48149} & 48437 \\
OX + SE ($p_m = 0.5$) & 71529.45 & \textbf{71484} & 71715 & 48170.00 & \textbf{48149} & 48239 \\
OX + SE, population 40 & 71485.95 & \textbf{71484} & \textbf{71497} & 48156.00 & \textbf{48149} & 48239 \\
OX + SE, crowding & 71497.55 & \textbf{71484} & 71668 & 48153.55 & \textbf{48149} & 48174 \\
OX + SE, restart ($R = 2000$) & 71492.40 & \textbf{71484} & 71536 & 48202.05 & \textbf{48149} & 48446 \\
OX + SE, crowding, population 40 & \textbf{71484.65} & \textbf{71484} & \textbf{71497} & \textbf{48149.30} & \textbf{48149} & \textbf{48151} \\
OX + SE, crowding, restart & 71486.75 & \textbf{71484} & 71513 & 48155.45 & \textbf{48149} & 48254 \\
\bottomrule
\end{tabular}
\end{table}
```

### Running time and number of offspring

Iterations are offspring for HEA, local searches for MSLS/ILS and destroy-repair steps for LNS. Restart versions may exceed the limit by up to ~0.5 ms (a refill finishes its current LS).

OX creates 3–4 times more offspring than operators 1 and 2: its offspring keeps a segment of one parent and the order of the other, so the LS after it is short. Operator 1 joins subpaths and random nodes randomly, so its LS is longer; operator 2 spends most time in the repair. Mutation with \(p_m = 0.5\) roughly halves the OX offspring count. Population 40 and restarts (3–4 per run, each rebuilding 19 members) cost extra local searches from random solutions.

```latex
\begin{table}[H]
\centering
\small
\caption{Average running time ($\mu s$) and average number of iterations / offspring in one run}
\begin{tabular}{lrrrr}
\toprule
 & \multicolumn{2}{c}{TSPA} & \multicolumn{2}{c}{TSPB} \\
\cmidrule(lr){2-3} \cmidrule(lr){4-5}
Method & time & iterations & time & iterations \\
\midrule
Greedy cycle & 525 & -- & 520 & -- \\
Steepest LS, edges, random start, LM & 558 & -- & 530 & -- \\
MSLS & 190997 & 400 & 184393 & 400 \\
ILS, double bridge & 191013 & 6734 & 184407 & 6406 \\
ILS, segment relocation & 191012 & 6088 & 184410 & 5834 \\
LNS, 3--5 subpaths, LS & 191027 & 2160 & 184432 & 2015 \\
\midrule
Operator 1, LS & 191008 & 8499 & 184401 & 7584 \\
Operator 2, LS & 191007 & 6712 & 184409 & 6337 \\
Operator 2, no LS & 191007 & 7573 & 184403 & 6715 \\
OX & 191000 & 25647 & 184397 & 25241 \\
OX + SE ($p_m = 0.1$) & 191001 & 21044 & 184398 & 21394 \\
OX + SE ($p_m = 0.5$) & 191003 & 14130 & 184400 & 14312 \\
OX + SE, population 40 & 191002 & 11660 & 184400 & 11484 \\
OX + SE, crowding & 191004 & 13299 & 184401 & 12890 \\
OX + SE, restart ($R = 2000$) & 191078 & 10455 & 184485 & 10029 \\
OX + SE, crowding, population 40 & 191004 & 10278 & 184401 & 9414 \\
OX + SE, crowding, restart & 191064 & 9455 & 184470 & 9088 \\
\bottomrule
\end{tabular}
\end{table}
```

### Tuning: recombination operators and mutation

```latex
\begin{table}[H]
\centering
\small
\caption{Average objective without mutation and with the best mutation (in brackets: DB = double bridge, SR = segment relocation, SE = segment exchange, with $p_m$); population 20, steady state, LS}
\begin{tabular}{lrrrr}
\toprule
 & \multicolumn{2}{c}{TSPA} & \multicolumn{2}{c}{TSPB} \\
\cmidrule(lr){2-3} \cmidrule(lr){4-5}
Recombination & no mutation & best mutation & no mutation & best mutation \\
\midrule
Operator 1 & 71559.05 & 71494.15 (DB, 0.1) & 48396.40 & 48338.00 (SE, 0.5) \\
Operator 2 & 72445.20 & 71649.85 (DB, 0.5) & 49055.90 & 48426.85 (SR, 0.5) \\
OX & 71514.05 & 71505.75 (SE, 0.1) & 48178.50 & 48170.00 (SE, 0.5) \\
ERX & 71589.05 & 71531.35 (DB, 0.5) & 48299.75 & 48199.85 (DB, 0.5) \\
\bottomrule
\end{tabular}
\end{table}
```

Mutation helps every operator, most of all operator 2. For OX the 6 mutation settings differ within the run spread (TSPA 71506–71552, TSPB 48170–48231); we took SE with \(p_m = 0.5\) as the base, being the most consistent on TSPB. ERX is as fast as OX but worse: at dead ends it jumps to a random node, adding long edges.

### Tuning: improvement schemes

```latex
\begin{table}[H]
\centering
\small
\caption{Average objective of the improvement schemes (each changes one element of OX + SE, $p_m = 0.5$)}
\begin{tabular}{lrr}
\toprule
Version & TSPA & TSPB \\
\midrule
OX + SE (base: population 20, uniform selection, steady state) & 71527.95 & 48170.75 \\
population 10 & 71544.05 & 48256.55 \\
population 40 & 71485.95 & 48156.00 \\
tournament selection (size 2) & 71525.00 & 48218.15 \\
crowding replacement & 71497.55 & 48153.55 \\
restart after $R = 2000$ / $R = 10000$ offspring without a new best & 71492.30 / 71518.50 & 48159.20 / 48176.95 \\
mixed recombination (OX or operator 1, at random) & 71498.00 & 48219.50 \\
crowding + population 40 & \textbf{71484.65} & \textbf{48149.30} \\
crowding + restart ($R = 2000$) & \textbf{71484.65} & 48157.10 \\
\midrule
operator 2 + DB ($p_m = 0.5$), deterministic / randomised repair (RCL 3) & 71649.05 / 71682.75 & 48440.90 / 48439.00 \\
\bottomrule
\end{tabular}
\end{table}
```

- **Diversity helps, selection pressure hurts.** Population 40, crowding and restarts remove bad runs; population 10 and tournament selection add them, as a small elite population converges within a few thousand offspring. Crowding with population 40 is best on both instances.
- **Mixed recombination** helps only on TSPA (operator 1 cuts the offspring count by ~40%); **randomised repair** does not fix operator 2.

Averages within ~10 of 71484 / 48149 are not distinguishable with 20 runs (e.g. restart: 48159.20 here, 48202.05 in Table 1 due to one bad run).

### Convergence with a longer time limit

Three HEA versions and ILS (double bridge, strength 4) were run for **2 s**, 20 runs each. Figure 2 shows the average best objective against offspring (ILS: local searches) and time; dotted lines are the best ILS and LNS averages from Table 1.

![Average objective of the best solution in the population over 20 runs, time limit 2 s](../../data/lab_9/plots/convergence.png){width=80%}

- **ILS starts faster, HEA overtakes it early.** HEA first builds its population (15–50 ms), then overtakes ILS after ~20–25 ms (population 20) or ~60 ms (population 40).
- **HEA converges to better solutions.** After 2 s ILS reaches 71550.65 / 48237.95, while all HEA versions reach 71484 on TSPA in every run and 48149.10–48154.20 on TSPB: 2 s of ILS is worse than 0.19 s of the best HEA.
- **Diversity pays off over time.** The base version stalls around 71545 on TSPA for ~150 ms; crowding with population 40 reaches its final value after ~100 ms.

## Best Solutions

Best solutions of the 3 required versions and the best version (OX + SE, crowding, population 40). The values 71484 / 48149 were also found by most OX versions and equal the best ILS solutions of Lab 6, so they may be optimal or nearly so.

![Best solutions for TSPA](../../data/lab_9/plots/comparison_TSPA.png){width=72%}

![Best solutions for TSPB](../../data/lab_9/plots/comparison_TSPB.png){width=72%}

### TSPA

**Operator 1, LS:**

```text
45 73 135 114 181 192 158 58 84 134 72 176 150 106 113 89 42 151 182 57
64 107 88 78 193 153 170 146 159 130 47 147 101 29 178 184 136 186 164 1
169 3 50 93 85 174 8 54 9 33 131 36 177 52 179 53 140 144 67 16
51 156 35 185 102 28 180 132 76 4 71 157 91 80 48 31 60 116 149 63
168 49 108 152 100 123 83 160 97 127 69 129 104 171 2 189 187 30 141 87
```

Total weight: **71484**

**Operator 2, LS:**

```text
4 76 132 51 16 67 144 53 179 52 177 36 131 33 9 54 8 164 186 136
184 178 29 101 147 47 130 159 146 170 107 153 193 78 88 64 57 182 151 150
106 42 89 113 93 50 3 169 1 85 174 176 72 134 84 58 158 192 181 114
135 73 140 45 87 102 185 35 156 28 180 141 30 187 189 2 171 92 69 127
97 160 83 123 100 152 108 49 11 63 168 116 149 60 31 48 80 91 157 71
```

Total weight: **72013**

**Operator 2, no LS:**

```text
4 76 132 71 157 91 80 48 31 60 149 116 168 63 11 49 108 152 100 123
83 160 97 127 69 92 171 2 189 187 30 141 180 28 156 35 185 102 87 45
140 73 135 114 181 192 158 58 84 134 72 176 174 85 1 169 3 50 93 113
89 42 106 150 151 182 57 64 88 78 193 153 107 170 146 159 130 47 147 101
29 178 184 136 186 164 8 54 9 33 131 36 177 52 179 53 144 67 16 51
```

Total weight: **72083**

**OX + SE, crowding, population 40:** the same cycle as operator 1 (71484), only starting from another node.

### TSPB

**Operator 1, LS:**

```text
69 160 172 136 133 120 8 117 72 46 86 184 3 151 27 66 67 24 34 152
181 167 73 59 85 51 82 87 179 88 99 171 17 74 20 2 14 153 182 80
127 129 90 10 114 196 61 105 94 81 190 70 187 54 192 162 76 185 57 89
48 96 198 121 42 147 116 37 146 13 149 28 145 158 177 125 170 115 6 29
132 197 36 175 134 45 157 60 40 71 155 97 154 140 47 38 21 30 183 189
```

Total weight: **48195**

**Operator 2, LS:**

```text
85 59 51 167 73 98 151 3 184 117 8 120 133 136 172 160 69 189 183 30
21 38 47 140 154 97 155 71 40 60 157 45 134 175 62 36 197 132 29 6
180 115 170 125 177 158 145 28 149 13 146 37 116 147 42 121 198 96 48 89
72 46 86 76 185 57 190 70 187 81 94 105 61 196 114 10 78 54 162 192
80 127 129 90 153 14 2 20 74 17 171 99 67 24 34 152 181 179 87 82
```

Total weight: **48485**

**Operator 2, no LS:**

```text
85 59 51 167 73 98 151 3 184 117 8 120 133 136 172 160 69 189 21 183
30 38 47 140 154 97 155 71 40 60 157 45 134 175 62 36 197 132 29 6
180 115 170 125 177 158 145 28 149 13 146 37 116 147 42 121 198 96 48 89
72 46 86 76 185 57 190 70 187 94 105 81 61 196 114 10 78 54 162 192
80 127 129 90 153 14 2 20 74 17 171 99 67 24 34 152 181 179 87 82
```

Total weight: **48628**

**OX + SE, crowding, population 40:**

```text
71 155 115 170 177 125 26 154 140 47 38 21 30 183 69 160 172 136 133 120
8 117 72 46 184 3 151 27 66 67 24 34 152 181 167 73 59 85 51 82
87 179 88 99 171 17 74 20 2 14 153 182 80 127 129 90 10 114 196 61
105 94 81 190 70 187 54 192 162 76 185 57 89 48 96 198 121 42 147 116
37 146 13 149 28 145 65 178 103 132 29 6 197 36 175 134 45 157 60 40
```

Total weight: **48149**

## Solution Checker

All solutions of all experiments passed `src/utils/checker/solution_checker.hpp` (\(\lceil n/2\rceil\) distinct valid nodes, recomputed objective). The best solutions were additionally verified using the checker provided on ekursy.

## Conclusions

- **HEA is the best method so far.** The best version (OX, SE mutation, crowding, population 40) averages 71484.65 / 48149.30, 0.18% / 0.39% better than the best ILS, and beats ILS also with a 2 s limit.
- **Operator 1 beats operator 2**, which converges prematurely to repaired copies of one parent.
- **A classic crossover works best.** OX offspring stay close to local optima, so it creates 3–4 times more offspring and beats ILS even without additions.
- **Diversity matters more than selection pressure**: a larger population with crowding gives the most stable results.

## Source Code

[EC_Assignments – Lab 9](https://github.com/Igor-S-666/EC_Assignments/tree/main/src/lab_9): HEA in `algorithms/hybrid_evolutionary.hpp`, operator variants in `algorithms/operators/`.
