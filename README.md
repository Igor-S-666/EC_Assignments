# EC labs

Following repository contains code and reports for the course "Evolutionary Computation" at PUT.

## Problem

All labs solve the same problem, a variant of the TSP. Each node has a position in the plane and a cost. The task is to select exactly half of the nodes (rounded up) and form a Hamiltonian cycle through them, minimizing the total length of the cycle plus the total cost of the selected nodes. Distances are Euclidean, rounded to integers, and algorithms work only on the distance matrix. See [docs/problem_description.md](docs/problem_description.md) for the full description.

## Labs

| Lab | Topic | Report |
|---|---|---|
| 1 | Greedy heuristics (random, nearest neighbor ×2, greedy cycle) | [reports/lab_1](reports/lab_1/lab_1_report.md) |
| 2 | Greedy regret heuristics (2-regret and weighted 2-regret, nearest neighbor and greedy cycle) | [reports/lab_2](reports/lab_2/lab_2_report.md) |
| 3 | Local search (greedy / steepest, two-nodes / two-edges exchange, random / greedy cycle start) | [reports/lab_3](reports/lab_3/lab_3_report.md) |
| 4 | Candidate moves in steepest local search (incl. candidate list size K sweep) | [reports/lab_4](reports/lab_4/lab_4_report.md) |
| 5 | Move evaluations from previous iterations (list of improving moves) in steepest local search, also combined with candidate moves | [reports/lab_5](reports/lab_5/lab_5_report.md) |
| 6 | Multiple start local search (MSLS) and iterated local search (ILS) with 8 perturbation operators | [reports/lab_6](reports/lab_6/lab_6_report.md) |
| 7 | Large neighbourhood search (LNS): destroy operators, weighted 2-regret repair, with / without local search; convergence of ILS and LNS | [reports/lab_7](reports/lab_7/lab_7_report.md) |
| 8 | Global convexity tests: correlation between the objective and the similarity (common edges / nodes) of 1000 local optima | [reports/lab_8](reports/lab_8/lab_8_report.md) |
| 9 | Hybrid evolutionary algorithm (HEA): required recombination operators, order / edge recombination crossovers, mutation, diversity schemes (crowding, restarts, population size); convergence vs ILS | [reports/lab_9](reports/lab_9/lab_9_report.md) |

## Repo structure

```
├───build                       compiled executables (not committed)
├───data
│   ├───input                   problem instances (TSPA.csv, TSPB.csv)
│   └───lab_1                   one folder per lab
│       ├───output              best solution per instance and method 
│       ├───plots               visualizations of the best solutions
│       └───results             statistics of the objective function (also per-run and convergence data)
├───docs                        problem description
├───reports
│   ├───build_report.py         plots the results of a lab and builds its PDF report
│   ├───common                  shared pandoc / LaTeX settings (pdf.yaml, header.tex, pseudocode.lua)
│   └───lab_1                   report (Markdown + PDF), one folder per lab
└───src
    ├───types.hpp               shared data types
    ├───algorithm_base.hpp      AlgorithmBase and StartNodeAlgorithm base classes
    ├───lab_1                   one folder per lab
    │   ├───main.cpp            experiment for the lab
    │   └───algorithms          algorithms implemented in the lab
    │        └─<algorithm>.hpp
    └───utils
        ├───checker             solution checker
        ├───generation          generators of synthetic instances (not used now)
        ├───neighbour_utils     local search moves and their evaluation
        ├───parsing             instance parsing and distance matrix computation
        ├───performance         request_high_performance() (avoids Windows power throttling in timed runs)
        └───plotting            Python scripts for plotting results
```

The C++ code is header-only: every lab is built from a single `main.cpp`. Later labs reuse earlier ones (e.g. lab 9 uses the local search of lab 6 and the LNS repair of lab 7) and some have additional experiment programs:

| Program | Experiment |
|---|---|
| `src/lab_7/convergence.cpp` | improvement of ILS and LNS over iterations and time (`--iterations N` for a fixed number of iterations) |
| `src/lab_9/operators_grid.cpp` | tuning: every recombination operator × mutation |
| `src/lab_9/improvements.cpp` | tuning: HEA improvement schemes (`--time-ms N` for another time limit) |
| `src/lab_9/convergence.cpp` | improvement of the best HEA versions and ILS over offspring and time (2 s by default) |

In lab 9, HEA (`algorithms/hybrid_evolutionary.hpp`) is assembled from interchangeable parent selection, recombination, mutation and replacement classes (`algorithms/operators/`); `experiment.hpp` holds the setup shared by all lab 9 programs.

## Requirements

- C++17 compiler (e.g. g++ from MinGW-w64 / MSYS2)
- Python 3.12 with [uv](https://docs.astral.sh/uv/), for plotting only (`uv sync` installs matplotlib)
- pandoc and xelatex (e.g. MiKTeX), only to build the PDF reports

## Usage

All commands are run from the repository root.

The usage is similar for all labs, just replace `lab_1` with the lab number, and add proper method names to the plotting commands.

Build and run (e.g. lab 1):

```
g++ -std=c++17 -O2 -Wall -Wextra src/lab_1/main.cpp -o build/lab_1.exe
./build/lab_1.exe
```

This runs all methods on all instances, checks every solution with the solution checker, and saves the best solutions to `data/lab_1/output/` and the statistics to `data/lab_1/results/statistics.csv`.

Plot results:

```
uv run src/utils/plotting/visualize_result.py --no-show data/lab_1/output/*.txt
uv run src/utils/plotting/compare_results.py data/lab_1 --no-show --methods random nearest_endpoint nearest_anypoint greedy_cycle
```

The first command saves one plot per output file. The second saves one comparison figure per instance (`comparison_<instance>.png`) with all methods and a common node cost scale. Add `--format pdf` (or `svg`) for vector plots, and drop `--no-show` to also display them. In PowerShell, `*.txt` is not expanded, so list the files explicitly.

Additional programs (e.g. `src/lab_9/convergence.cpp`) are built and run the same way, e.g. into `build/lab_9_convergence.exe`.

Build a report (all plots of the lab + PDF):

```
uv run reports/build_report.py 9            # plots + PDF from the existing results
uv run reports/build_report.py 9 --run      # first rebuild and rerun src/lab_9/main.cpp
uv run reports/build_report.py 9 --pdf-only # only the PDF
```

The script picks the plots that apply to the lab (comparison of best solutions, K sweep, per-run objectives, convergence, global convexity) from the files present in `data/lab_X/results/`.

## Adding a new lab

1. Create `src/lab_X/` with `main.cpp` and the algorithms in `src/lab_X/algorithms/`.
2. Derive algorithms from `AlgorithmBase` (implement `run(data)`), or from `StartNodeAlgorithm` if they start from a given node (implement `run(data, start_node)` and add `using StartNodeAlgorithm::run;`). Input and output types are defined in `src/types.hpp`.
3. Code for running experiments and saving results is in `src/lab_X/main.cpp`. Use `utils::parse_instance()` to read the instance, and `utils::save_solution()` to save the best solution. Use `utils::check_solution()` to verify correctness (see lab1 main.cpp for an example).
4. Save results to `data/lab_X/output/<instance>_<method>.txt`, so the plotting scripts work without changes.
5. For timed experiments, call `request_high_performance()` (`src/utils/performance/high_performance.hpp`) at the start of `main`.
6. Put the report in `reports/lab_X/lab_X_report.md` and build it with `uv run reports/build_report.py X`.
