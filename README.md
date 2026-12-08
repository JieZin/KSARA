# K-SARA

This repository accompanies *Exact Maximum $k$-Club Solving via Dependency-Aware Reduction and Structure-Aware Lower Bounds*. K-SARA is an exact solver for the maximum $k$-club problem on undirected graphs. The solver source is frozen at the `rebuttal-standard` snapshot `28aae3bf87e0b14b6a98605ce0742d31dd945f2e` used for the paper's main results and component experiments.

| Directory | Contents |
| --- | --- |
| [ksara/](ksara/) | K-SARA solver, build instructions, and third-party license notices |
| [icut/](icut/) | Patched ParsimoniousKClub implementation of the ICUT baseline |
| [nukcp/](nukcp/) | Nu$k$CP upstream link and instructions for the baseline configuration |
| [results/](results/) | Complete per-instance comparisons, component results, baseline runs, and validation instructions |

## Benchmarks and Supplementary Material

- [Benchmark instance list](benchmarks.csv) gives the 83 DIMACS filenames and the vertex and edge counts declared in their experiment input headers.
- [Supplementary material](SupplementaryMaterial.pdf) provides correctness proofs for memory-adaptive DARM, the exact search framework, and reversible $k$-DN maintenance, along with the experimental protocol.
- [Complete experimental results](results/README.md) include the 332 main-comparison rows, all 996 K-SARA component runs, the 747 Nu$k$CP seed runs and best-of-three summary, and all 332 ICUT runs. The results README defines the fields and paired statistics; `python3 results/verify_results.py` checks their consistency.

## Build K-SARA

Use Linux, CMake 3.16 or newer, and a C++ compiler. The experiments used GCC 11.4.0 with optimization enabled. Run these commands from the repository root.

```sh
cmake -S ksara -B build/ksara -DCMAKE_BUILD_TYPE=Release
cmake --build build/ksara -j
```

K-SARA reads one-based DIMACS edge lists. Replace `graph.col` with the instance path and set `k` to one of `2`, `3`, `4`, or `5`. The following command uses the main comparison configuration. `--lb new` uses BaseLB for even `k` and SALB for odd `k`. The name `hmrm` selects DARM in this snapshot.

```sh
k=3
mkdir -p results/ksara
(
  ulimit -v 104857600
  ./build/ksara/kClub --graph graph.col --k "$k" --time 3600 \
    --dir results/ksara --mode exact --lb new --reduction hmrm \
    --salb-seed-limit 4096 --lb-cache-budget-gb 80 \
    --mrm-cache-budget-gb 80 --kdn-budget-gb 80 \
    --forced-closure off --conflict-bound on --branch-rule reduction-aware \
    --conflict-gap-threshold 64 --conflict-scan-budget 200000 \
    --branch-sample-size 16
)
```

The experiment runner allowed a further 30 seconds for process cleanup after the solver cutoff. For the component comparisons, use `--lb old` to select BaseLB and `--reduction drm` to select DRM. Use a separate output directory for each configuration.

## Build and run ICUT

Install Gurobi 13.0.2 and obtain a valid Gurobi license. Set `GUROBI_HOME` to the Gurobi installation directory. The [ICUT README](icut/README.md) describes the source changes and available options.

```sh
cmake -S icut -B build/icut -DCMAKE_BUILD_TYPE=Release \
  -DGUROBI_HOME="$GUROBI_HOME"
cmake --build build/icut -j
(
  ulimit -v 104857600
  ./build/icut/kclub --time-limit 3600 --threads 1 ICUT dimacs_color graph.col 3
)
```

The Nu$k$CP instances, seed settings, and patch scope are described in the [Nu$k$CP README](nukcp/README.md).

## Licenses

Original K-SARA code is available under the [MIT License](ksara/LICENSE). For reused code, see the [K-SARA third-party notices](ksara/README.md#third-party-code) and the [ICUT upstream license](icut/README.md#license).
