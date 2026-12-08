# Complete experimental results

These are the per-instance data used in the camera-ready paper, covering the same 83 graphs listed in [benchmarks.csv](../benchmarks.csv). Each instance name includes its `.col` extension. All times are in seconds; memory values ending in `_gib` use GiB (2^30 bytes). Empty cells denote unavailable or inapplicable values and must not be interpreted as zero.

## Files

| File or directory | Contents |
| --- | --- |
| [main_comparison.csv](main_comparison.csv) | 332 instance–k rows comparing K-SARA, ICUT, and, for k = 2, 3, 4, Nu$k$CP |
| [aggregate_summary.csv](aggregate_summary.csv) | Proof counts, common and exclusive proofs, and objective W/T/L counts, grouped by k |
| [ksara_components_lb80/normalized/](ksara_components_lb80/normalized/) | Twelve configurations, each with 83 rows; [summary.csv](ksara_components_lb80/normalized/summary.csv) combines all 996 rows and adds the `setting` column |
| [ksara_components_lb80/paper_statistics.json](ksara_components_lb80/paper_statistics.json) | Component statistics and proof origins used in the paper |
| [nukcp/submitted_best_of_3/](nukcp/submitted_best_of_3/) | Nine original 83-row seed tables (747 runs), plus the 249-row best-of-three [summary.csv](nukcp/submitted_best_of_3/summary.csv) |
| [icut/](icut/) | Four original 83-row tables, one per k, plus the combined 332-row [summary.csv](icut/summary.csv) |
| [SHA256SUMS](SHA256SUMS) | SHA-256 checksums of the result files, this README, and the verification script |

## Configurations and provenance

The K-SARA results use the frozen `rebuttal-standard` solver snapshot `28aae3bf87e0b14b6a98605ce0742d31dd945f2e`. The four main configurations are `k2-base-darm`, `k3-salb-darm`, `k4-base-darm`, and `k5-salb-darm`. Their runs date from October 26, 2026. The other eight component configurations were run on December 6–7, 2026, using the same frozen solver binary and experiment runner. The normalized component tables include both cohorts. The ICUT and Nu$k$CP tables retain the baseline results used in the original submission.

K-SARA and ICUT receive a 3,600-second solver cutoff per run and a 100 GiB process virtual address-space limit. K-SARA uses stage-local 80 GiB budgets for the lower-bound neighborhood cache, DARM reverse lists, and dense k-DN structure. Its SALB seed-edge limit is 4,096. Nu$k$CP uses seeds 1, 2, and 3, each with the full 3,600-second cutoff and without an equivalent explicit address-space limit. The outer runners allow a further 30 seconds for cooperative termination and cleanup. End-to-end runtime can therefore exceed 3,600 seconds. Build and command details are in the [repository README](../README.md) and [supplementary material](../SupplementaryMaterial.pdf).

For even k, `base` denotes BaseLB. For odd k, both `base` and `salb` configurations are included. `darm` and `drm` identify the reduction method. The CLI name `hmrm` selects DARM in the frozen source; `--lb new` selects BaseLB for even k and SALB for odd k, whereas `--lb old` selects BaseLB. All main and component runs use exact mode.

## Fields and aggregation

In `main_comparison.csv`, each solver has an objective and a solver-reported proof flag (`*_exact`). A value of 1 certifies optimality for that run. Matching another solver's objective does not confer a proof. The `*_runtime_seconds` columns record end-to-end time. `ksara_peak_rss_gib` is measured peak resident set size, not the internal cache budget or virtual address-space limit. The historical baseline runs did not record peak RSS.

The main comparison normalizes missing proof flags to 0 (no reported certificate), while source tables retain their original empty proof fields. Objective values remain empty when unavailable.

Nu$k$CP's aggregate objective is the maximum returned over the three seeds. Its proof flag is 1 when a seed proves that selected objective. `selected_seed` and `runtime` in its summary identify one selected run; they do not report cumulative three-seed time. The main table calls this field `nukcp_selected_run_seconds`. The per-seed tables should be used for per-seed timing comparisons. Nu$k$CP has no k = 5 rows. W/T/L compares K-SARA against the best-of-three Nu$k$CP objective only when both objectives are available. The three missing Nu$k$CP objectives at k = 4 are excluded from that comparison.

The normalized K-SARA tables record:

- `lower_bound`, `lower_bound_time`, and `lower_bound_complete`: the constructed feasible solution size, stage time, and stage completion indicator. Completion is 0 for a timeout or an early return caused by the lower-bound cache budget or allocation failure. A feasible lower bound can still be available in such a row.
- `reduction_remaining`, `reduction_time`, and `reduction_complete`: residual vertex count, stage time, and completion indicator. Partial residual values must not be compared as completed reductions.
- `lb_cache_budget_reached` and `lb_cache_allocation_failed`: lower-bound cache events.
- `darm_cache_budget_bytes`, `darm_cache_peak_capacity_bytes`, `darm_budget_reached`, `darm_direct_ball_updates`, and `darm_queue_rechecks`: DARM memory-adaptation counters. An unavailable or inapplicable counter is empty.
- `preprocess_exact`: optimality proved in preprocessing. An empty residual suffices; a nonempty residual also suffices when its cardinality is at most the lower bound.
- `final_objective`, `final_exact`, `runtime`, and `peak_rss_gib`: final returned value, final proof indicator, end-to-end time, and measured peak RSS.
- `status`: runner classification (`OK`, `INEXACT`, `TIMEOUT`, or `ERROR`). Use the objective, proof, and stage-completion fields for their respective comparisons rather than inferring them from this label.

Four K-SARA component rows lack a final objective after SIGKILL during reduction; their termination cause was not established. They are `k5-base-darm` on `soc-ljournal-2008.col`, `socfb-uci-uni.col`, and `tech-as-skitter.col`, and `k5-salb-darm` on `socfb-uci-uni.col`. Their missing values are retained. Blank ICUT and Nu$k$CP objectives are likewise retained.

Lower-bound comparisons require `lower_bound_complete = 1` in both configurations. Reduction comparisons require `reduction_complete = 1` in both. Runtime speedups are geometric means of paired runtime ratios and require `final_exact = 1` in both configurations. They describe the jointly proved subset. In the DARM/DRM comparison, 229 pairs complete both reductions, 135 pairs are jointly proved, and the final proof counts are 135/136. These filters reproduce the denominators in the main paper.

## Validation

From the repository root, run:

```sh
python3 results/verify_results.py
(cd results && sha256sum -c SHA256SUMS)
```

The Python script uses only the standard library. It checks benchmark keys, row counts, combined versus per-configuration tables, Nu$k$CP seed aggregation, the main comparison against its sources, aggregate counts, component statistics, and agreement between reported optimality proofs. The checks validate the published data; they do not rerun solvers or replace their optimality procedures.
