#!/usr/bin/env python3
"""Validate the published camera-ready tables using Python's standard library."""

import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def keyed(rows, fields, label):
    result = {tuple(row[field] for field in fields): row for row in rows}
    require(len(result) == len(rows), f"Duplicate keys: {label}")
    return result


def same_number(left, right):
    return left == right or bool(left and right and float(left) == float(right))


def main():
    benchmark_rows = read(HERE.parent / "benchmarks.csv")
    # Benchmark files retain the original experiment input headers.
    benchmark = {row["instance"] for row in benchmark_rows}
    require(len(benchmark) == len(benchmark_rows) == 83, "Expected 83 benchmarks")
    main_rows = read(HERE / "main_comparison.csv")
    main_table = keyed(main_rows, ("instance", "k"), "main comparison")
    expected = {(name, str(k)) for name in benchmark for k in (2, 3, 4, 5)}
    require(set(main_table) == expected, "Main comparison benchmark keys differ")

    directory = HERE / "ksara_components_lb80/normalized"
    combined = keyed(read(directory / "summary.csv"), ("setting", "instance", "k"), "components")
    require(len(combined) == 996, "Expected 996 component rows")
    settings = {}
    for path in sorted(directory.glob("k*.csv")):
        rows = read(path)
        table = keyed(rows, ("instance", "k"), path.name)
        k = path.stem[1]
        require(set(table) == {(name, k) for name in benchmark}, f"Benchmark keys: {path.name}")
        for (name, k), row in table.items():
            require(combined[(path.stem, name, k)] == dict(setting=path.stem, **row),
                    f"Combined component row differs: {path.stem}/{name}")
        settings[path.stem] = table
    require(len(settings) == 12, "Expected 12 component configurations")

    icut = keyed(read(HERE / "icut/summary.csv"), ("instance", "k"), "ICUT")
    require(set(icut) == expected, "ICUT benchmark keys differ")
    for k in (2, 3, 4, 5):
        part = keyed(read(HERE / f"icut/k{k}.csv"), ("instance", "k"), f"ICUT k={k}")
        require(part == {key: row for key, row in icut.items() if key[1] == str(k)},
                f"ICUT combined/per-k mismatch: {k}")

    nukcp_dir = HERE / "nukcp/submitted_best_of_3"
    nukcp = keyed(read(nukcp_dir / "summary.csv"), ("instance", "k"), "Nu-k-CP summary")
    require(set(nukcp) == {key for key in expected if key[1] != "5"}, "Nu-k-CP benchmark keys differ")
    seeds = {}
    for k in (2, 3, 4):
        for seed in (1, 2, 3):
            part = keyed(read(nukcp_dir / f"k{k}-seed{seed}.csv"), ("instance", "k"), f"seed {seed}/k={k}")
            require(set(part) == {(name, str(k)) for name in benchmark}, "Nu-k-CP seed keys differ")
            require(all(row["seed"] == str(seed) for row in part.values()), "Nu-k-CP seed label differs")
            for key, row in part.items():
                seeds.setdefault(key, []).append(row)
    for key, row in nukcp.items():
        runs = seeds[key]
        values = [int(run["objective"]) for run in runs if run["objective"]]
        best = str(max(values)) if values else ""
        require(row["objective"] == best, f"Best-of-three objective differs: {key}")
        proof = any(run["exact"] == "1" and run["objective"] == best for run in runs)
        expected_proof = str(int(proof)) if best else ""
        require(row["exact"] == expected_proof, f"Best-of-three proof differs: {key}")
        if best:
            selected = next(run for run in runs if run["seed"] == row["selected_seed"])
            require(selected["objective"] == best and same_number(selected["runtime"], row["runtime"]),
                    f"Selected Nu-k-CP seed differs: {key}")

    for key, row in main_table.items():
        k = key[1]
        lb = "base" if k in ("2", "4") else "salb"
        source = settings[f"k{k}-{lb}-darm"][key]
        for target, field in (("ksara_objective", "final_objective"), ("ksara_exact", "final_exact"),
                              ("ksara_runtime_seconds", "runtime"), ("ksara_peak_rss_gib", "peak_rss_gib")):
            value = (source[field] or "0") if field == "final_exact" else source[field]
            require(same_number(row[target], value), f"Main K-SARA field differs: {key}/{target}")
        for field in ("objective", "exact", "runtime"):
            target = f"icut_{field}" if field != "runtime" else "icut_runtime_seconds"
            value = (icut[key][field] or "0") if field == "exact" else icut[key][field]
            require(same_number(row[target], value), f"Main ICUT field differs: {key}/{field}")
        if k != "5":
            for target, field in (("nukcp_objective", "objective"), ("nukcp_exact", "exact"),
                                  ("nukcp_selected_seed", "selected_seed"), ("nukcp_selected_run_seconds", "runtime")):
                value = (nukcp[key][field] or "0") if field == "exact" else nukcp[key][field]
                require(same_number(row[target], value), f"Main Nu-k-CP field differs: {key}/{target}")
            valid = sum(bool(run["objective"]) for run in seeds[key])
            require(int(row["nukcp_valid_runs"]) == valid, f"Nu-k-CP valid run count differs: {key}")

    aggregates = keyed(read(HERE / "aggregate_summary.csv"), ("k",), "aggregates")
    for k in ("2", "3", "4", "5"):
        rows = [row for row in main_rows if row["k"] == k]
        actual = {"ksara_proved": sum(row["ksara_exact"] == "1" for row in rows),
                  "icut_proved": sum(row["icut_exact"] == "1" for row in rows),
                  "ksara_icut_common_proofs": sum(row["ksara_exact"] == row["icut_exact"] == "1" for row in rows)}
        if k != "5":
            actual.update({
                "nukcp_proved": sum(row["nukcp_exact"] == "1" for row in rows),
                "ksara_nukcp_common_proofs": sum(row["ksara_exact"] == row["nukcp_exact"] == "1" for row in rows),
                "ksara_only_vs_nukcp_proofs": sum(row["ksara_exact"] == "1" and row["nukcp_exact"] != "1" for row in rows),
                "nukcp_only_vs_ksara_proofs": sum(row["ksara_exact"] != "1" and row["nukcp_exact"] == "1" for row in rows),
            })
            counts = {"win": 0, "tie": 0, "loss": 0}
            for row in rows:
                left, right = row["ksara_objective"], row["nukcp_objective"]
                if not (left and right):
                    continue
                outcome = "win" if int(left) > int(right) else "loss" if int(left) < int(right) else "tie"
                require(row["ksara_vs_nukcp"] == outcome, "W/T/L label differs")
                counts[outcome] += 1
            actual.update(paired_objectives=sum(counts.values()), wins=counts["win"], ties=counts["tie"], losses=counts["loss"])
        for field, value in actual.items():
            require(int(aggregates[(k,)][field]) == value, f"Aggregate differs: k={k}/{field}")
        print(f"k={k}: K-SARA {actual['ksara_proved']} proofs; ICUT {actual['icut_proved']} proofs"
              + (f"; Nu-k-CP {actual['nukcp_proved']} proofs; W/T/L {actual['wins']}/{actual['ties']}/{actual['losses']}" if k != "5" else ""))

    stats = json.loads((HERE / "ksara_components_lb80/paper_statistics.json").read_text())
    completed = smaller = tied = common = darm_proofs = drm_proofs = darm_pre = drm_pre = 0
    ratios = []
    for k in ("2", "3", "4", "5"):
        lb = "base" if k in ("2", "4") else "salb"
        darm, drm = settings[f"k{k}-{lb}-darm"], settings[f"k{k}-{lb}-drm"]
        for key in darm:
            a, b = darm[key], drm[key]
            darm_proofs += a["final_exact"] == "1"
            drm_proofs += b["final_exact"] == "1"
            darm_pre += a["preprocess_exact"] == "1"
            drm_pre += b["preprocess_exact"] == "1"
            if a["reduction_complete"] == b["reduction_complete"] == "1":
                completed += 1
                smaller += int(a["reduction_remaining"]) < int(b["reduction_remaining"])
                tied += int(a["reduction_remaining"]) == int(b["reduction_remaining"])
            if a["final_exact"] == b["final_exact"] == "1":
                common += 1
                ratios.append(float(b["runtime"]) / float(a["runtime"]))
    d = stats["darm_vs_drm"]
    require((completed, smaller, tied, common, darm_pre, drm_pre) ==
            (d["completed_pairs"], d["darm_smaller"], d["ties"], d["common_final_proved"], d["darm_preprocess_proved"], d["drm_preprocess_proved"]),
            "DARM paired statistics differ")
    ratio = math.exp(sum(map(math.log, ratios)) / len(ratios))
    require(math.isclose(ratio, d["common_proof_geomean_drm_over_darm"], rel_tol=1e-12), "DARM runtime ratio differs")
    print(f"Components: {completed} completed reduction pairs; {common} common proofs; DARM/DRM final proofs {darm_proofs}/{drm_proofs}; runtime ratio {ratio:.6f}")

    one = two = 0
    for key, row in main_table.items():
        proofs = [int(row[f"{method}_objective"]) for method in ("ksara", "icut", "nukcp") if row[f"{method}_exact"] == "1"]
        if proofs:
            require(len(set(proofs)) == 1, f"Conflicting optimality proofs: {key}")
            require(all(not row[f"{method}_objective"] or int(row[f"{method}_objective"]) <= proofs[0]
                        for method in ("ksara", "icut", "nukcp")), f"Objective exceeds a proved optimum: {key}")
            one += 1
            two += len(proofs) >= 2
    require((one, two) == (stats["proof_consistency"]["at_least_one_proof"], stats["proof_consistency"]["at_least_two_proofs"]), "Proof-consistency counts differ")
    print(f"Validated 332 main rows, 996 component runs, 747 Nu-k-CP seed runs, and 332 ICUT runs; {one} rows with a proof, {two} with multiple agreeing proofs.")


if __name__ == "__main__":
    main()
