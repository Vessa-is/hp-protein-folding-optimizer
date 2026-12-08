"""Paired, repeated benchmark with small-instance exact references.

Run: python robust_benchmark.py
Results are written separately from the original experiment artifacts.
"""

import csv
import os
import statistics
import tracemalloc

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from protein import Problem, random_protein, volume
from brute import brute_force
from beam import beam_search, beam_width_for_budget
from annealing import simulated_annealing
from genetic import genetic_algorithm
from hybrid import hybrid


LENGTHS = (8, 10, 12, 20, 40)
SEQUENCES_PER_LENGTH = 3
SEEDS = (0, 1, 2, 3, 4)
BUDGET = 3000
OUT = "results/robust"
ALGORITHMS = ("Beam", "Annealing", "Genetic", "Hybrid")


def run(name, problem, seed):
    if name == "Beam":
        return beam_search(problem, beam_width=beam_width_for_budget(problem, BUDGET),
                           budget=BUDGET)
    if name == "Annealing":
        return simulated_annealing(problem, budget=BUDGET, seed=seed)
    if name == "Genetic":
        return genetic_algorithm(problem, budget=BUDGET, seed=seed)
    return hybrid(problem, budget=BUDGET, seed=seed)


def write_csv(path, rows, fields):
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    raw = []
    for n in LENGTHS:
        for case in range(SEQUENCES_PER_LENGTH):
            # Paired design: every method sees exactly the same sequence.
            sequence = random_protein(n, 0.5, seed=10000 + 100 * n + case)
            problem = Problem(sequence, dim=3, mode="hp")
            optimum = brute_force(problem)["energy"] if n <= 10 else None
            for name in ALGORITHMS:
                # Beam is deterministic; repeating it with different seeds
                # would create duplicate observations, not independent trials.
                for seed in ((0,) if name == "Beam" else SEEDS):
                    tracemalloc.start()
                    try:
                        result = run(name, problem, seed)
                        peak_kb = tracemalloc.get_traced_memory()[1] / 1024
                    finally:
                        tracemalloc.stop()
                    if result is None:
                        raise RuntimeError(f"No fold: n={n}, case={case}, {name}")
                    coords = problem.coords(result["moves"])
                    if (coords is None or len(coords) != n or
                            result["energy"] != problem.energy(coords)):
                        raise AssertionError(f"Invalid result: n={n}, case={case}, {name}")
                    raw.append({
                        "n": n, "case": case, "sequence": sequence,
                        "algorithm": name, "seed": seed, "budget": BUDGET,
                        "energy": result["energy"], "optimum": optimum,
                        "gap": None if optimum is None else result["energy"] - optimum,
                        "explored": result["explored"], "valid": result["valid"],
                        "invalid": result["invalid"], "time_s": round(result["time"], 5),
                        "peak_python_kb": round(peak_kb, 2),
                    })
            print(f"Completed length {n}, case {case}", flush=True)

    fields = list(raw[0])
    write_csv(f"{OUT}/raw.csv", raw, fields)
    summary = []
    for n in LENGTHS:
        for name in ALGORITHMS:
            selected = [r for r in raw if r["n"] == n and r["algorithm"] == name]
            energies = [r["energy"] for r in selected]
            summary.append({
                "n": n, "algorithm": name, "runs": len(selected),
                "mean_energy": round(statistics.mean(energies), 3),
                "sd_energy": round(statistics.stdev(energies), 3)
                if len(energies) > 1 else 0,
                "best_energy": min(energies),
                "mean_gap_to_optimum": round(statistics.mean(r["gap"] for r in selected), 3)
                if selected[0]["optimum"] is not None else "",
                "mean_explored": round(statistics.mean(r["explored"] for r in selected), 1),
                "mean_time_s": round(statistics.mean(r["time_s"] for r in selected), 4),
                "mean_peak_python_kb": round(
                    statistics.mean(r["peak_python_kb"] for r in selected), 2),
            })
    write_csv(f"{OUT}/summary.csv", summary, list(summary[0]))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for name in ALGORITHMS:
        selected = [r for r in summary if r["algorithm"] == name]
        xs = [r["n"] for r in selected]
        axes[0].errorbar(xs, [r["mean_energy"] for r in selected],
                         yerr=[r["sd_energy"] for r in selected],
                         marker="o", capsize=3, label=name)
        axes[1].plot(xs, [r["mean_time_s"] for r in selected], marker="o", label=name)
    axes[0].set(xlabel="Residues", ylabel="Mean energy (lower is better)",
                title="Quality: 3 paired sequences per length")
    axes[1].set(xlabel="Residues", ylabel="Mean runtime (seconds)",
                title="Runtime at a 3,000-attempt budget")
    for axis in axes:
        axis.grid(alpha=0.3)
        axis.legend()
    fig.tight_layout()
    fig.savefig(f"{OUT}/quality_and_runtime.png", dpi=150)
    plt.close(fig)

    # Scores from different energy models have different scales. Compare
    # structural properties on matched sequences instead of raw scores.
    model_rows = []
    for case in range(SEQUENCES_PER_LENGTH):
        sequence = random_protein(20, 0.5, seed=10000 + 100 * 20 + case)
        for mode in ("hp", "full", "solvated"):
            problem = Problem(sequence, dim=3, mode=mode)
            for name in ("Beam", "Genetic"):
                for seed in ((0,) if name == "Beam" else SEEDS):
                    result = run(name, problem, seed)
                    coords = problem.coords(result["moves"])
                    model_rows.append({
                        "case": case, "sequence": sequence, "mode": mode,
                        "algorithm": name, "seed": seed, "energy": result["energy"],
                        "exposed_h_faces": problem.exposed_h_faces(coords),
                        "box_volume": volume(coords), "explored": result["explored"],
                    })
    write_csv(f"{OUT}/model_comparison.csv", model_rows, list(model_rows[0]))
    print(f"Saved {OUT}/raw.csv and {OUT}/summary.csv")


if __name__ == "__main__":
    main()
