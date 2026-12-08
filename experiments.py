# experiments.py
# Runs every experiment, saves CSV tables and graphs to results/final_<dim>d/.
# Set QUICK = True for a fast check run; set QUICK = False for the final run.

import csv
import os
import tracemalloc
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from protein import Problem, random_protein, show
from brute import brute_force, branch_and_bound
from beam import beam_search, beam_width_for_budget
from annealing import simulated_annealing
from genetic import genetic_algorithm
from hybrid import hybrid
from visualize import plot_structure

QUICK = True
DIM = 3
MODE = "hp"
OUT = f"results/final_{DIM}d"

if QUICK:
    LENGTHS = [10, 20, 30, 50]
    BUDGET, SEEDS = 5000, 2
    DENS_LENGTHS = [30]
    SWEEP_N, SWEEP_WIDTHS = 30, [5, 20, 50, 200]
    PRUNE_LENGTHS = [6, 8, 10]
    CONV_N, CONV_SEEDS = 30, 3
else:
    LENGTHS = [10, 20, 30, 50, 75, 100]
    BUDGET, SEEDS = 10000, 3
    DENS_LENGTHS = [30, 50]
    SWEEP_N, SWEEP_WIDTHS = 50, [5, 10, 20, 50, 100, 200, 500]
    PRUNE_LENGTHS = [6, 8, 10, 11]
    CONV_N, CONV_SEEDS = 50, 5

BNB_MAX, BNB_TIME = 12, 20
ALGOS = ["Branch & Bound", "Beam search", "Annealing", "Genetic", "Hybrid"]
STOCH = {"Annealing", "Genetic", "Hybrid"}

# Real peptides. VERIFY these sequences in UniProt/PDB before citing them.
REAL = {
    "spec example (20)": "ACDEFGHIKLMNPQRSTVWY",
    "insulin A chain (21)": "GIVEQCCTSICSLYQLENYCN",
    "insulin B chain (30)": "FVNQHLCGSHLVEALYLVCGERGFFYTPKT",
    "villin headpiece (35)": "LSDEDFKAVFGMTRSAFANLPLWKQQNLKKEKGLF",
}

FIELDS = ["exp", "algorithm", "label", "n", "dim", "mode", "sequence", "chain",
          "seed", "param", "energy", "time_s", "explored", "valid", "invalid",
          "valid_pct", "pruned", "pruned_pct_of_valid", "eliminated_pct",
          "searched_log10", "exact",
          "peak_kb", "moves"]
rows = []


def run_algo(name, prob, seed, budget, width=None):
    if name == "Branch & Bound":
        return branch_and_bound(prob, time_limit=BNB_TIME)
    if name == "Beam search":
        return beam_search(prob, beam_width=width or beam_width_for_budget(prob, budget),
                           budget=budget)
    if name == "Annealing":
        return simulated_annealing(prob, budget=budget, seed=seed)
    if name == "Genetic":
        return genetic_algorithm(prob, budget=budget, seed=seed)
    return hybrid(prob, budget=budget, seed=seed)


def measure_peak(name, prob, seed, budget, width=None):
    tracemalloc.start()
    run_algo(name, prob, seed, budget, width)
    peak = tracemalloc.get_traced_memory()[1] / 1024
    tracemalloc.stop()
    return peak


def add_row(exp, name, prob, label, seed, r, peak, param=None):
    pct, logfrac = prob.search_fraction(r["explored"])
    rows.append({
        "exp": exp, "algorithm": name, "label": label, "n": prob.n, "dim": prob.dim,
        "mode": prob.mode, "sequence": prob.sequence, "chain": prob.chain,
        "seed": seed, "param": param, "energy": r["energy"],
        "time_s": round(r["time"], 4), "explored": r["explored"],
        "valid": r["valid"], "invalid": r["invalid"],
        "valid_pct": round(100 * r["valid"] / max(1, r["explored"]), 2),
        "pruned": r.get("pruned", 0),
        "pruned_pct_of_valid": round(100 * r.get("pruned", 0) /
                                     max(1, r["valid"]), 2),
        # This is an estimate against all naive walks, not measured pruning.
        "eliminated_pct": round(pct, 8),
        "searched_log10": round(logfrac, 2), "exact": r.get("exact", False),
        "peak_kb": None if peak is None else round(peak, 1), "moves": r["moves"]})


def run_case(exp, prob, label, algos, seeds, budget, param=None, width=None):
    for name in algos:
        if name == "Branch & Bound" and (prob.n > BNB_MAX or not prob.bound_supported()):
            continue
        for s in (range(seeds) if name in STOCH else [0]):
            r = run_algo(name, prob, s, budget, width)
            if r is None:
                continue
            peak = measure_peak(name, prob, s, budget, width) if s == 0 else None
            add_row(exp, name, prob, label, s, r, peak, param)
    print(f"done {exp}: n={prob.n} {label} ({prob.dim}D, {prob.mode})")


def curve(history, grid):
    idx = np.array([h[0] for h in history])
    val = np.array([h[1] for h in history], dtype=float)
    out = np.full(len(grid), np.nan)
    pos = np.searchsorted(idx, grid, side="right") - 1
    ok = pos >= 0
    out[ok] = val[pos[ok]]
    return out


def save_csv(path, data, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(data)


def plot_by_length(key, ylabel, fname, logy=False, err=False):
    plt.figure(figsize=(7.5, 4.8))
    for algo in ALGOS:
        xs, ys, sd = [], [], []
        for n in LENGTHS:
            v = [r[key] for r in rows if r["exp"] == "scalability"
                 and r["algorithm"] == algo and r["n"] == n and r[key] is not None]
            if v:
                xs.append(n)
                ys.append(float(np.mean(v)))
                sd.append(float(np.std(v)))
        if not xs:
            continue
        if err:
            plt.errorbar(xs, ys, yerr=sd, marker="o", capsize=3, label=algo)
        else:
            plt.plot(xs, ys, marker="o", label=algo)
    if logy:
        plt.yscale("log")
    plt.xlabel("Chain length (residues)")
    plt.ylabel(ylabel)
    plt.title(f"{DIM}D lattice, equal budget {BUDGET} evaluations")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{OUT}/{fname}", dpi=150)
    plt.close()


def main():
    warnings.simplefilter("ignore")
    os.makedirs(OUT, exist_ok=True)

    # 1. scalability (random sequences, 50% hydrophobic)
    for n in LENGTHS:
        prob = Problem(random_protein(n, 0.5, 1000 + n), DIM, MODE)
        run_case("scalability", prob, "50% H", ALGOS, SEEDS, BUDGET)

    # 2. different protein complexity: hydrophobic density
    for n in DENS_LENGTHS:
        for d in (0.3, 0.5, 0.7):
            prob = Problem(random_protein(n, d, n * 10 + int(d * 10)), DIM, MODE)
            run_case("density", prob, f"{round(d * 100)}% H", ALGOS[1:], SEEDS, BUDGET)

    # 3. beam width sweep: quality versus cost
    prob = Problem(random_protein(SWEEP_N, 0.5, 77), DIM, MODE)
    for w in SWEEP_WIDTHS:
        run_case("beam_sweep", prob, "50% H", ["Beam search"], 1, BUDGET, param=w, width=w)

    # 4. effect of pruning: brute force versus Branch & Bound
    for n in PRUNE_LENGTHS:
        prob = Problem(random_protein(n, 0.5, 500 + n), DIM, MODE)
        for name, fn in (("Brute force", brute_force), ("Branch & Bound", branch_and_bound)):
            r = fn(prob)
            add_row("pruning", name, prob, "50% H", 0, r, None)
        a, b = rows[-2], rows[-1]
        if a["energy"] != b["energy"]:
            print("WARNING: brute force and Branch & Bound disagree at n =", n)
        print(f"done pruning n={n}: brute {a['explored']} nodes, B&B {b['explored']} nodes")

    # 5. convergence (multi-seed)
    prob = Problem(random_protein(CONV_N, 0.5, 3005), DIM, MODE)
    hist = {a: [] for a in ("Annealing", "Genetic", "Hybrid")}
    for a in hist:
        for s in range(CONV_SEEDS):
            hist[a].append(run_algo(a, prob, s, BUDGET)["history"])
    print("done convergence")

    # 6. real peptides under the HP and extended energy models
    for mode in ("hp", "extended"):
        for label, seq in REAL.items():
            prob = Problem(seq, DIM, mode)
            run_case(f"real_{mode}", prob, label, ALGOS[1:], SEEDS, BUDGET)

    # 7. 2D versus 3D
    for n in ([20] if QUICK else [20, 30]):
        seq = random_protein(n, 0.5, 2000 + n)
        for dim in (2, 3):
            prob = Problem(seq, dim, MODE)
            run_case("dim", prob, "50% H", ["Beam search", "Hybrid"], SEEDS, BUDGET)

    # 8. effect of the energy model: same sequence, three models
    seq = random_protein(30, 0.5, 4242)
    for mode in ("hp", "extended", "full"):
        prob = Problem(seq, DIM, mode)
        run_case("energy_models", prob, mode,
                 ["Beam search", "Annealing", "Hybrid"], SEEDS, BUDGET)
        r = run_algo("Hybrid", prob, 0, BUDGET)
        plot_structure(prob, prob.coords(r["moves"]), f"{OUT}/structure_{mode}.png",
                       f"Hybrid | {mode} model | energy {r['energy']:.2f} | {DIM}D")

    # ---------- tables ----------
    save_csv(f"{OUT}/raw_results.csv", rows, FIELDS)
    summary = []
    for algo in ALGOS:
        for n in LENGTHS:
            sel = [r for r in rows if r["exp"] == "scalability"
                   and r["algorithm"] == algo and r["n"] == n]
            if not sel:
                continue
            e = [r["energy"] for r in sel]
            peaks = [r["peak_kb"] for r in sel if r["peak_kb"] is not None]
            summary.append({
                "algorithm": algo, "n": n, "runs": len(sel),
                "mean_energy": round(float(np.mean(e)), 2),
                "std_energy": round(float(np.std(e)), 2), "best_energy": min(e),
                "mean_time_s": round(float(np.mean([r["time_s"] for r in sel])), 3),
                "mean_explored": round(float(np.mean([r["explored"] for r in sel]))),
                "mean_valid_pct": round(float(np.mean([r["valid_pct"] for r in sel])), 1),
                "mean_eliminated_pct": round(float(np.mean([r["eliminated_pct"] for r in sel])), 6),
                "mean_peak_kb": round(float(np.mean(peaks)), 1) if peaks else None})
    save_csv(f"{OUT}/summary.csv", summary, list(summary[0].keys()))
    for s in summary:
        print(s)
    save_csv(f"{OUT}/real_proteins.csv", [r for r in rows if r["exp"].startswith("real_")], FIELDS)
    save_csv(f"{OUT}/beam_sweep.csv", [r for r in rows if r["exp"] == "beam_sweep"], FIELDS)
    save_csv(f"{OUT}/pruning_effect.csv", [r for r in rows if r["exp"] == "pruning"], FIELDS)
    save_csv(f"{OUT}/dim_comparison.csv", [r for r in rows if r["exp"] == "dim"], FIELDS)
    save_csv(f"{OUT}/energy_models.csv", [r for r in rows if r["exp"] == "energy_models"], FIELDS)

    # ---------- graphs ----------
    plot_by_length("energy", "Mean best energy (lower is better; bars = std)",
                   "energy_vs_length.png", err=True)
    plot_by_length("time_s", "Mean runtime (s, log scale)", "runtime_vs_length.png", logy=True)
    plot_by_length("peak_kb", "Peak Python memory (KB)", "memory_vs_length.png")
    plot_by_length("explored", "Configurations explored (log scale)",
                   "explored_vs_length.png", logy=True)
    plot_by_length("valid_pct", "Valid configurations (% of explored)", "valid_vs_length.png")
    plot_by_length("searched_log10", "log10(explored attempts / naive walks)",
                   "searched_fraction_vs_length.png")

    # pruning effect
    plt.figure(figsize=(7, 4.5))
    for name in ("Brute force", "Branch & Bound"):
        pts = [(r["n"], r["explored"]) for r in rows
               if r["exp"] == "pruning" and r["algorithm"] == name]
        if pts:
            plt.plot(*zip(*pts), marker="o", label=name)
    plt.yscale("log")
    plt.xlabel("Chain length")
    plt.ylabel("Nodes explored (log scale)")
    plt.title("Effect of the Branch & Bound bound")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{OUT}/pruning_effect.png", dpi=150)
    plt.close()

    # beam width sweep
    sw = [r for r in rows if r["exp"] == "beam_sweep"]
    if sw:
        fig, ax1 = plt.subplots(figsize=(7, 4.5))
        ax1.plot([r["param"] for r in sw], [r["energy"] for r in sw], "o-", color="tab:blue")
        ax1.set_xscale("log")
        ax1.set_xlabel("Beam width")
        ax1.set_ylabel("Best energy", color="tab:blue")
        ax2 = ax1.twinx()
        ax2.plot([r["param"] for r in sw], [r["explored"] for r in sw], "s--", color="tab:red")
        ax2.set_yscale("log")
        ax2.set_ylabel("States explored", color="tab:red")
        plt.title(f"Beam width: quality vs cost (n={SWEEP_N})")
        fig.tight_layout()
        plt.savefig(f"{OUT}/beam_sweep.png", dpi=150)
        plt.close()

    # convergence
    grid = np.linspace(1, BUDGET, 200)
    plt.figure(figsize=(7.5, 4.8))
    for a, hs in hist.items():
        curves = np.array([curve(h, grid) for h in hs])
        plt.plot(grid, np.nanmean(curves, axis=0), label=a)
        plt.fill_between(grid, np.nanmin(curves, axis=0), np.nanmax(curves, axis=0), alpha=0.15)
    plt.xlabel("Evaluations")
    plt.ylabel("Best energy so far (line = mean, band = min..max over seeds)")
    plt.title(f"Convergence, n={CONV_N}")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{OUT}/convergence.png", dpi=150)
    plt.close()

    # density comparison
    dn = DENS_LENGTHS[0]
    dens = [r for r in rows if r["exp"] == "density" and r["n"] == dn]
    if dens:
        labels = ["30% H", "50% H", "70% H"]
        plt.figure(figsize=(7.5, 4.8))
        for k, algo in enumerate(ALGOS[1:]):
            vals = []
            for lb in labels:
                v = [r["energy"] for r in dens if r["algorithm"] == algo and r["label"] == lb]
                vals.append(float(np.mean(v)) if v else 0)
            plt.bar(np.arange(3) + k * 0.2, vals, width=0.2, label=algo)
        plt.xticks(np.arange(3) + 0.3, labels)
        plt.ylabel("Mean best energy")
        plt.title(f"Effect of hydrophobic density (n={dn})")
        plt.legend()
        plt.tight_layout()
        plt.savefig(f"{OUT}/density_comparison.png", dpi=150)
        plt.close()

    # best structure found at the longest length
    top = max(LENGTHS)
    best = min((r for r in rows if r["exp"] == "scalability" and r["n"] == top),
               key=lambda r: r["energy"])
    prob = Problem(best["sequence"], DIM, MODE)
    coords = prob.coords(best["moves"])
    plot_structure(prob, coords, f"{OUT}/best_structure.png",
                   f"{best['algorithm']} | n={top} | energy {best['energy']} | {DIM}D")
    with open(f"{OUT}/example_structure.txt", "w") as f:
        f.write(f"{best['algorithm']} | n={top} | energy {best['energy']}\n")
        f.write(f"{prob.sequence}\n{prob.chain}\n{best['moves']}\n\n")
        f.write(show(prob.chain, coords))
    print(f"Finished. Check {OUT}/")


if __name__ == "__main__":
    main()
