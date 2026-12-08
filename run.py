
# run.py
#
# Examples:
#   py run.py ACDEFGHIKLMNPQRSTVWY
#   py run.py ACDEFGHIKLMNPQRSTVWY --length 12
#   py run.py ACDEFGHIKLMNPQRSTVWY --budget 30000 --time-limit 20 --dim 3
#   py run.py KAADEFGHIKLMNPQRSTVWY --mode full --params hh=-2,opposite=-3
#   py run.py ACDEFGHIKLMNPQRSTVWY --forbid "0,1,0;1,1,0"
#
# Input is an amino acid sequence, converted to residue types internally.

import argparse
import os
import tracemalloc

from protein import Problem, PRESETS, DEFAULT_DIM, show
from brute import branch_and_bound
from beam import beam_search, beam_width_for_budget
from annealing import simulated_annealing
from genetic import genetic_algorithm
from hybrid import hybrid
from visualize import plot_structure


ALGO_NAMES = ["bnb", "beam", "annealing", "genetic", "hybrid"]


def parse_params(text):
    out = {}

    for item in filter(None, text.split(",")):
        key, value = item.split("=")
        v = float(value)
        out[key.strip()] = int(v) if v == int(v) else v

    return out


def parse_forbidden(text):
    return [
        tuple(int(v) for v in cell.split(","))
        for cell in filter(None, text.split(";"))
    ]


def make_runner(name, prob, a):
    width = beam_width_for_budget(prob, a.budget)

    runners = {
        "bnb": lambda: branch_and_bound(
            prob,
            time_limit=a.time_limit
        ),

        "beam": lambda: beam_search(
            prob,
            beam_width=width,
            time_limit=a.time_limit,
            budget=a.budget
        ),

        "annealing": lambda: simulated_annealing(
            prob,
            budget=a.budget,
            seed=a.seed,
            time_limit=a.time_limit
        ),

        "genetic": lambda: genetic_algorithm(
            prob,
            budget=a.budget,
            seed=a.seed,
            time_limit=a.time_limit
        ),

        "hybrid": lambda: hybrid(
            prob,
            budget=a.budget,
            seed=a.seed,
            time_limit=a.time_limit
        ),
    }

    return runners[name]


def main():
    ap = argparse.ArgumentParser(
        description="Protein folding on a 2D/3D lattice"
    )

    ap.add_argument(
        "sequence",
        nargs="?",
        help="e.g. ACDEFGHIKLMNPQRSTVWY"
    )

    ap.add_argument(
        "--length",
        type=int,
        default=None,
        help="use only the first N residues of the sequence"
    )

    ap.add_argument(
        "--budget",
        type=int,
        default=20000,
        help="evaluations per algorithm"
    )

    ap.add_argument(
        "--time-limit",
        type=float,
        default=60.0,
        help="seconds per algorithm"
    )

    ap.add_argument(
        "--dim",
        type=int,
        choices=[2, 3],
        default=DEFAULT_DIM
    )

    ap.add_argument(
        "--mode",
        choices=list(PRESETS),
        default="hp"
    )

    ap.add_argument(
        "--params",
        default="",
        help="e.g. hh=-2,opposite=-1,same=1,pp=0,compact=0.01,surface=0.2"
    )

    ap.add_argument(
        "--forbid",
        default="",
        help='forbidden cells, e.g. "0,1,0;1,1,0"'
    )

    ap.add_argument(
        "--algos",
        default="auto",
        help="auto or comma list of: " + ",".join(ALGO_NAMES)
    )

    ap.add_argument(
        "--seed",
        type=int,
        default=0
    )

    a = ap.parse_args()

    # Validate computational limits.
    if a.budget <= 0:
        ap.error("--budget must be positive")

    if a.time_limit <= 0:
        ap.error("--time-limit must be positive")

    if a.length is not None and a.length <= 0:
        ap.error("--length must be positive")

    # Read sequence.
    seq = (a.sequence or input("Amino acid sequence: ")).strip()

    if a.length is not None:
        if a.length > len(seq):
            print(
                f"Input error: --length {a.length} is longer "
                f"than the sequence ({len(seq)})."
            )
            return

        seq = seq[:a.length]

    # Construct protein problem.
    try:
        prob = Problem(
            seq,
            dim=a.dim,
            mode=a.mode,
            params=parse_params(a.params),
            forbidden=parse_forbidden(a.forbid)
        )

    except (ValueError, TypeError) as e:
        print("Input error:", e)
        return

    # Display problem information.
    print(f"Sequence : {prob.sequence}  (length {prob.n})")
    print(f"Residues : {prob.chain}   ({prob.mode} model)")
    print(
        f"Lattice  : {prob.dim}D | budget {a.budget} evaluations "
        f"| time limit {a.time_limit}s"
    )
    print(f"Energy   : {prob.params}")

    if prob.forbidden:
        print(f"Forbidden cells: {sorted(prob.forbidden)}")

    # Select algorithms.
    if a.algos == "auto":
        names = ["beam", "annealing", "genetic", "hybrid"]

        if prob.n <= 14 and prob.bound_supported():
            names.insert(0, "bnb")

    else:
        names = [
            x.strip()
            for x in a.algos.split(",")
            if x.strip()
        ]

        bad = [x for x in names if x not in ALGO_NAMES]

        if bad:
            print(
                f"Input error: unknown algorithm(s) {bad}. "
                f"Choose from {ALGO_NAMES}"
            )
            return

        # Remove duplicate algorithm names.
        names = list(dict.fromkeys(names))

    # Execute algorithms and measure memory.
    results = {}

    for name in names:
        print(f"\nRunning {name}...")

        fn = make_runner(name, prob, a)

        tracemalloc.start()

        try:
            r = fn()
            _, peak = tracemalloc.get_traced_memory()

        except (ValueError, TypeError) as e:
            print(f"\n=== {name} ===")
            print(f"Skipped: {e}")
            continue

        finally:
            tracemalloc.stop()

        if r is None:
            print(
                f"\n=== {name} ===\n"
                "No result (time limit or trapped search)."
            )
            continue

        r["peak_kb"] = peak / 1024
        results[name] = r

        print(f"\n=== {name} ===")

        print(
            f"energy {r['energy']} | moves {r['moves']}"
            + (
                ""
                if "exact" not in r
                else f" | proven optimal: {r['exact']}"
            )
        )

        print(
            f"explored {r['explored']} | "
            f"valid {r['valid']} | "
            f"invalid {r['invalid']}"
        )

        print(
            f"time {r['time']:.3f}s | "
            f"peak memory {r['peak_kb']:.1f} KB"
        )

    if not results:
        print("\nNo algorithms produced a valid result.")
        return

    # Compare algorithm results.
    print("\n=== COMPARISON ===")

    print(
        f"{'algorithm':<11}"
        f"{'energy':>9}"
        f"{'explored':>10}"
        f"{'valid':>9}"
        f"{'invalid':>9}"
        f"{'time(s)':>9}"
        f"{'mem(KB)':>10}"
    )

    for name, r in results.items():
        print(
            f"{name:<11}"
            f"{r['energy']:>9.2f}"
            f"{r['explored']:>10}"
            f"{r['valid']:>9}"
            f"{r['invalid']:>9}"
            f"{r['time']:>9.2f}"
            f"{r['peak_kb']:>10.1f}"
        )

    # Select the best result.
    best_name = min(
        results,
        key=lambda k: results[k]["energy"]
    )

    best = results[best_name]

    coords = prob.coords(best["moves"])

    print(
        f"\nBest: {best_name} "
        f"(energy {best['energy']})\n"
    )

    print(show(prob.chain, coords))

    # Save visualization.
    os.makedirs("results", exist_ok=True)

    plot_structure(
        prob,
        coords,
        "results/structure.png",
        f"{best_name} | energy {best['energy']} | {prob.dim}D"
    )

    print("Picture saved to results/structure.png")


if __name__ == "__main__":
    main()
