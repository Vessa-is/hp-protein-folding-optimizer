# benchmark.py
# Standard HP benchmark chains fed through the amino-acid pipeline.
# 2D: compared with published best-known energies. I give these from memory:
#     VERIFY them in a source (e.g. Unger & Moult 1993) before citing.
# 3D: no reference values here, so only our own results are reported.
# Takes a while (my estimate: 10 minutes or more). Skip it if you are short on time.

import csv
import os
import statistics

from protein import Problem, hp_to_protein
from beam import beam_search, beam_width_for_budget
from annealing import simulated_annealing
from genetic import genetic_algorithm
from hybrid import hybrid

BENCH = [
    (20, "HPHPPHHPHPPHPHHPPHPH", -9),
    (24, "HHPPHPPHPPHPPHPPHPPHPPHH", -9),
    (25, "PPHPPHHPPPPHHPPPPHHPPPPHH", -8),
    (36, "PPPHHPPHHPPPPPHHHHHHHPPHHPPPPHHPPHPP", -14),
    (48, "PPHPPHHPPHHPPPPPHHHHHHHHHHPPPPPPHHPPHHPPHPPHHHHH", -23),
    (50, "HHPHPHPHPHHHHPHPPPHPPPHPPPPHPPPHPPPHHHHPHPHPHPHH", -21),
    (60, "PPHHHPHHHHHHHHPPPHHHHHHHHHHPHPPPHHHHHHHHHHHHPPPPHHHHHHPHHPHP", -36),
    (64, "HHHHHHHHHHHHPHPHPPHHPPHHPPHPPHHPPHHPPHPPHHPPHHPPHPHPHHHHHHHHHHHH", -42),
]
BUDGET, SEEDS = 10000, 3
rows = []


def summarize(dim, name, n, known, rs):
    e = [r["energy"] for r in rs]
    best = min(e)
    row = {"dim": dim, "algorithm": name, "n": n,
           "best_known_2d": known if dim == 2 else "n/a", "best": best,
           "mean": round(statistics.mean(e), 2), "std": round(statistics.pstdev(e), 2),
           "gap_pct": round(100 * (known - best) / abs(known), 1) if dim == 2 else "n/a",
           "mean_time_s": round(statistics.mean(r["time"] for r in rs), 2)}
    rows.append(row)
    print(row)


for dim in (2, 3):
    for n, hp_chain, known in BENCH:
        prob = Problem(hp_to_protein(hp_chain), dim=dim, mode="hp")
        assert prob.chain == hp_chain
        w = beam_width_for_budget(prob, BUDGET)
        summarize(dim, "Beam search", n, known,
                  [beam_search(prob, beam_width=w, budget=BUDGET)])
        summarize(dim, "Annealing", n, known,
                  [simulated_annealing(prob, budget=BUDGET, seed=s) for s in range(SEEDS)])
        summarize(dim, "Genetic", n, known,
                  [genetic_algorithm(prob, budget=BUDGET, seed=s) for s in range(SEEDS)])
        summarize(dim, "Hybrid", n, known,
                  [hybrid(prob, budget=BUDGET, seed=s) for s in range(SEEDS)])

os.makedirs("results", exist_ok=True)
with open("results/benchmark.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print("Saved results/benchmark.csv")
