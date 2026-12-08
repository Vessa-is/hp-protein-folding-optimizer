# hybrid.py
# Hybrid pipeline:
#   Beam Search (strong constructive candidates)
#     -> Genetic Algorithm seeded with them (explore / recombine)
#       -> Simulated Annealing from the best individuals (local refinement)
# Evaluation budget split: 30% beam, 40% GA, 30% annealing.
# If time_limit is given, it is split the same way.

import time
from beam import beam_search, beam_width_for_budget
from genetic import genetic_algorithm
from annealing import simulated_annealing


def merge_histories(parts):
    merged, best = [], float("inf")
    for offset, hist in parts:
        for idx, e in hist:
            if e < best:
                best = e
                merged.append((offset + idx, e))
    return merged


def hybrid(prob, budget=20000, seed=None, sa_starts=3, time_limit=None):
    if budget < 10:
        # The three-stage split cannot initialize GA at tiny budgets.
        result = simulated_annealing(prob, budget=budget, seed=seed,
                                     time_limit=time_limit)
        result["stage_energies"] = {"sa": result["energy"]}
        return result
    start = time.time()
    b_budget = int(0.3 * budget)
    g_budget = int(0.4 * budget)
    s_budget = budget - b_budget - g_budget
    t_beam = t_ga = t_sa = None
    if time_limit is not None:
        t_beam, t_ga, t_sa = 0.3 * time_limit, 0.4 * time_limit, 0.3 * time_limit
    totals = {"explored": 0, "valid": 0, "invalid": 0, "pruned": 0}
    parts, stage, offset = [], {}, 0

    def add(r):
        for key in totals:
            totals[key] += r.get(key, 0)

    # stage 1: beam search
    b = beam_search(prob, beam_width=beam_width_for_budget(prob, b_budget),
                    time_limit=t_beam, budget=b_budget)
    seeds = []
    best_e, best_moves = float("inf"), None
    if b is not None:
        add(b)
        parts.append((0, b["history"]))
        offset = b["explored"]
        seeds = b["finalists"][:30]
        stage["beam"] = b["energy"]
        best_e, best_moves = b["energy"], b["moves"]

    # stage 2: genetic algorithm seeded with the beam finalists
    g = genetic_algorithm(prob, budget=g_budget, seed=seed, seeds=seeds,
                          time_limit=t_ga)
    add(g)
    parts.append((offset, g["history"]))
    offset += g["explored"]
    stage["ga"] = g["energy"]
    if g["energy"] < best_e:
        best_e, best_moves = g["energy"], g["moves"]


    # stage 3: simulated annealing from the strongest GA individuals
    top = [mv for _, mv in g["population"][:sa_starts]]

    # If GA has no individuals, fall back to the best available structure.
    if not top and best_moves is not None:
        top = [best_moves]

    sa_best = best_e

    if top:
        per = max(1, s_budget // len(top))
        per_time = None if t_sa is None else t_sa / len(top)

        for i, mv in enumerate(top):
            r = simulated_annealing(
                prob,
                budget=per,
                t_start=0.5,
                seed=None if seed is None else seed * 100 + i,
                init_moves=mv,
                time_limit=per_time
            )
            add(r)
            parts.append((offset, r["history"]))
            offset += r["explored"]
            sa_best = min(sa_best, r["energy"])

            if r["energy"] < best_e:
                best_e, best_moves = r["energy"], r["moves"]

    stage["sa"] = sa_best


    return {"energy": best_e, "moves": best_moves, "coords": prob.coords(best_moves),
            "time": time.time() - start, "history": merge_histories(parts),
            "stage_energies": stage, **totals}


if __name__ == "__main__":
    from protein import Problem, random_protein
    from annealing import simulated_annealing as sa
    from genetic import genetic_algorithm as ga
    for n in (20, 30, 50):
        prob = Problem(random_protein(n, 0.5, n))
        B = 10000
        res = {
            "beam": beam_search(prob, beam_width=beam_width_for_budget(prob, B)),
            "annealing": sa(prob, budget=B, seed=0),
            "genetic": ga(prob, budget=B, seed=0),
            "hybrid": hybrid(prob, budget=B, seed=0),
        }
        print(f"--- n={n} (equal budget {B}) ---")
        for name, r in res.items():
            print(f"{name:<10} E {r['energy']:>5} | explored {r['explored']:>6} | {r['time']:.2f}s")
        print("hybrid stages:", res["hybrid"]["stage_energies"])
