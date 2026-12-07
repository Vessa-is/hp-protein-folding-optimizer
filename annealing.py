# annealing.py
# Simulated Annealing with local moves (pivot rotations and point mutations).

import math
import random
import time
from moves import local_move


def simulated_annealing(prob, budget=20000, t_start=2.0, t_end=0.05, seed=None,
                        time_limit=None, init_moves=None):
    rng = random.Random(seed)
    scale = prob.energy_scale()
    T = t_start * scale
    alpha = ((t_end * scale) / T) ** (1 / max(1, budget - 1))
    stats = {"explored": 0, "valid": 0, "invalid": 0, "accepted": 0}
    start = time.time()

    cur = init_moves if init_moves else prob.random_structure(rng)
    coords = prob.coords(cur)
    if coords is None:
        cur = prob.random_structure(rng)
        coords = prob.coords(cur)
    cur_e = prob.energy(coords)
    stats["explored"] += 1
    stats["valid"] += 1
    best_e, best = cur_e, cur
    history = [(1, best_e)]       # (evaluation number, best energy so far)

    for it in range(budget - 1):
        if time_limit is not None and it % 256 == 0 and time.time() - start > time_limit:
            break
        cand = local_move(prob, cur, rng)
        stats["explored"] += 1
        c = prob.coords(cand)
        if c is None:
            stats["invalid"] += 1
        else:
            stats["valid"] += 1
            e = prob.energy(c)
            d = e - cur_e
            if d <= 0 or rng.random() < math.exp(-d / T):
                cur, cur_e = cand, e
                stats["accepted"] += 1
                if e < best_e:
                    best_e, best = e, cand
                    history.append((stats["explored"], e))
        T *= alpha

    return {"energy": best_e, "moves": best, "coords": prob.coords(best),
            "time": time.time() - start, "history": history, **stats}


if __name__ == "__main__":
    from protein import Problem, random_protein
    for n in (10, 20, 30, 50):
        prob = Problem(random_protein(n, 0.5, n))
        rs = [simulated_annealing(prob, budget=10000, seed=s) for s in range(3)]
        print(f"n={n} | energies {[r['energy'] for r in rs]} "
              f"| invalid {rs[0]['invalid']}/{rs[0]['explored']} "
              f"| {sum(r['time'] for r in rs) / 3:.2f}s")