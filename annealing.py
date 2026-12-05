# annealing.py
# Simulated Annealing for the 2D HP lattice model

import math
import random
import time
from protein import build_coords, energy

ROT = {"U": "R", "R": "D", "D": "L", "L": "U"}  # rotate 90 degrees clockwise


def rotate(m, times):
    for _ in range(times):
        m = ROT[m]
    return m


def propose(moves, rng):
    """Local move: pivot rotation or single-move mutation."""
    i = rng.randrange(len(moves))
    if rng.random() < 0.5:
        t = rng.randint(1, 3)
        return moves[:i] + "".join(rotate(m, t) for m in moves[i:])
    new = rng.choice([m for m in "UDLR" if m != moves[i]])
    return moves[:i] + new + moves[i + 1:]


def simulated_annealing(hp, iterations=20000, t_start=2.0, t_end=0.05,
                        seed=None, time_limit=None, init_moves=None):
    rng = random.Random(seed)
    n = len(hp)
    cur_moves = init_moves if init_moves else "R" * (n - 1)
    cur_e = energy(hp, build_coords(cur_moves))
    best_moves, best_e = cur_moves, cur_e
    stats = {"proposed": 0, "valid": 0, "invalid": 0, "accepted": 0}
    history = []  # best energy so far at each iteration (for convergence plots)
    start = time.time()
    alpha = (t_end / t_start) ** (1 / max(1, iterations - 1))
    T = t_start

    for _ in range(iterations):
        if time_limit is not None and time.time() - start > time_limit:
            break
        stats["proposed"] += 1
        cand = propose(cur_moves, rng)
        coords = build_coords(cand)
        if coords is None:
            stats["invalid"] += 1
        else:
            stats["valid"] += 1
            e = energy(hp, coords)
            d = e - cur_e
            if d <= 0 or rng.random() < math.exp(-d / T):
                cur_moves, cur_e = cand, e
                stats["accepted"] += 1
                if e < best_e:
                    best_moves, best_e = cand, e
        history.append(best_e)
        T *= alpha

    return {"energy": best_e, "moves": best_moves,
            "coords": build_coords(best_moves),
            "time": time.time() - start, "history": history, **stats}


if __name__ == "__main__":
    chains = ["HPPHPH", "HPHPPHHPHPPH", "HPPHPHPHHPPHPH",
              "HPHPPHHPHPPHPHHPPHPH", "PPHPPHHPPPPHHPPPPHHPPPPHH"]
    for hp in chains:
        results = [simulated_annealing(hp, seed=s) for s in range(5)]
        energies = [r["energy"] for r in results]
        t = sum(r["time"] for r in results) / len(results)
        print(f"n={len(hp)} | energies over 5 seeds {energies} | best {min(energies)} "
              f"| avg time {t:.2f}s | invalid {results[0]['invalid']}/{results[0]['proposed']}")
