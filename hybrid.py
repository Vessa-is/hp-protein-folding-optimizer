# hybrid.py
# Hybrid: Beam Search seeds, then Simulated Annealing refines them

import time
from beam import beam_search
from annealing import simulated_annealing


def hybrid(hp, beam_width=50, n_seeds=5, sa_iterations=5000,
           t_start=0.8, seed=None):
    start = time.time()
    b = beam_search(hp, beam_width=beam_width)
    if b is None:
        return None
    explored = b["generated"]
    valid, invalid = b["valid"], b["invalid"]
    best = {"energy": b["energy"], "moves": b["moves"]}
    running = b["energy"]
    history = [running]

    for k, moves in enumerate(b["finalists"][:n_seeds]):
        s = None if seed is None else seed + k
        r = simulated_annealing(hp, iterations=sa_iterations, t_start=t_start,
                                seed=s, init_moves=moves)
        explored += r["proposed"]
        valid += r["valid"]
        invalid += r["invalid"]
        for h in r["history"]:
            running = min(running, h)
            history.append(running)
        if r["energy"] < best["energy"]:
            best = {"energy": r["energy"], "moves": r["moves"]}

    return {"energy": best["energy"], "moves": best["moves"],
            "time": time.time() - start, "explored": explored,
            "valid": valid, "invalid": invalid, "history": history}


if __name__ == "__main__":
    from annealing import simulated_annealing as sa
    chains = ["HPHPPHHPHPPHPHHPPHPH",
              "PPHPPHHPPPPHHPPPPHHPPPPHH",
              "PPPHHPPHHPPPPPHHHHHHHPPHHPPPPHHPPHPP"]
    for hp in chains:
        print(f"--- n={len(hp)} ---")
        bs = beam_search(hp, beam_width=50)
        print(f"beam width 50     : energy {bs['energy']} | explored {bs['generated']} | {bs['time']:.2f}s")
        sas = [sa(hp, seed=s) for s in range(5)]
        print(f"annealing 5 seeds : best {min(r['energy'] for r in sas)} | energies {[r['energy'] for r in sas]}")
        hs = [hybrid(hp, seed=s) for s in range(5)]
        print(f"hybrid 5 seeds    : best {min(r['energy'] for r in hs)} | energies {[r['energy'] for r in hs]} "
              f"| explored {hs[0]['explored']} | {hs[0]['time']:.2f}s")