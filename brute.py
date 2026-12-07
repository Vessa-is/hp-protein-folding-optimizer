# brute.py
# Exact search (depth-first) with early overlap rejection and symmetry reduction.
# brute_force: no bound.  branch_and_bound: prunes branches that cannot beat the best.

import time
from protein import MOVES, volume


def exact_search(prob, use_bound=True, time_limit=None):
    if use_bound and not prob.bound_supported():
        raise ValueError("Branch & Bound needs HP-like parameters "
                         "(only hh negative). Use mode='hp'.")
    n = prob.n
    stats = {"explored": 0, "valid": 0, "invalid": 0, "pruned": 0}
    future = prob.future_contacts() if use_bound else None
    hh = prob.params["hh"]
    compact = prob.params["compact"]
    pos = {(0, 0, 0): 0}
    cells = [(0, 0, 0)]
    moves = []
    best = {"e": float("inf"), "moves": None}
    history = []
    state = {"timed_out": False}
    start = time.time()

    def dfs(k, cell, e):
        if k == n:
            total = e + (compact * volume(cells) if compact else 0)
            if total < best["e"]:
                best["e"] = total
                best["moves"] = "".join(moves)
                history.append((stats["explored"], total))
            return
        for m in prob.allowed("".join(moves)):
            if state["timed_out"]:
                return
            stats["explored"] += 1
            if (time_limit is not None and stats["explored"] % 1024 == 0
                    and time.time() - start > time_limit):
                state["timed_out"] = True
                return
            dx, dy, dz = MOVES[m]
            nxt = (cell[0] + dx, cell[1] + dy, cell[2] + dz)
            if nxt in pos or nxt in prob.forbidden:
                stats["invalid"] += 1
                continue
            stats["valid"] += 1
            e2 = e + prob.delta(pos, k, nxt)
            if use_bound and e2 + hh * future[k + 1] >= best["e"]:
                stats["pruned"] += 1      # this whole subtree cannot beat the best
                continue
            pos[nxt] = k
            cells.append(nxt)
            moves.append(m)
            dfs(k + 1, nxt, e2)
            moves.pop()
            cells.pop()
            del pos[nxt]

    dfs(1, (0, 0, 0), 0)
    if best["moves"] is None:
        return None
    return {"energy": best["e"], "moves": best["moves"],
            "coords": prob.coords(best["moves"]),
            "time": time.time() - start, "exact": not state["timed_out"],
            "history": history, **stats}


def brute_force(prob, time_limit=None):
    return exact_search(prob, use_bound=False, time_limit=time_limit)


def branch_and_bound(prob, time_limit=None):
    return exact_search(prob, use_bound=True, time_limit=time_limit)


if __name__ == "__main__":
    from protein import Problem, random_protein
    for n in (6, 8, 10):
        prob = Problem(random_protein(n, 0.5, n))
        a, b = brute_force(prob), branch_and_bound(prob)
        print(f"n={n} {prob.chain} | brute: E {a['energy']} explored {a['explored']} "
              f"{a['time']:.2f}s | B&B: E {b['energy']} explored {b['explored']} "
              f"pruned {b['pruned']} {b['time']:.2f}s")