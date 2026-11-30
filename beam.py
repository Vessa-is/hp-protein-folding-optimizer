# beam.py
# Beam Search: build the chain bead by bead, keep only the best `beam_width`
# partial folds per level. Uses symmetry reduction, duplicate-state elimination,
# and incremental energy (only the new bead's contacts are computed).

import time
from protein import MOVES


def beam_width_for_budget(prob, budget):
    """Beam width whose generated states roughly match an evaluation budget."""
    branch = len(prob.move_set) - 1
    return max(1, int(budget // (branch * (prob.n - 1))))


def beam_search(prob, beam_width=100, time_limit=None, dedup=True):
    n = prob.n
    start = time.time()
    stats = {"explored": 0, "valid": 0, "invalid": 0, "pruned": 0,
             "duplicates": 0, "symmetry_skipped": 0}
    chain = prob.chain
    compact = prob.params["compact"]
    # state: (energy, moves, last cell, cell->index dict, bounding box)
    beam = [(0, "", (0, 0, 0), {(0, 0, 0): 0}, (0, 0, 0, 0, 0, 0))]

    for k in range(1, n):
        cands = []
        for si, (e, moves, last, pos, bb) in enumerate(beam):
            allowed = prob.allowed(moves)
            stats["symmetry_skipped"] += len(prob.move_set) - len(allowed)
            x, y, z = last
            for m in allowed:
                dx, dy, dz = MOVES[m]
                nxt = (x + dx, y + dy, z + dz)
                stats["explored"] += 1
                if nxt in pos or nxt in prob.forbidden:
                    stats["invalid"] += 1
                    continue
                stats["valid"] += 1
                e2 = e + prob.delta(pos, k, nxt)
                bb2 = (min(bb[0], nxt[0]), max(bb[1], nxt[0]),
                       min(bb[2], nxt[1]), max(bb[3], nxt[1]),
                       min(bb[4], nxt[2]), max(bb[5], nxt[2]))
                vol = ((bb2[1] - bb2[0] + 1) * (bb2[3] - bb2[2] + 1)
                       * (bb2[5] - bb2[4] + 1))
                cands.append((e2, vol, si, m, nxt, bb2))

        if not cands:
            return None                      # every partial fold got trapped
        # rank by energy (plus compactness term), then by smaller bounding box
        cands.sort(key=lambda c: (c[0] + compact * c[1], c[1]))

        selected = []
        seen = set()
        for e2, vol, si, m, nxt, bb2 in cands:
            if len(selected) >= beam_width:
                break
            parent = beam[si]
            new_pos = dict(parent[3])
            new_pos[nxt] = k
            if dedup:
                key = (nxt, frozenset((cell, chain[i]) for cell, i in new_pos.items()))
                if key in seen:
                    stats["duplicates"] += 1
                    continue
                seen.add(key)
            selected.append((e2, parent[1] + m, nxt, new_pos, bb2))
        stats["pruned"] += len(cands) - len(selected)
        beam = selected

        if time_limit is not None and time.time() - start > time_limit:
            return None

    finals = sorted((prob.energy(prob.coords(s[1])), s[1]) for s in beam)
    best_e, best_moves = finals[0]
    return {"energy": best_e, "moves": best_moves,
            "coords": prob.coords(best_moves),
            "finalists": [mv for _, mv in finals],
            "time": time.time() - start,
            "history": [(stats["explored"], best_e)], **stats}


if __name__ == "__main__":
    from protein import Problem, random_protein
    for n in (8, 10, 20, 30):
        prob = Problem(random_protein(n, 0.5, n))
        for w in (5, 50, 500):
            r = beam_search(prob, beam_width=w)
            pct, _ = prob.search_fraction(r["explored"])
            print(f"n={n} width={w} | E {r['energy']} | explored {r['explored']} "
                  f"| pruned {r['pruned']} | dup {r['duplicates']} "
                  f"| eliminated {pct:.6f}% | {r['time']:.3f}s")