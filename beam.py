# beam.py
# Beam Search for the 2D HP lattice model

import time
from protein import MOVES, energy


def beam_search(hp, beam_width=100, time_limit=None):
    n = len(hp)
    start = time.time()
    stats = {"generated": 0, "valid": 0, "invalid": 0,
             "pruned": 0, "symmetry_skipped": 0}
    timed_out = False

    # symmetry reduction: first move is always R
    beam = [("R", [(0, 0), (1, 0)])]

    for _ in range(2, n):
        candidates = []
        for moves, coords in beam:
            occupied = set(coords)
            x, y = coords[-1]
            turned = any(m != "R" for m in moves)
            for m, (dx, dy) in MOVES.items():
                # symmetry reduction: first turn must be U (mirror image of D)
                if not turned and m == "D":
                    stats["symmetry_skipped"] += 1
                    continue
                stats["generated"] += 1
                nxt = (x + dx, y + dy)
                if nxt in occupied:
                    stats["invalid"] += 1
                    continue
                stats["valid"] += 1
                new_coords = coords + [nxt]
                score = energy(hp[:len(new_coords)], new_coords)
                xs = [c[0] for c in new_coords]
                ys = [c[1] for c in new_coords]
                area = (max(xs) - min(xs) + 1) * (max(ys) - min(ys) + 1)
                candidates.append((score, area, moves + m, new_coords))

        if not candidates:
            return None  # beam got trapped

        # keep only the best beam_width partial folds (lowest energy, then most compact)
        candidates.sort(key=lambda c: (c[0], c[1]))
        stats["pruned"] += max(0, len(candidates) - beam_width)
        beam = [(c[2], c[3]) for c in candidates[:beam_width]]

        if time_limit is not None and time.time() - start > time_limit:
            timed_out = True
            break

    if timed_out:
        return None
    moves, coords = beam[0]
    total_nodes = sum(3 ** k for k in range(1, n - 1))  # nodes in the full search tree
    eliminated = max(0.0, 100 * (1 - stats["generated"] / total_nodes))
    return {"energy": energy(hp, coords), "moves": moves, "coords": coords, "finalists": [m for m, _ in beam],
            "time": time.time() - start, "eliminated_pct": eliminated, **stats}


if __name__ == "__main__":
    for hp in ["HPPHPH", "HPHPPHHPHPPH", "HPPHPHPHHPPHPH",
               "HPHPPHHPHPPHPHHPPHPH"]:
        for width in [5, 50, 500]:
            r = beam_search(hp, beam_width=width)
            print(f"n={len(hp)} width={width} | energy {r['energy']} | moves {r['moves']} "
                  f"| generated {r['generated']} | invalid {r['invalid']} "
                  f"| pruned {r['pruned']} | eliminated {r['eliminated_pct']:.2f}% "
                  f"| time {r['time']:.3f}s")