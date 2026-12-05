# brute.py
# Exhaustive search with early overlap rejection (backtracking)

import time
from protein import MOVES, energy


def brute_force(hp):
    n = len(hp)
    best = {"energy": 1, "moves": None}
    stats = {"valid": 0, "invalid": 0}

    def dfs(coords, visited, moves):
        if len(coords) == n:
            stats["valid"] += 1
            e = energy(hp, coords)
            if e < best["energy"]:
                best["energy"] = e
                best["moves"] = "".join(moves)
            return
        x, y = coords[-1]
        for m, (dx, dy) in MOVES.items():
            if not moves and m != "R":  # symmetry reduction: first move fixed
                continue
            nxt = (x + dx, y + dy)
            if nxt in visited:
                stats["invalid"] += 1
                continue
            coords.append(nxt)
            visited.add(nxt)
            moves.append(m)
            dfs(coords, visited, moves)
            moves.pop()
            visited.remove(nxt)
            coords.pop()

    dfs([(0, 0)], {(0, 0)}, [])
    return best["energy"], best["moves"], stats["valid"], stats["invalid"]


if __name__ == "__main__":
    for hp in ["HPPHPH", "HPHPPHHPHPPH", "HPPHPHPHHPPHPH"]:
        t = time.time()
        e, moves, valid, invalid = brute_force(hp)
        print(hp, "| best energy", e, "| moves", moves,
              "| valid", valid, "| invalid", invalid,
              "| time", round(time.time() - t, 3), "s")
