# protein.py
# 2D HP lattice model

HYDROPHOBIC = set("AVLIMFWC")
MOVES = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}


def to_hp(sequence):
    """Convert an amino acid sequence to an H/P string."""
    return "".join("H" if aa in HYDROPHOBIC else "P" for aa in sequence)


def build_coords(moves):
    """Walk the move string from (0,0). Return the list of coordinates,
    or None if two beads land on the same spot (invalid)."""
    x, y = 0, 0
    coords = [(x, y)]
    seen = {(x, y)}
    for m in moves:
        dx, dy = MOVES[m]
        x, y = x + dx, y + dy
        if (x, y) in seen:
            return None
        seen.add((x, y))
        coords.append((x, y))
    return coords


def energy(hp, coords, contact_reward=-1):
    """-1 for each pair of H beads that are grid neighbors
    but not neighbors in the chain."""
    pos = {c: i for i, c in enumerate(coords)}
    e = 0
    for i, (x, y) in enumerate(coords):
        if hp[i] != "H":
            continue
        for dx, dy in ((1, 0), (0, 1)):
            j = pos.get((x + dx, y + dy))
            if j is not None and hp[j] == "H" and abs(i - j) > 1:
                e += contact_reward
    return e


def show(hp, coords):
    """Simple text picture of the fold."""
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    grid = {c: hp[i] for i, c in enumerate(coords)}
    lines = []
    for y in range(max(ys), min(ys) - 1, -1):
        lines.append("".join(grid.get((x, y), ".") for x in range(min(xs), max(xs) + 1)))
    return "\n".join(lines)


if __name__ == "__main__":
    hp = "HPPHPH"
    for moves in ["RRRRR", "RRULL", "RULLD", "RULDR"]:
        coords = build_coords(moves)
        if coords is None:
            print(moves, "-> invalid")
        else:
            print(moves, "-> energy", energy(hp, coords))
            print(show(hp, coords))
        print()