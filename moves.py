# moves.py
# Local-improvement moves shared by Simulated Annealing and the Genetic Algorithm.

# 90-degree rotations of the direction letters about each axis
ROTATIONS = {
    "z": {"R": "U", "U": "L", "L": "D", "D": "R"},
    "x": {"U": "F", "F": "D", "D": "B", "B": "U"},
    "y": {"F": "R", "R": "B", "B": "L", "L": "F"},
}


def rotate_suffix(suffix, axis, times):
    """Rigidly rotate the tail of a fold about the bead where it starts."""
    table = ROTATIONS[axis]
    out = []
    for m in suffix:
        for _ in range(times):
            m = table.get(m, m)
        out.append(m)
    return "".join(out)


def local_move(prob, moves, rng):
    """Pivot rotation of the tail, or mutation of one move. The result may be
    invalid (overlap); the caller checks and rejects it."""
    i = rng.randrange(len(moves))
    if rng.random() < 0.5:
        axis = rng.choice("xyz" if prob.dim == 3 else "z")
        return moves[:i] + rotate_suffix(moves[i:], axis, rng.randint(1, 3))
    choices = [m for m in prob.move_set if m != moves[i]]
    return moves[:i] + rng.choice(choices) + moves[i + 1:]