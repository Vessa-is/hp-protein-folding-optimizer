# protein.py
# Core model: amino acid sequence -> lattice structure, energy function, constraints.

import math
import random

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
H_LETTERS = "AVLIMFWC"            # hydrophobic
POS_LETTERS = "KRH"               # positively charged (extended models)
NEG_LETTERS = "DE"                # negatively charged (extended models)
P_LETTERS = "DEKRSTNQGHPY"        # everything that is not hydrophobic (HP model)

MOVES = {"U": (0, 1, 0), "D": (0, -1, 0), "L": (-1, 0, 0), "R": (1, 0, 0),
         "F": (0, 0, 1), "B": (0, 0, -1)}
MOVE_SETS = {2: "UDLR", 3: "UDLRFB"}
DEFAULT_DIM = 3
ALL_DIRS = tuple(MOVES.values())
POS_DIRS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))   # each pair counted once

# Energy parameters (lower energy = better fold)
#   hh: H-H contact, opposite: +/- contact, same: +/+ or -/- contact,
#   pp: P-P contact, compact: bounding-box volume, surface: exposed H faces
PRESETS = {
    "hp": {"hh": -1, "opposite": 0, "same": 0, "pp": 0, "compact": 0, "surface": 0},
    "extended": {"hh": -2, "opposite": -1, "same": 1, "pp": 0,
                 "compact": 0, "surface": 0},
    "full": {"hh": -2, "opposite": -1, "same": 1, "pp": 0,
             "compact": 0.05, "surface": 0},
    "solvated": {"hh": -2, "opposite": -1, "same": 1, "pp": 0,
                 "compact": 0.05, "surface": 0.2},
}


def clean(sequence):
    sequence = sequence.strip().upper()
    bad = set(sequence) - set(AMINO_ACIDS)
    if bad:
        raise ValueError(f"Not amino acid letters: {sorted(bad)}. "
                         f"Valid letters: {AMINO_ACIDS}")
    return sequence


def to_hp(sequence):
    """Amino acids -> H/P string, e.g. ACDEF... -> HHPPH..."""
    return "".join("H" if aa in H_LETTERS else "P" for aa in clean(sequence))


def to_types(sequence, mode="hp"):
    """Amino acids -> residue types. hp: H/P. Other modes: H, P, + (K,R,H), - (D,E)."""
    sequence = clean(sequence)
    if mode == "hp":
        return to_hp(sequence)
    out = []
    for aa in sequence:
        if aa in H_LETTERS:
            out.append("H")
        elif aa in POS_LETTERS:
            out.append("+")
        elif aa in NEG_LETTERS:
            out.append("-")
        else:
            out.append("P")
    return "".join(out)


def random_protein(n, density, seed=None):
    """Random amino acid sequence; about `density` of the residues are hydrophobic."""
    rng = random.Random(seed)
    return "".join(rng.choice(H_LETTERS) if rng.random() < density
                   else rng.choice(P_LETTERS) for _ in range(n))


def hp_to_protein(hp):
    """Turn an H/P benchmark chain into an amino acid sequence (cycling letters)."""
    h = p = 0
    out = []
    for c in hp:
        if c == "H":
            out.append(H_LETTERS[h % len(H_LETTERS)])
            h += 1
        else:
            out.append(P_LETTERS[p % len(P_LETTERS)])
            p += 1
    return "".join(out)


def volume(coords):
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]
    return ((max(xs) - min(xs) + 1) * (max(ys) - min(ys) + 1)
            * (max(zs) - min(zs) + 1))


def show(chain, coords):
    """Text picture of a fold: one grid per z-layer."""
    grid = {c: chain[i] for i, c in enumerate(coords)}
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]
    out = []
    for z in range(min(zs), max(zs) + 1):
        out.append(f"layer z={z}")
        for y in range(max(ys), min(ys) - 1, -1):
            out.append("".join(grid.get((x, y, z), ".")
                               for x in range(min(xs), max(xs) + 1)))
        out.append("")
    return "\n".join(out)


class Problem:
    """One folding problem: sequence + lattice + energy model + constraints."""

    def __init__(self, sequence, dim=DEFAULT_DIM, mode="hp", params=None,
                 forbidden=None):
        if dim not in MOVE_SETS:
            raise ValueError("dim must be 2 or 3")
        if mode not in PRESETS:
            raise ValueError(f"mode must be one of {list(PRESETS)}")
        self.sequence = clean(sequence)
        if len(self.sequence) < 3:
            raise ValueError("Sequence must have at least 3 amino acids")
        self.n = len(self.sequence)
        self.dim = dim
        self.mode = mode
        self.params = dict(PRESETS[mode])
        for key, value in (params or {}).items():
            if key not in self.params:
                raise ValueError(f"Unknown parameter {key!r}; "
                                 f"valid: {list(self.params)}")
            self.params[key] = value
        self.chain = to_types(self.sequence, mode)
        self.move_set = MOVE_SETS[dim]
        self.forbidden = {tuple(c) for c in (forbidden or [])}
        if (0, 0, 0) in self.forbidden:
            raise ValueError("The origin (0,0,0) cannot be forbidden")
        # Symmetry reduction is only valid when there are no obstacles.
        self.symmetry = not self.forbidden

        p = self.params
        self.pair_table = {}
        for a in "HP+-":
            for b in "HP+-":
                if a == "H" and b == "H":
                    v = p["hh"]
                elif {a, b} == {"+", "-"}:
                    v = p["opposite"]
                elif a == b and a in "+-":
                    v = p["same"]
                elif a == "P" and b == "P":
                    v = p["pp"]
                else:
                    v = 0
                self.pair_table[(a, b)] = v

    # ---------- representation ----------
    def coords(self, moves):
        """Walk the move string from (0,0,0). None if the fold overlaps itself
        or enters a forbidden cell (invalid structure)."""
        cell = (0, 0, 0)
        out = [cell]
        seen = {cell}
        forb = self.forbidden
        for m in moves:
            dx, dy, dz = MOVES[m]
            cell = (cell[0] + dx, cell[1] + dy, cell[2] + dz)
            if cell in seen or cell in forb:
                return None
            seen.add(cell)
            out.append(cell)
        return out

    def random_structure(self, rng, tries=500):
        """Random valid fold (self-avoiding random walk with restarts)."""
        for _ in range(tries):
            cell = (0, 0, 0)
            occ = {cell}
            moves = []
            ok = True
            for _ in range(self.n - 1):
                options = []
                for m in self.move_set:
                    dx, dy, dz = MOVES[m]
                    nxt = (cell[0] + dx, cell[1] + dy, cell[2] + dz)
                    if nxt not in occ and nxt not in self.forbidden:
                        options.append((m, nxt))
                if not options:
                    ok = False
                    break
                m, nxt = rng.choice(options)
                moves.append(m)
                occ.add(nxt)
                cell = nxt
            if ok:
                return "".join(moves)
        raise RuntimeError("Could not build a valid random structure")

    # ---------- search-space reduction ----------
    def allowed(self, moves):
        """Moves worth trying after prefix `moves`. Symmetry reduction: first move
        is R, first turn is U, first move out of the plane is F (the other
        choices are rotated or mirrored copies of the same fold)."""
        if not self.symmetry:
            return self.move_set
        if not moves:
            return "R"
        if all(m == "R" for m in moves):
            return "RU"
        if self.dim == 3 and not any(m in "FB" for m in moves):
            return "UDLRF"
        return self.move_set

    def search_space_log10(self):
        """log10 of the naive search space: walks without immediate reversal."""
        d2 = 2 * self.dim
        return math.log10(d2) + (self.n - 2) * math.log10(d2 - 1)

    def search_fraction(self, explored):
        """(% of the naive search space NOT explored, log10 of explored fraction)."""
        log_frac = math.log10(max(explored, 1)) - self.search_space_log10()
        pct = 100.0 * (1.0 - 10 ** log_frac) if log_frac < 0 else 0.0
        return pct, log_frac

    # ---------- energy ----------
    def exposed_h_faces(self, coords):
        """Count empty lattice neighbors of hydrophobic residues."""
        occupied = set(coords)
        exposed = 0
        for i, (x, y, z) in enumerate(coords):
            if self.chain[i] != "H":
                continue
            for dx, dy, dz in ALL_DIRS[:2 * self.dim]:
                if (x + dx, y + dy, z + dz) not in occupied:
                    exposed += 1
        return exposed

    def energy(self, coords):
        """E = E_interaction + E_structure (overlaps never reach this point:
        they are rejected in coords(), i.e. E_collision = infinity)."""
        pos = {c: i for i, c in enumerate(coords)}
        chain = self.chain
        table = self.pair_table
        e = 0
        for i, (x, y, z) in enumerate(coords):
            ti = chain[i]
            for dx, dy, dz in POS_DIRS:
                j = pos.get((x + dx, y + dy, z + dz))
                if j is not None and abs(i - j) > 1:
                    e += table[(ti, chain[j])]
        if self.params["compact"]:
            e += self.params["compact"] * volume(coords)
        if self.params["surface"]:
            e += self.params["surface"] * self.exposed_h_faces(coords)
        return e

    def delta(self, pos, k, cell):
        """Interaction energy added by placing bead k at `cell`, given the
        cells `pos` (cell -> index) of beads 0..k-1. O(1) instead of O(n)."""
        x, y, z = cell
        tk = self.chain[k]
        d = 0
        for dx, dy, dz in ALL_DIRS:
            j = pos.get((x + dx, y + dy, z + dz))
            if j is not None and j < k - 1:
                d += self.pair_table[(tk, self.chain[j])]
        return d

    def energy_scale(self):
        vals = [abs(v) for key, v in self.params.items()
                if key not in ("compact", "surface")]
        return max(vals + [1])

    # ---------- bound for Branch & Bound ----------
    def bound_supported(self):
        p = self.params
        return (p["hh"] <= 0 and p["opposite"] >= 0 and p["same"] >= 0
                and p["pp"] >= 0 and p["compact"] >= 0
                and p["surface"] >= 0)

    def future_contacts(self):
        """future[k] = upper bound on H-H contacts that involve beads k..n-1
        (counted at the larger index). A contact needs opposite index parity
        and each bead has only 2*dim-2 free neighbours (+1 for the last bead)."""
        n, d = self.n, self.dim
        res = [0] * (n + 1)
        for j in range(n - 1, -1, -1):
            c = 0
            if self.chain[j] == "H":
                cap = 2 * d - 1 if j == n - 1 else 2 * d - 2
                partners = sum(1 for i in range(0, j - 1)
                               if (j - i) % 2 == 1 and self.chain[i] == "H")
                c = min(cap, partners)
            res[j] = res[j + 1] + c
        return res
