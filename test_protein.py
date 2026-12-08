# test_protein.py  -- run with:  py test_protein.py
import random

from protein import Problem, to_hp, random_protein
from brute import brute_force, branch_and_bound
from beam import beam_search
from annealing import simulated_annealing
from genetic import genetic_algorithm, repair_child
from hybrid import hybrid

# 1. amino acids -> H/P conversion, invalid letters rejected
assert to_hp("ACDEFGHIKLMNPQRSTVWY") == "HHPPHPPHPHHPPPPPPHHP"
try:
    to_hp("ADASDFFDKLEJDW")      # J is not an amino acid
    assert False, "invalid letter was accepted"
except ValueError:
    pass

# 2. representation and validity
p = Problem("AAA")
assert p.coords("RU") == [(0, 0, 0), (1, 0, 0), (1, 1, 0)]
assert p.coords("RL") is None                     # overlap -> invalid

# 3. known energies (AGGAGA -> HPPHPH)
p = Problem("AGGAGA")
assert p.chain == "HPPHPH"
assert p.energy(p.coords("RRRRR")) == 0
assert p.energy(p.coords("RRULL")) == -1
assert p.energy(p.coords("RULLD")) == -2
assert p.coords("RULDR") is None
assert p.energy(p.coords("RUFLD")) == -1          # a real 3D fold

# 4. extended model: opposite charges attract, parameters are configurable
p = Problem("KAAD", mode="extended")
assert p.energy(p.coords("RUL")) == -1
assert Problem("KAAD", mode="extended", params={"opposite": -5}).energy(
    Problem("KAAD").coords("RUL")) == -5

# 4b. full model adds a compactness term: -1 (contact) + 0.05 * volume 4
full = Problem("KAAD", mode="full")
assert abs(full.energy(full.coords("RUL")) - (-0.8)) < 1e-9

# Solvated model penalizes exposed hydrophobic lattice faces.
solvated = Problem("AAAA", mode="solvated")
assert abs(solvated.energy(solvated.coords("RRR")) - 3.8) < 1e-9
assert abs(solvated.energy(solvated.coords("RUL")) - 1.4) < 1e-9
solvated_2d = Problem("AAAA", dim=2, mode="solvated")
assert abs(solvated_2d.energy(solvated_2d.coords("RRR")) - 2.2) < 1e-9
solvated_beam = beam_search(solvated, beam_width=20, budget=100)
assert solvated_beam["energy"] == solvated.energy(
    solvated.coords(solvated_beam["moves"]))

# 5. structural constraint: forbidden cell
assert Problem("AAAA", forbidden=[(1, 1, 0)]).coords("RU") is None

# 6. incremental energy equals full energy
rng = random.Random(1)
for _ in range(30):
    n = rng.randint(5, 25)
    p = Problem(random_protein(n, 0.5, rng.randint(0, 10**6)),
                mode=rng.choice(["hp", "extended"]))
    cells = p.coords(p.random_structure(rng))
    pos, total = {cells[0]: 0}, 0
    for k in range(1, n):
        total += p.delta(pos, k, cells[k])
        pos[cells[k]] = k
    assert total == p.energy(cells)

# 7. every algorithm returns a valid fold with a consistent energy
prob = Problem("ACDEFGHIKLMNPQRSTVWY")
runs = {"beam": beam_search(prob, beam_width=20),
        "annealing": simulated_annealing(prob, budget=1500, seed=1),
        "genetic": genetic_algorithm(prob, budget=1500, seed=1),
        "hybrid": hybrid(prob, budget=3000, seed=1)}
for name, r in runs.items():
    coords = prob.coords(r["moves"])
    assert coords is not None and len(coords) == prob.n, name
    assert r["energy"] == prob.energy(coords), name
    assert r["valid"] + r["invalid"] == r["explored"], name

# 7b. Crossover repair preserves a valid prefix and returns a complete fold.
small = Problem("AAAAAA")
repaired = repair_child(small, "RLRRR", 1, random.Random(0))
assert repaired is not None and repaired.startswith("R")
assert len(repaired) == small.n - 1 and small.coords(repaired) is not None

# 7c. Beam search respects a hard evaluation budget.
limited = beam_search(prob, beam_width=200, budget=200)
assert limited is not None and limited["explored"] <= 200
assert prob.coords(limited["moves"]) is not None

# 8. exact searches agree, Branch & Bound explores less,
#    and symmetry reduction does not change the optimum
for n in (8, 10):
    seq = random_protein(n, 0.5, n)
    a, b = brute_force(Problem(seq)), branch_and_bound(Problem(seq))
    assert a["energy"] == b["energy"]
    assert b["explored"] <= a["explored"]
seq = random_protein(8, 0.5, 8)
assert (brute_force(Problem(seq))["energy"]
        == brute_force(Problem(seq, forbidden=[(50, 50, 50)]))["energy"])

# 9. Branch & Bound refuses energy models its bound does not support
try:
    branch_and_bound(Problem("KAADEK", mode="extended"))
    assert False, "B&B accepted an unsupported energy model"
except ValueError:
    pass

# 10. the hybrid respects a time limit (generous margin to avoid flaky failures)
r = hybrid(Problem(random_protein(60, 0.5, 3)), budget=10**7, seed=0, time_limit=2)
assert r["time"] < 15, r["time"]
assert hybrid(Problem("ACDE"), budget=1, seed=0)["explored"] == 1

print("All tests passed successfully!")
