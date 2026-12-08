# genetic.py
# Genetic Algorithm: tournament selection, crossover with tail rotation
# (keeps the child valid more often), mutation by local moves, elitism.

import random
import time
from moves import rotate_suffix, local_move
from protein import MOVES


def repair_child(prob, child, cut, rng, attempts=8):
    """Keep the first parent's prefix; regrow an overlapping tail legally.

    Prefer the second parent's directions where possible. A trapped regrowth
    restarts from the same prefix with a different random ordering.
    """
    prefix = child[:cut]
    initial = prob.coords(prefix)
    if initial is None:
        return None
    for _ in range(attempts):
        occupied = set(initial)
        cell = initial[-1]
        tail = []
        for desired in child[cut:]:
            choices = list(prob.move_set)
            rng.shuffle(choices)
            choices.remove(desired)
            choices.insert(0, desired)
            selected = None
            for move in choices:
                dx, dy, dz = MOVES[move]
                nxt = (cell[0] + dx, cell[1] + dy, cell[2] + dz)
                if nxt not in occupied and nxt not in prob.forbidden:
                    selected = move, nxt
                    break
            if selected is None:
                break
            move, cell = selected
            occupied.add(cell)
            tail.append(move)
        if len(tail) == len(child) - cut:
            return prefix + "".join(tail)
    return None


def genetic_algorithm(prob, budget=20000, pop_size=60, mutation_rate=0.3,
                      elite=2, tournament=3, seed=None, time_limit=None,
                      seeds=None):
    rng = random.Random(seed)
    stats = {"explored": 0, "valid": 0, "invalid": 0}
    start = time.time()
    best = {"e": float("inf"), "moves": None}
    history = []
    pop_size = max(4, min(pop_size, budget))

    def evaluate(moves):
        stats["explored"] += 1
        coords = prob.coords(moves)
        if coords is None:
            stats["invalid"] += 1
            return None
        stats["valid"] += 1
        e = prob.energy(coords)
        if e < best["e"]:
            best["e"], best["moves"] = e, moves
            history.append((stats["explored"], e))
        return e

    def out_of_time():
        return time_limit is not None and time.time() - start > time_limit

    def pick(pop):
        group = rng.sample(pop, min(tournament, len(pop)))
        return min(group, key=lambda t: t[0])

    def crossover(a, b):
        cut = rng.randint(1, len(a) - 1)
        tail = b[cut:]
        if rng.random() < 0.5:
            tail = rotate_suffix(tail, rng.choice("xyz" if prob.dim == 3 else "z"),
                                 rng.randint(1, 3))
        return a[:cut] + tail, cut

    # initial population: optional seed folds (e.g. from beam search) + random folds
    pop = []
    for mv in (seeds or []):
        if len(pop) >= pop_size or stats["explored"] >= budget:
            break
        e = evaluate(mv)
        if e is not None:
            pop.append((e, mv))
    while len(pop) < pop_size and stats["explored"] < budget:
        mv = prob.random_structure(rng)
        e = evaluate(mv)
        if e is not None:
            pop.append((e, mv))

    while stats["explored"] < budget and not out_of_time():
        pop.sort(key=lambda t: t[0])
        new = pop[:elite]
        while len(new) < pop_size and stats["explored"] < budget:
            p1, p2 = pick(pop), pick(pop)
            child, cut = crossover(p1[1], p2[1])
            if rng.random() < mutation_rate:
                child = local_move(prob, child, rng)
            e = evaluate(child)
            if e is None and stats["explored"] < budget:
                repaired = repair_child(prob, child, cut, rng)
                if repaired is not None:
                    e = evaluate(repaired)
                    if e is not None:
                        child = repaired
            if e is None:                        # fallback: mutate a parent
                for _ in range(5):
                    if stats["explored"] >= budget:
                        break
                    cand = local_move(prob, rng.choice((p1[1], p2[1])), rng)
                    e = evaluate(cand)
                    if e is not None:
                        child = cand
                        break
            if e is not None:
                new.append((e, child))
        pop = new

    uniq = {}
    for e, mv in pop:
        uniq[mv] = e
    population = sorted((e, mv) for mv, e in uniq.items())
    return {"energy": best["e"], "moves": best["moves"],
            "coords": prob.coords(best["moves"]),
            "time": time.time() - start, "population": population,
            "history": history, **stats}


if __name__ == "__main__":
    from protein import Problem, random_protein
    for n in (10, 20, 30, 50):
        prob = Problem(random_protein(n, 0.5, n))
        rs = [genetic_algorithm(prob, budget=10000, seed=s) for s in range(3)]
        print(f"n={n} | energies {[r['energy'] for r in rs]} "
              f"| invalid {rs[0]['invalid']}/{rs[0]['explored']} "
              f"| {sum(r['time'] for r in rs) / 3:.2f}s")
