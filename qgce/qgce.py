"""Bounded quantum gate-circuit emulation (QGCE).

What the paper asks for: a program that takes a circuit written over an
arbitrary input gate set and rewrites it as a circuit over one fixed target
gate set, with error below delta. The paper proves that no such program
exists, not even when the input gate set is restricted to a one-parameter
family.

What this file implements is the part that does exist. If the target gate
set is fixed and the circuit depth is capped at max_depth, then there are
only finitely many candidate circuits, so the emulation can be done by
search. The search is finite, so it is computable, and it terminates. That
is the whole point of the module: the same task that is impossible in
general is easy once the input space is finite.
"""

import itertools

import numpy as np

from .circuits import sequence_unitary
from .distance import matrices_close, operator_distance


def all_sequences(gate_names, depth):
    """All circuits of exactly `depth` gates over the given gate names."""
    return itertools.product(gate_names, repeat=depth)


def best_approximation(target, gate_set_map, max_depth):
    """Search every circuit with at most max_depth gates, keep the closest.

    The result is a dict with the gate name sequence, the distance from the
    target and the number of gates used. When max_depth is 0 the sequence is
    empty and the distance is the distance from the target to the identity.
    """
    names = list(gate_set_map.keys())
    best = {
        "sequence": (),
        "distance": operator_distance(target, sequence_unitary((), gate_set_map)),
        "depth": 0,
    }
    for depth in range(1, max_depth + 1):
        for sequence in all_sequences(names, depth):
            candidate = sequence_unitary(sequence, gate_set_map)
            current = operator_distance(target, candidate)
            if current < best["distance"]:
                best = {"sequence": sequence, "distance": current, "depth": depth}
    return best


def emulate_gate(target, gate_set_map, max_depth, delta):
    """Bounded QGCE: find a circuit over the gate set within delta of target.

    Returns the best circuit found plus a "found" flag that says whether the
    distance is below delta. This is the computable version of the QGCE
    function from the paper, with the input restricted to one fixed gate set
    and a bounded depth.
    """
    best = best_approximation(target, gate_set_map, max_depth)
    best["found"] = best["distance"] <= delta
    best["delta"] = delta
    return best


def distance_by_depth(target, gate_set_map, max_depth):
    """The best distance reachable with at most d gates, for every d.

    Returns a list of (depth, best_distance) pairs. The distances should go
    down as the depth grows, which is what "universal gate set" means: the
    reachable set gets denser in the unitary group.
    """
    names = list(gate_set_map.keys())
    rows = []
    best_distance = operator_distance(target, sequence_unitary((), gate_set_map))
    for depth in range(1, max_depth + 1):
        for sequence in all_sequences(names, depth):
            candidate = sequence_unitary(sequence, gate_set_map)
            current = operator_distance(target, candidate)
            if current < best_distance:
                best_distance = current
        rows.append((depth, best_distance))
    return rows


def reachable_unitary_count(gate_set_map, max_depth, tolerance=1e-9):
    """How many different unitaries the gate set can reach within max_depth.

    Returns a list of (depth, count) pairs, counting every distinct matrix
    reachable with at most that many gates. A universal gate set keeps
    growing. A gate set that only generates a finite group stops growing,
    which means it can never approximate a gate outside that group.
    """
    names = list(gate_set_map.keys())
    seen = []
    rows = []
    for depth in range(0, max_depth + 1):
        for sequence in all_sequences(names, depth):
            candidate = sequence_unitary(sequence, gate_set_map)
            if _is_new(candidate, seen, tolerance):
                seen.append(candidate)
        rows.append((depth, len(seen)))
    return rows


def _is_new(candidate, known, tolerance):
    """True when candidate differs from every matrix in known."""
    for element in known:
        if matrices_close(element, candidate, tolerance):
            return False
    return True


def generated_group_size(gate_set_map, max_elements=200, tolerance=1e-9):
    """How many gates the gate set generates, found by closing under products.

    Starts from the identity and the gates, then keeps multiplying the known
    elements by the gates until nothing new appears. If that happens the group
    is finite and the count is exact. If the count reaches max_elements first,
    the group is larger than the cap, which is the case for a universal gate
    set such as {H, T}.

    Returns a dict with the count and a "finished" flag.
    """
    elements = [np.eye(2, dtype=complex)]
    for matrix in gate_set_map.values():
        if _is_new(matrix, elements, tolerance):
            elements.append(matrix)
    finished = False
    while len(elements) < max_elements:
        new_elements = []
        for element in elements:
            for matrix in gate_set_map.values():
                product = matrix @ element
                if _is_new(product, elements, tolerance):
                    if _is_new(product, new_elements, tolerance):
                        new_elements.append(product)
        if len(new_elements) == 0:
            finished = True
            break
        elements.extend(new_elements)
    return {"count": len(elements), "finished": finished}


def number_of_circuits(gate_set_map, max_depth):
    """How many circuits the search visits for a depth cap.

    This is |gate set|^1 + ... + |gate set|^max_depth. The number grows
    exponentially, which is why a real compiler cannot simply search.
    """
    count = 0
    for depth in range(1, max_depth + 1):
        count += len(gate_set_map) ** depth
    return count
