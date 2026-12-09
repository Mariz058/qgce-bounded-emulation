"""The boundary of the computable picture.

This module does not try to prove the paper's theorem. It shows, numerically,
the mechanism the proof uses, so the negative result is visible and not only
quoted.

The proof works with a one-parameter family of gate sets

    G(lambda) = {H, T, RZ(pi * lambda)}

and one fixed circuit description: "apply the last gate once". The emulation
function therefore has to answer, for every lambda, with an element of a
fixed finite list that is within delta of RZ(pi * lambda). Along lambda the
input moves smoothly, but the answer has to jump from one list element to
another at some point, because the list is finite. At that point a tiny
change in the input produces a large change in the output.

A function like that cannot be computable in the sense of the paper: the
proof of Theorem 2 combines it with the lemma that a total computable
function on the computable reals in [0, 1] cannot satisfy F(0) != F(1),
because the only way to decide where it crosses a value is to solve a
halting problem. This module measures the jump instead of proving it.
"""

import numpy as np

from .circuits import rotation_z
from .distance import closest_in_list, operator_distance


def family_targets(parameters):
    """The gates RZ(pi * lambda) for each parameter, as (parameter, matrix) pairs."""
    targets = []
    for lam in parameters:
        targets.append((lam, rotation_z(np.pi * lam)))
    return targets


def emulation_of_family(parameters, net):
    """Run the bounded emulator on the whole family.

    For every parameter, the emulator is asked for the closest element of the
    net to RZ(pi * lambda). Returns one row per parameter with the chosen
    index and the distance that was reached.
    """
    rows = []
    for lam, target in family_targets(parameters):
        index, distance = closest_in_list(target, net)
        rows.append({"parameter": lam, "index": index, "distance": distance})
    return rows


def jump_parameters(rows):
    """The parameters where the emulator switched to a different net element."""
    jumps = []
    for before, after in zip(rows, rows[1:]):
        if before["index"] != after["index"]:
            jumps.append(after["parameter"])
    return jumps


def largest_output_jump(rows, net):
    """The biggest change in the returned gate between neighbouring parameters.

    This is the number that matters: the input moved by one step of the scan,
    the output moved by this much.
    """
    worst = {"parameter": None, "jump": 0.0, "step": 0.0}
    for before, after in zip(rows, rows[1:]):
        jump = operator_distance(net[before["index"]], net[after["index"]])
        if jump > worst["jump"]:
            worst = {
                "parameter": after["parameter"],
                "jump": jump,
                "step": after["parameter"] - before["parameter"],
            }
    return worst


def worst_error(rows):
    """Largest distance from a family member to the net, over the scanned range."""
    worst = 0.0
    for row in rows:
        if row["distance"] > worst:
            worst = row["distance"]
    return worst


def distinct_answers(rows):
    """How many different net elements the emulator returned over the scan."""
    answers = set()
    for row in rows:
        answers.add(row["index"])
    return len(answers)


def scan_parameters(num_steps):
    """Parameters 0, 1/num_steps, ..., 1 for the family scan."""
    parameters = []
    for step in range(num_steps + 1):
        parameters.append(step / num_steps)
    return parameters
