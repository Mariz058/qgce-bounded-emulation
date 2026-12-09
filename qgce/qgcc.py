"""Bounded quantum gate-circuit concatenation (QGCC).

The paper's second problem: given a finite list of operations that the
hardware can run (the paper calls it a delta-net), and two elements of that
list, find an element of the list that is close to the product of the two.
Physically that means: two operations in a row must be replaced by a single
operation the hardware already knows.

For a fixed finite list this is a finite search, so it is computable. What
it cannot do is give an exact answer in general, because a finite list is
generally not closed under multiplication: the product of two elements is
usually not in the list again. The function closure_defect below measures
exactly that gap.
"""

import itertools

from .circuits import sequence_unitary
from .distance import closest_in_list, operator_distance


def build_net(gate_set_map, max_depth, tolerance=1e-9):
    """A finite list of unitaries: every circuit up to max_depth, no repeats.

    The result is the delta-net of the paper in its simplest form: a list of
    operations the "hardware" can perform, one entry per distinct matrix.
    """
    net = []
    for depth in range(0, max_depth + 1):
        for sequence in _sequences_up_to(gate_set_map, depth):
            candidate = sequence_unitary(sequence, gate_set_map)
            if not _already_in_net(candidate, net, tolerance):
                net.append(candidate)
    return net


def _sequences_up_to(gate_set_map, depth):
    """All gate name sequences of exactly `depth` gates."""
    return itertools.product(list(gate_set_map.keys()), repeat=depth)


def _already_in_net(candidate, net, tolerance):
    """True when a matrix equal to candidate (within tolerance) is in the net."""
    for element in net:
        if operator_distance(element, candidate) < tolerance:
            return True
    return False


def net_size_by_depth(gate_set_map, max_depth):
    """How many distinct unitaries the net holds for each depth cap."""
    rows = []
    for depth in range(0, max_depth + 1):
        rows.append((depth, len(build_net(gate_set_map, depth))))
    return rows


def covering_radius(net, samples):
    """Largest distance from one of the sample unitaries to the nearest net element.

    This is the delta for which the net is a delta-net on the sampled
    unitaries. It is a measured estimate over a finite sample, not a proof.
    """
    worst = 0.0
    for sample in samples:
        index, distance = closest_in_list(sample, net)
        if distance > worst:
            worst = distance
    return worst


def concatenate_in_net(net, first, second, delta):
    """Find an element of the net within delta of net[first] @ net[second].

    Returns a dict with the found flag, the index of the replacement and the
    distance that was reached. This is the computable, bounded QGCC function.
    """
    product = net[first] @ net[second]
    index, distance = closest_in_list(product, net)
    return {
        "found": distance <= delta,
        "index": index,
        "distance": distance,
        "delta": delta,
    }


def closure_defect(net):
    """Worst distance from a product of two net elements to the whole net.

    A value above zero means the net is not closed under multiplication, so
    concatenation can only ever be approximate. Returns a dict with the worst
    pair of indices and the distance.
    """
    worst = {"first": 0, "second": 0, "distance": 0.0}
    for first in range(len(net)):
        for second in range(len(net)):
            product = net[first] @ net[second]
            index, distance = closest_in_list(product, net)
            if distance > worst["distance"]:
                worst = {"first": first, "second": second, "distance": distance}
    return worst


def exact_concatenations(net, tolerance=1e-9):
    """How many pairs (i, j) have net[i] @ net[j] already in the net."""
    count = 0
    total = 0
    for first in range(len(net)):
        for second in range(len(net)):
            product = net[first] @ net[second]
            index, distance = closest_in_list(product, net)
            total += 1
            if distance < tolerance:
                count += 1
    return {"exact": count, "total": total}
