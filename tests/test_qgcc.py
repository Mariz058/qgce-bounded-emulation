"""Tests for the bounded QGCC search."""

from qgce import qgcc
from qgce.circuits import gate_set
from qgce.distance import is_unitary

NET_GATES = gate_set("H", "T", "S", "X")


def test_net_contains_only_unitary_operations():
    """Every operation in the list must be unitary."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    for element in net:
        assert is_unitary(element)


def test_net_size():
    """Depth 0, 1 and 2 over four gates gives 1, 5 and 17 distinct operations."""
    assert qgcc.net_size_by_depth(NET_GATES, 2) == [(0, 1), (1, 5), (2, 17)]


def test_net_has_no_repeats():
    """No two operations in the list are the same matrix."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    for first in range(len(net)):
        for second in range(first + 1, len(net)):
            assert qgcc.operator_distance(net[first], net[second]) > 1e-9


def test_the_list_is_not_closed_under_multiplication():
    """Some products are not in the list, so exact concatenation is impossible."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    defect = qgcc.closure_defect(net)
    assert defect["distance"] > 0.5


def test_every_pair_has_a_replacement_at_the_worst_distance():
    """With delta equal to the worst case, every pair is answered."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    delta = qgcc.closure_defect(net)["distance"]
    for first in range(len(net)):
        for second in range(len(net)):
            assert qgcc.concatenate_in_net(net, first, second, delta)["found"]


def test_some_pairs_are_exact_and_some_are_not():
    """Both cases exist in a small list, which is the whole point of the module."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    counts = qgcc.exact_concatenations(net)
    assert counts["exact"] > 0
    assert counts["exact"] < counts["total"]
    assert counts["total"] == len(net) ** 2


def test_concatenation_of_identity_with_itself_is_exact():
    """The identity is in the list, and identity times identity is identity."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    result = qgcc.concatenate_in_net(net, 0, 0, 0.0)
    assert result["found"]
    assert result["index"] == 0
    assert result["distance"] < 1e-12


def test_tolerance_decides_the_answer():
    """The same pair is a failure with a small delta and a success with a large one."""
    net = qgcc.build_net(NET_GATES, max_depth=2)
    defect = qgcc.closure_defect(net)
    first = defect["first"]
    second = defect["second"]
    assert not qgcc.concatenate_in_net(net, first, second, 0.1)["found"]
    assert qgcc.concatenate_in_net(net, first, second, 2.0)["found"]
