"""Tests for the bounded QGCE search."""

import pytest

from qgce import qgce
from qgce.circuits import (
    gate_set,
    pauli_x,
    rotation_y,
    s_gate,
    sequence_unitary,
    t_gate,
    worst_state_difference,
)

TARGET = gate_set("H", "T")


def test_s_gate_is_found_exactly():
    """S is T twice, so the search must find it at depth 2 with tiny error."""
    result = qgce.emulate_gate(s_gate(), TARGET, max_depth=4, delta=1e-9)
    assert result["found"]
    assert result["sequence"] == ("T", "T")
    assert result["distance"] < 1e-9


def test_found_circuit_acts_like_the_target():
    """The circuit that was found must act like the target gate on states."""
    result = qgce.emulate_gate(s_gate(), TARGET, max_depth=4, delta=1e-9)
    emulated = sequence_unitary(result["sequence"], TARGET)
    assert worst_state_difference(s_gate(), emulated) < 1e-9


def test_x_gate_is_found_exactly():
    """X is H T T T T H, so a depth of 6 is enough."""
    result = qgce.emulate_gate(pauli_x(), TARGET, max_depth=6, delta=1e-9)
    assert result["found"]
    assert result["depth"] == 6


def test_rotation_is_approximated_within_delta():
    """RY(1.2) is not in the group exactly, but it is within 0.2 at depth 6."""
    result = qgce.emulate_gate(rotation_y(1.2), TARGET, max_depth=6, delta=0.2)
    assert result["found"]
    assert result["distance"] < 0.2


def test_tight_delta_fails_for_the_same_target():
    """The same search cannot reach delta = 0.01 up to depth 10."""
    result = qgce.emulate_gate(rotation_y(1.2), TARGET, max_depth=10, delta=0.01)
    assert not result["found"]
    assert result["distance"] > 0.01


def test_non_universal_gate_set_never_reaches_t():
    """{H, S} generates a finite group, so the T gate stays far away."""
    result = qgce.emulate_gate(t_gate(), gate_set("H", "S"), max_depth=8, delta=0.1)
    assert not result["found"]
    assert result["distance"] > 0.5


def test_distance_by_depth_never_increases():
    """Searching longer can only help, so the best distance cannot go up."""
    rows = qgce.distance_by_depth(rotation_y(1.2), TARGET, max_depth=8)
    distances = [distance for _, distance in rows]
    for earlier, later in zip(distances, distances[1:]):
        assert later <= earlier + 1e-12


def test_distance_by_depth_has_one_row_per_depth():
    """There is exactly one row for every depth from 1 to max_depth."""
    rows = qgce.distance_by_depth(rotation_y(1.2), TARGET, max_depth=5)
    assert [depth for depth, _ in rows] == [1, 2, 3, 4, 5]


def test_number_of_circuits():
    """Two gates up to depth 3 gives 2 + 4 + 8 circuits."""
    assert qgce.number_of_circuits(TARGET, 3) == 14


def test_reachable_count_never_decreases():
    """The number of reachable gates can only grow with depth."""
    rows = qgce.reachable_unitary_count(TARGET, max_depth=5)
    counts = [count for _, count in rows]
    for earlier, later in zip(counts, counts[1:]):
        assert later >= earlier


def test_clifford_group_is_finite():
    """{H, S} generates the Clifford group, which has 192 elements."""
    result = qgce.generated_group_size(gate_set("H", "S"))
    assert result["finished"]
    assert result["count"] == 192


def test_universal_gate_set_generates_an_infinite_group():
    """{H, T} does not close, so the enumeration hits the cap instead."""
    result = qgce.generated_group_size(TARGET, max_elements=60)
    assert not result["finished"]


def test_best_approximation_returns_the_identity_for_an_empty_search():
    """With max_depth 0 the only circuit is the empty one."""
    result = qgce.best_approximation(s_gate(), TARGET, max_depth=0)
    assert result["sequence"] == ()
    assert result["distance"] == pytest.approx(2 ** 0.5, abs=1e-6)
