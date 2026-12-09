"""Tests for the distance functions."""

import numpy as np

from qgce.circuits import hadamard, identity_gate, pauli_x
from qgce.distance import (
    closest_in_list,
    frobenius_distance,
    is_unitary,
    matrices_close,
    operator_distance,
    state_distance,
)


def test_distance_to_itself_is_zero():
    """A matrix is at distance zero from itself."""
    assert operator_distance(identity_gate(), identity_gate()) == 0.0


def test_distance_between_opposite_gates_is_two():
    """I and -I are as far apart as two gates can be."""
    assert abs(operator_distance(identity_gate(), -identity_gate()) - 2.0) < 1e-12


def test_distance_is_symmetric():
    """The distance does not depend on the order of the arguments."""
    first = operator_distance(identity_gate(), hadamard())
    second = operator_distance(hadamard(), identity_gate())
    assert abs(first - second) < 1e-12


def test_operator_distance_is_not_larger_than_frobenius():
    """The operator norm is never bigger than the Frobenius norm."""
    assert operator_distance(identity_gate(), pauli_x()) <= frobenius_distance(
        identity_gate(), pauli_x()
    )


def test_closest_in_list_finds_the_right_element():
    """The closest element of a small list is found by its index."""
    matrices = [pauli_x(), hadamard(), identity_gate()]
    index, distance = closest_in_list(identity_gate(), matrices)
    assert index == 2
    assert distance == 0.0


def test_closest_in_list_on_an_empty_list():
    """An empty list has no closest element."""
    index, distance = closest_in_list(identity_gate(), [])
    assert index == -1
    assert distance == float("inf")


def test_is_unitary_rejects_a_bad_matrix():
    """A matrix that is not unitary is rejected."""
    bad = np.array([[1.0, 1.0], [0.0, 1.0]])
    assert not is_unitary(bad)
    assert is_unitary(hadamard())


def test_matrices_close():
    """matrices_close is a tolerance comparison, entry by entry."""
    assert matrices_close(hadamard(), hadamard(), 1e-12)
    assert not matrices_close(hadamard(), pauli_x(), 1e-12)


def test_state_distance():
    """State distance is the length of the difference vector."""
    first = np.array([1.0, 0.0])
    second = np.array([0.0, 1.0])
    assert abs(state_distance(first, second) - np.sqrt(2)) < 1e-12
