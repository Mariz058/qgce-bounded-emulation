"""Tests for the circuit simulator."""

import numpy as np

from qgce.circuits import (
    Circuit,
    basis_state,
    gate_set,
    hadamard,
    identity_gate,
    pauli_x,
    phase_gate,
    probabilities,
    rotation_z,
    s_gate,
    sequence_unitary,
    t_gate,
    worst_state_difference,
)
from qgce.distance import is_unitary, operator_distance


def test_gates_are_unitary():
    """Every gate in the library must be a unitary matrix."""
    for name, matrix in gate_set("H", "T", "S", "X", "Y", "Z").items():
        assert is_unitary(matrix), name


def test_hadamard_is_its_own_inverse():
    """Applying H twice returns the original state."""
    assert operator_distance(hadamard() @ hadamard(), identity_gate()) < 1e-12


def test_t_twice_is_s():
    """The S gate is exactly T applied twice."""
    assert operator_distance(t_gate() @ t_gate(), s_gate()) < 1e-12


def test_x_flips_zero_to_one():
    """X on |0> gives |1>."""
    circuit = Circuit(1)
    circuit.add_gate("X", pauli_x())
    state = circuit.run(basis_state(0))
    assert np.allclose(state, basis_state(1))


def test_probabilities_sum_to_one():
    """Measurement probabilities always add up to one."""
    circuit = Circuit(1)
    circuit.add_gate("H", hadamard())
    state = circuit.run(basis_state(0))
    assert abs(sum(probabilities(state)) - 1.0) < 1e-12
    assert abs(probabilities(state)[0] - 0.5) < 1e-12


def test_circuit_order_matters():
    """The unitary of H then T is T @ H, not H @ T."""
    circuit = Circuit(1)
    circuit.add_gate("H", hadamard())
    circuit.add_gate("T", t_gate())
    expected = t_gate() @ hadamard()
    assert operator_distance(circuit.unitary(), expected) < 1e-12
    assert operator_distance(circuit.unitary(), hadamard() @ t_gate()) > 0.1


def test_two_qubit_gates_are_placed_on_the_right_qubit():
    """H on qubit 0 and X on qubit 1 of |00> gives (|01> + |11>) / sqrt(2)."""
    circuit = Circuit(2)
    circuit.add_gate("H", hadamard(), qubit=0)
    circuit.add_gate("X", pauli_x(), qubit=1)
    state = circuit.run(basis_state(0, num_qubits=2))
    expected = (basis_state(1, num_qubits=2) + basis_state(3, num_qubits=2)) / np.sqrt(2)
    assert np.allclose(state, expected)


def test_sequence_unitary_matches_the_circuit():
    """A gate name sequence and the equivalent Circuit give the same matrix."""
    gates = gate_set("H", "T")
    sequence = ("H", "T", "T", "H")
    circuit = Circuit(1)
    for name in sequence:
        circuit.add_gate(name, gates[name])
    assert operator_distance(circuit.unitary(), sequence_unitary(sequence, gates)) < 1e-12


def test_identical_gates_act_identically():
    """Two equal gates must give zero difference on all test states."""
    assert worst_state_difference(hadamard(), hadamard()) == 0.0


def test_zero_rotation_is_the_identity():
    """A rotation by zero is the identity gate."""
    assert operator_distance(rotation_z(0.0), identity_gate()) < 1e-12


def test_phase_gate_of_zero_is_the_identity():
    """The phase gate at angle zero is the identity too."""
    assert operator_distance(phase_gate(0.0), identity_gate()) < 1e-12
