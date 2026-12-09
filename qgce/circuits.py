"""Quantum gates and a small circuit simulator.

A quantum gate is a unitary matrix. A circuit is an ordered list of
single-qubit gates. The unitary of a circuit is the product of the gate
matrices, in the order the gates are applied: the first gate is on the
right, because it acts on the state first.

Everything is plain numpy. No quantum SDK is used, so the whole program
stays readable and every matrix is visible.
"""

import numpy as np


# ----------------------------------------------------------------------
# Basic one-qubit gates
# ----------------------------------------------------------------------

def identity_gate():
    """The 2x2 identity matrix. Doing nothing to a qubit."""
    return np.eye(2, dtype=complex)


def pauli_x():
    """Pauli X: the bit flip, [[0, 1], [1, 0]]."""
    return np.array([[0, 1], [1, 0]], dtype=complex)


def pauli_y():
    """Pauli Y: [[0, -i], [i, 0]]."""
    return np.array([[0, -1j], [1j, 0]], dtype=complex)


def pauli_z():
    """Pauli Z: the phase flip, diag(1, -1)."""
    return np.array([[1, 0], [0, -1]], dtype=complex)


def hadamard():
    """Hadamard gate: (1 / sqrt(2)) * [[1, 1], [1, -1]]."""
    return np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)


def phase_gate(theta):
    """The phase gate diag(1, exp(i * theta)).

    theta = pi/4 gives the T gate, theta = pi/2 gives the S gate.
    """
    return np.array([[1, 0], [0, np.exp(1j * theta)]], dtype=complex)


def t_gate():
    """The T gate: a phase of pi/4. Together with H it is universal."""
    return phase_gate(np.pi / 4)


def s_gate():
    """The S gate: a phase of pi/2. It is exactly T applied twice."""
    return phase_gate(np.pi / 2)


def rotation_x(theta):
    """Rotation around the X axis by angle theta."""
    return np.cos(theta / 2) * identity_gate() - 1j * np.sin(theta / 2) * pauli_x()


def rotation_y(theta):
    """Rotation around the Y axis by angle theta."""
    return np.cos(theta / 2) * identity_gate() - 1j * np.sin(theta / 2) * pauli_y()


def rotation_z(theta):
    """Rotation around the Z axis by angle theta, diag(exp(-i t/2), exp(i t/2)).

    Note: this differs from phase_gate(theta) by a global phase. A global
    phase never changes a measurement result, but the distance function in
    this project does count it. This is one of the simplifications listed
    in docs/simplifications.md.
    """
    return np.array(
        [[np.exp(-0.5j * theta), 0], [0, np.exp(0.5j * theta)]],
        dtype=complex,
    )


# The named gates the rest of the program picks from.
GATES = {
    "I": identity_gate(),
    "X": pauli_x(),
    "Y": pauli_y(),
    "Z": pauli_z(),
    "H": hadamard(),
    "T": t_gate(),
    "S": s_gate(),
}


def gate_set(*names):
    """Build a gate set (a dict name -> matrix) from gate names.

    Example: gate_set("H", "T") is the target gate set used in the examples.
    """
    chosen = {}
    for name in names:
        chosen[name] = GATES[name]
    return chosen


# ----------------------------------------------------------------------
# States
# ----------------------------------------------------------------------

def basis_state(index, num_qubits=1):
    """The computational basis state |index> as a column vector.

    For one qubit, index 0 is |0> and index 1 is |1>.
    """
    size = 2 ** num_qubits
    state = np.zeros(size, dtype=complex)
    state[index] = 1.0
    return state


def probabilities(state):
    """Measurement probabilities of a state, one entry per basis state."""
    return np.abs(state) ** 2


def embed_gate(gate, qubit, num_qubits):
    """Place a one-qubit gate into a circuit of num_qubits qubits.

    The matrix is the tensor product of identities with the gate itself at
    the chosen position, for example I (x) H for H on the second qubit.
    """
    full = np.array([[1.0 + 0j]])
    for position in range(num_qubits):
        if position == qubit:
            full = np.kron(full, gate)
        else:
            full = np.kron(full, identity_gate())
    return full


# ----------------------------------------------------------------------
# Circuits
# ----------------------------------------------------------------------

class Circuit:
    """An ordered list of one-qubit gates on a fixed number of qubits.

    Each entry in self.gates is a triple (name, matrix, qubit), so the
    circuit keeps the readable gate names next to the matrices.
    """

    def __init__(self, num_qubits=1):
        self.num_qubits = num_qubits
        self.gates = []

    def add_gate(self, name, matrix, qubit=0):
        """Append one gate to the end of the circuit."""
        self.gates.append((name, matrix, qubit))

    def depth(self):
        """Number of gates in the circuit."""
        return len(self.gates)

    def names(self):
        """The gate names, in order, as a list of strings."""
        return [name for name, _, _ in self.gates]

    def unitary(self):
        """The full unitary matrix of the circuit."""
        total = np.eye(2 ** self.num_qubits, dtype=complex)
        for name, matrix, qubit in self.gates:
            total = embed_gate(matrix, qubit, self.num_qubits) @ total
        return total

    def run(self, initial_state=None):
        """Apply the circuit to a state vector and return the new state."""
        if initial_state is None:
            initial_state = basis_state(0, self.num_qubits)
        return self.unitary() @ initial_state


def circuit_from_names(names, gate_set_map, num_qubits=1):
    """Build a Circuit from a list of gate names and a gate set.

    This is how the search code turns a found sequence of gate names into a
    circuit that can be simulated.
    """
    circuit = Circuit(num_qubits)
    for name in names:
        circuit.add_gate(name, gate_set_map[name])
    return circuit


def sequence_unitary(sequence, gate_set_map):
    """Unitary of a one-qubit circuit given by a sequence of gate names."""
    total = identity_gate()
    for name in sequence:
        total = gate_set_map[name] @ total
    return total


def standard_test_states():
    """Six one-qubit states used to check that two gates act the same way.

    |0>, |1>, |+>, |->, |+i> and |-i>. Together they catch a difference in
    any entry of a one-qubit gate.
    """
    zero = basis_state(0)
    one = basis_state(1)
    states = [
        zero,
        one,
        (zero + one) / np.sqrt(2),
        (zero - one) / np.sqrt(2),
        (zero + 1j * one) / np.sqrt(2),
        (zero - 1j * one) / np.sqrt(2),
    ]
    return states


def worst_state_difference(first, second, states=None):
    """Largest || first|psi> - second|psi> || over the test states.

    Used to confirm that an emulated gate really acts like the target gate:
    feed the same states through both and compare the outputs.
    """
    if states is None:
        states = standard_test_states()
    worst = 0.0
    for state in states:
        difference = np.linalg.norm(first @ state - second @ state)
        if difference > worst:
            worst = difference
    return float(worst)
