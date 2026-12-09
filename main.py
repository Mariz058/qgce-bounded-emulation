"""Runs every demo in the project and prints the results.

Usage:
    python main.py

The output of a full run is saved in sample_outputs.txt. Each section prints
its own results, so a single section can also be run on its own, for example

    python -c "import main; main.demo_qgce()"
"""

import numpy as np

from qgce import boundaries, classical, qgcc, qgce
from qgce.circuits import (
    Circuit,
    basis_state,
    circuit_from_names,
    gate_set,
    hadamard,
    pauli_x,
    phase_gate,
    probabilities,
    rotation_y,
    rotation_z,
    s_gate,
    t_gate,
    worst_state_difference,
)


# The fixed target gate set used throughout the QGCE examples.
# {H, T} is universal for one qubit, so any one-qubit gate can be
# approximated as closely as wanted, but only with enough depth.
TARGET_GATE_SET = gate_set("H", "T")

# The gate set used to build the finite operation lists (nets) in QGCC.
NET_GATE_SET = gate_set("H", "T", "S", "X")


def print_header(title):
    """Print a section header so the output is easy to read."""
    print()
    print("=" * 72)
    print(title)
    print("=" * 72)


def random_unitary_samples(count):
    """A fixed set of random one-qubit unitaries, for measuring the list.

    The random generator is seeded so that the printed numbers are the same
    on every run.
    """
    generator = np.random.default_rng(0)
    samples = []
    for _ in range(count):
        real = generator.normal(size=(2, 2))
        imaginary = generator.normal(size=(2, 2))
        matrix = (real + 1j * imaginary) / np.sqrt(2)
        orthogonal, upper = np.linalg.qr(matrix)
        diagonal = np.diag(upper)
        phases = diagonal / np.abs(diagonal)
        samples.append(orthogonal * phases)
    return samples


def show_sequence(sequence):
    """Turn a tuple of gate names into a readable string."""
    if len(sequence) == 0:
        return "(empty circuit)"
    return " ".join(sequence)


# ----------------------------------------------------------------------
# Section 1: the circuit simulator
# ----------------------------------------------------------------------

def demo_circuit_simulator():
    """Show that the simulator produces the states we expect."""
    print_header("1. Quantum circuit simulator")

    circuit = Circuit(1)
    circuit.add_gate("H", hadamard())
    state = circuit.run(basis_state(0))
    print("Circuit H on |0>:")
    print("  state vector :", np.round(state, 4))
    print("  probabilities:", np.round(probabilities(state), 4))

    circuit = Circuit(1)
    circuit.add_gate("H", hadamard())
    circuit.add_gate("T", t_gate())
    print()
    print("Circuit of two gates:")
    print("  gate names :", circuit.names())
    print("  depth      :", circuit.depth())
    state = circuit.run(basis_state(0))
    print()
    print("Circuit H then T on |0>:")
    print("  state vector :", np.round(state, 4))
    print("  probabilities:", np.round(probabilities(state), 4))
    print("  the T gate only changed the phase, so the probabilities")
    print("  are the same as after H alone")

    circuit = Circuit(1)
    circuit.add_gate("X", pauli_x())
    state = circuit.run(basis_state(0))
    print()
    print("Circuit X on |0>:")
    print("  state vector :", np.round(state, 4))

    circuit = Circuit(2)
    circuit.add_gate("H", hadamard(), qubit=0)
    circuit.add_gate("X", pauli_x(), qubit=1)
    state = circuit.run(basis_state(0, num_qubits=2))
    print()
    print("Two qubits, H on qubit 0 and X on qubit 1, starting from |00>:")
    print("  state vector :", np.round(state, 4))
    print("  probabilities:", np.round(probabilities(state), 4))


# ----------------------------------------------------------------------
# Section 2: bounded quantum gate-circuit emulation
# ----------------------------------------------------------------------

def demo_qgce():
    """Emulate target gates with a fixed gate set, by bounded search."""
    print_header("2. Bounded quantum gate-circuit emulation (QGCE)")

    print("Target gate set: {H, T}, which is universal for one qubit.")

    print()
    print("2a. A target that is reachable exactly: the S gate")
    result = qgce.emulate_gate(s_gate(), TARGET_GATE_SET, max_depth=4, delta=1e-9)
    print("  found      :", result["found"])
    print("  circuit    :", show_sequence(result["sequence"]))
    print("  depth      :", result["depth"])
    print("  distance   : %.3e" % result["distance"])
    emulated = qgce.sequence_unitary(result["sequence"], TARGET_GATE_SET)
    print("  largest difference on six test states: %.3e"
          % worst_state_difference(s_gate(), emulated))
    circuit = circuit_from_names(result["sequence"], TARGET_GATE_SET)
    print("  the same circuit as a Circuit object: %s, depth %d"
          % (circuit.names(), circuit.depth()))
    print("  state after applying it to |1>: %s"
          % np.round(circuit.run(basis_state(1)), 4))
    print("  state after applying the S gate to |1>: %s"
          % np.round(s_gate() @ basis_state(1), 4))

    print()
    print("2b. A target that is only approximated: the gate RY(1.2)")
    result = qgce.emulate_gate(rotation_y(1.2), TARGET_GATE_SET, max_depth=6, delta=0.2)
    print("  found      :", result["found"], "for delta =", result["delta"])
    print("  circuit    :", show_sequence(result["sequence"]))
    print("  depth      :", result["depth"])
    print("  distance   : %.4f" % result["distance"])
    emulated = qgce.sequence_unitary(result["sequence"], TARGET_GATE_SET)
    print("  largest difference on six test states: %.4f"
          % worst_state_difference(rotation_y(1.2), emulated))

    print()
    print("2c. The error goes down with depth, but not smoothly")
    print("  %-6s %-12s %-12s" % ("depth", "RY(1.2)", "RZ(2.0)"))
    rows_first = qgce.distance_by_depth(rotation_y(1.2), TARGET_GATE_SET, 10)
    rows_second = qgce.distance_by_depth(rotation_z(2.0), TARGET_GATE_SET, 10)
    for (depth, first), (_, second) in zip(rows_first, rows_second):
        print("  %-6d %-12.4f %-12.4f" % (depth, first, second))

    print()
    print("2d. The same search with a tighter delta fails")
    result = qgce.emulate_gate(rotation_y(1.2), TARGET_GATE_SET, max_depth=10, delta=0.01)
    print("  found      :", result["found"], "for delta =", result["delta"])
    print("  best found :", show_sequence(result["sequence"]))
    print("  distance   : %.4f, so nothing within delta = 0.01 exists"
          % result["distance"], "up to depth 10")
    print("  this is the limit of the bounded version: a smaller delta needs")
    print("  a larger depth cap, and the search cost grows exponentially")

    print()
    print("2e. A gate set that is not universal can never get closer")
    result = qgce.emulate_gate(t_gate(), gate_set("H", "S"), max_depth=8, delta=0.1)
    print("  target T, gate set {H, S}, delta = 0.1")
    print("  found      :", result["found"])
    print("  distance   : %.4f" % result["distance"])
    print("  {H, S} generates only the Clifford group, and that group is finite,")
    print("  so no circuit over {H, S} can ever reach a gate outside it.")
    clifford = qgce.generated_group_size(gate_set("H", "S"))
    print("  gates generated by {H, S}: %d, closed: %s"
          % (clifford["count"], clifford["finished"]))
    universal = qgce.generated_group_size(gate_set("H", "T"))
    print("  gates generated by {H, T}: %d found, closed: %s"
          % (universal["count"], universal["finished"]))
    print("  the second count only stopped because of the cap of 200, which is")
    print("  what an infinite group looks like when you enumerate it")
    print()
    print("  the number of distinct gates reachable with at most d gates:")
    print("  %-8s %-14s %-14s" % ("depth", "{H,S}", "{H,T}"))
    rows_clifford = qgce.reachable_unitary_count(gate_set("H", "S"), 6)
    rows_universal = qgce.reachable_unitary_count(gate_set("H", "T"), 6)
    for (depth, clifford_count), (_, universal_count) in zip(rows_clifford, rows_universal):
        print("  %-8d %-14d %-14d" % (depth, clifford_count, universal_count))

    print()
    print("2f. Why a compiler cannot simply search")
    for depth in (4, 6, 8, 10):
        print("  depth cap %-3d with {H,T}: %d circuits to check"
              % (depth, qgce.number_of_circuits(TARGET_GATE_SET, depth)))


# ----------------------------------------------------------------------
# Section 3: bounded quantum gate-circuit concatenation
# ----------------------------------------------------------------------

def demo_qgcc():
    """Replace a product of two operations by one operation from a finite list."""
    print_header("3. Bounded quantum gate-circuit concatenation (QGCC)")

    net = qgcc.build_net(NET_GATE_SET, max_depth=2)
    print("The operation list is every circuit of at most 2 gates from {H,T,S,X}.")
    print("Size of the list by depth cap:")
    for depth, size in qgcc.net_size_by_depth(NET_GATE_SET, 2):
        word = "operation" if size == 1 else "operations"
        print("  depth %d: %d %s" % (depth, size, word))
    print("Number of operations: %d" % len(net))

    random_gates = random_unitary_samples(200)
    print()
    print("How dense is this list? For 200 random one-qubit gates, the distance")
    print("to the nearest operation in the list is at most %.4f."
          % qgcc.covering_radius(net, random_gates))
    print("A real hardware list has thousands of calibrated operations, so its")
    print("delta is much smaller. This one is deliberately small.")

    defect = qgcc.closure_defect(net)
    print()
    print("The list is not closed under multiplication.")
    print("  worst case: element %d times element %d"
          % (defect["first"], defect["second"]))
    print("  distance from the product to the closest element: %.4f"
          % defect["distance"])
    exact = qgcc.exact_concatenations(net)
    print("  pairs whose product is already in the list: %d of %d"
          % (exact["exact"], exact["total"]))
    print("  so for the other pairs an exact replacement does not exist")

    delta = defect["distance"]
    print()
    print("With delta = %.4f (the worst case above) every pair has a replacement:"
          % delta)
    all_found = True
    worst = 0.0
    for first in range(len(net)):
        for second in range(len(net)):
            result = qgcc.concatenate_in_net(net, first, second, delta)
            if not result["found"]:
                all_found = False
            if result["distance"] > worst:
                worst = result["distance"]
    print("  every pair found: %s" % all_found)
    print("  largest distance reached: %.4f" % worst)

    print()
    print("The worst pair in detail, element %d times element %d:"
          % (defect["first"], defect["second"]))
    for test_delta in (2.0, 1.5, 1.0, 0.5, 0.0):
        result = qgcc.concatenate_in_net(net, defect["first"], defect["second"],
                                         test_delta)
        print("  delta = %.1f -> found = %-5s replacement = %d, distance = %.4f"
              % (test_delta, str(result["found"]), result["index"],
                 result["distance"]))
    print("  the replacement and its distance do not change; only delta decides")
    print("  whether that distance counts as a successful concatenation")


# ----------------------------------------------------------------------
# Section 4: the classical Boolean analogue
# ----------------------------------------------------------------------

def demo_classical():
    """The same emulation problem for Boolean functions, solved exactly."""
    print_header("4. The classical analogue: exact emulation with NAND gates")

    examples = [
        ("AND of two bits", [("AND", 0, 1)]),
        ("OR of two bits", [("OR", 0, 1)]),
        ("XOR of two bits", [("XOR", 0, 1)]),
        ("NOT of the first bit", [("NOT", 0, 0)]),
    ]
    for label, source in examples:
        result = classical.emulate_circuit(source, num_inputs=2, max_gates=5)
        print("%s:" % label)
        print("  truth table of the source :", result["source_truth_table"])
        print("  NAND circuit              :", result["nand"]["gates"])
        print("  gates used                :", result["nand"]["num_gates"])

    print()
    print("All 16 Boolean functions of two bits, emulated by NAND circuits:")
    counts = classical.minimal_gate_counts(2, max_gates=5)
    histogram = {}
    for count in counts:
        histogram[count] = histogram.get(count, 0) + 1
    for count in sorted(histogram):
        word = "function" if histogram[count] == 1 else "functions"
        print("  %d %s need %d NAND gates" % (histogram[count], word, count))
    covered = classical.count_emulated_functions(2, max_gates=5)
    print("  covered: %d of %d functions"
          % (covered["covered"], covered["total"]))
    print()
    print("Every comparison above is exact integer equality of truth tables.")
    print("There is no delta to choose and no error to measure, which is the")
    print("difference the paper points at between the two problems.")


# ----------------------------------------------------------------------
# Section 5: where the computable picture breaks
# ----------------------------------------------------------------------

def demo_boundary():
    """Show the jump that makes the general problem impossible."""
    print_header("5. The boundary: why the general problem cannot be computed")

    net = qgcc.build_net(NET_GATE_SET, max_depth=2)
    parameters = boundaries.scan_parameters(200)
    rows = boundaries.emulation_of_family(parameters, net)

    print("Fixed list of %d operations. The input is one circuit description,"
          % len(net))
    print("'apply the last gate of the input gate set once', and the input gate")
    print("set is the one-parameter family {H, T, S, X, RZ(pi * lambda)}. So the")
    print("input operator is RZ(pi * lambda) and lambda moves along a smooth")
    print("curve. The emulator returns the closest operation from the list, for")
    print("lambda = 0, 0.005, ..., 1.")
    print()
    print("  worst distance over the scan : %.4f" % boundaries.worst_error(rows))
    print("  distinct operations returned : %d" % boundaries.distinct_answers(rows))
    print("  number of switches           : %d" % len(boundaries.jump_parameters(rows)))
    print("  first switches at lambda     : %s"
          % ", ".join("%.3f" % value for value in boundaries.jump_parameters(rows)[:6]))

    worst = boundaries.largest_output_jump(rows, net)
    print()
    print("  largest jump in the output   : %.4f" % worst["jump"])
    print("  at lambda                    : %.3f" % worst["parameter"])
    print("  step of the scan             : %.3f" % worst["step"])
    print()
    print("  A change of %.3f in the input produced a change of %.4f in the"
          % (worst["step"], worst["jump"]))
    print("  answer. The output has to be one of finitely many operations, so it")
    print("  cannot follow a continuous curve: it jumps. A function with a jump")
    print("  like this cannot be computed on a digital computer, which is the")
    print("  argument behind the paper's theorems.")

    print()
    print("Compare with the fixed case: when the gate set does not vary, the")
    print("emulator is a finite lookup table, and a finite table is trivially")
    print("computable. The uncomputability appears when the gate set is part of")
    print("the input.")


# ----------------------------------------------------------------------
# Section 6: summary
# ----------------------------------------------------------------------

def print_summary():
    """One short summary of what the program showed."""
    print_header("6. Summary")
    print("  The paper proves that QGCE and QGCC have no algorithm that works")
    print("  for every input. This program implements the bounded versions that")
    print("  do work: a fixed target gate set with a depth cap, and a fixed")
    print("  finite operation list. Both are finite searches, so both are")
    print("  computable, and both were demonstrated above.")
    print()
    print("  The classical Boolean version needs no bound at all, because the")
    print("  set of Boolean functions on N bits is finite and equality of truth")
    print("  tables is decidable. That is the contrast the paper draws.")


def main():
    """Run all sections in order."""
    demo_circuit_simulator()
    demo_qgce()
    demo_qgcc()
    demo_classical()
    demo_boundary()
    print_summary()


if __name__ == "__main__":
    main()
