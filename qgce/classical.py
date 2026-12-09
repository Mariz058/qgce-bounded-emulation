"""The classical Boolean analogue of the emulation problem.

This module is the contrast the paper draws. For Boolean functions, the
emulation problem is solvable, and the paper says why: there are only
finitely many Boolean functions on N bits, so a program can compute the
truth table of the input circuit and then enumerate candidate circuits until
it finds one with the same truth table. Equality of truth tables is exact
integer equality, so the answer is yes or no, never "within delta".

The functions here implement exactly that enumeration, with NAND as the
target gate set. NAND alone is functionally complete, so every Boolean
function has a NAND circuit.
"""


# ----------------------------------------------------------------------
# Single gates
# ----------------------------------------------------------------------

def and_gate(first, second):
    """AND of two bits."""
    return 1 if (first == 1 and second == 1) else 0


def or_gate(first, second):
    """OR of two bits."""
    return 1 if (first == 1 or second == 1) else 0


def not_gate(first):
    """NOT of one bit."""
    return 1 - first


def xor_gate(first, second):
    """XOR of two bits."""
    return first ^ second


def nand_gate(first, second):
    """NAND of two bits: the negation of AND."""
    return 1 - and_gate(first, second)


GATE_FUNCTIONS = {
    "AND": and_gate,
    "OR": or_gate,
    "NOT": not_gate,
    "XOR": xor_gate,
    "NAND": nand_gate,
}


def evaluate_gate(name, first, second):
    """Apply one named gate to two input bits. NOT ignores the second bit."""
    if name == "NOT":
        return not_gate(first)
    return GATE_FUNCTIONS[name](first, second)


# ----------------------------------------------------------------------
# Truth tables
# ----------------------------------------------------------------------

def all_inputs(num_inputs):
    """Every input bit string, as a list of tuples, in counting order."""
    inputs = []
    for value in range(2 ** num_inputs):
        bits = []
        for position in range(num_inputs):
            bits.append((value >> position) & 1)
        inputs.append(tuple(bits))
    return inputs


def truth_table(function, num_inputs):
    """Truth table of a Python function of num_inputs bits."""
    return tuple(function(*bits) for bits in all_inputs(num_inputs))


def circuit_truth_table(gates, num_inputs):
    """Truth table of a circuit given as a list of (gate name, wire a, wire b).

    Wires 0 .. num_inputs-1 are the inputs. Every gate writes its result to a
    new wire at the end of the list, so a circuit is a straight-line program.
    The output of the circuit is the value on the last wire.
    """
    outputs = []
    for bits in all_inputs(num_inputs):
        wires = list(bits)
        for name, first, second in gates:
            wires.append(evaluate_gate(name, wires[first], wires[second]))
        outputs.append(wires[-1])
    return tuple(outputs)


def truth_tables_equal(first, second):
    """Exact comparison of two truth tables. No tolerance is needed."""
    return first == second


# ----------------------------------------------------------------------
# Search for an equivalent NAND circuit
# ----------------------------------------------------------------------

def all_nand_circuits(num_inputs, num_gates):
    """Every NAND circuit with exactly num_gates gates.

    Each circuit is a list of wire pairs. A pair (a, b) means: take the value
    on wire a and on wire b, NAND them, and store the result on a new wire.
    """
    partials = [[]]
    for step in range(num_gates):
        next_partials = []
        for gates in partials:
            num_wires = num_inputs + len(gates)
            for first in range(num_wires):
                for second in range(first, num_wires):
                    next_partials.append(gates + [(first, second)])
        partials = next_partials
    return partials


def find_nand_circuit(target_table, num_inputs, max_gates):
    """The smallest NAND circuit with the same truth table, or None.

    This is the classical emulation: compute the truth table of the input,
    then look for a circuit over the target gate set that has the same table.
    Because the search stops at max_gates, this is the bounded version, and
    for a bounded size it always terminates.
    """
    for num_gates in range(0, max_gates + 1):
        for wire_pairs in all_nand_circuits(num_inputs, num_gates):
            gates = [("NAND", first, second) for first, second in wire_pairs]
            if circuit_truth_table(gates, num_inputs) == target_table:
                return {"gates": gates, "num_gates": num_gates}
    return None


def emulate_circuit(source_gates, num_inputs, max_gates):
    """Emulate a circuit over any classical gate set using only NAND gates.

    Returns the truth table of the source circuit and the NAND circuit that
    was found, if any. The comparison is exact.
    """
    table = circuit_truth_table(source_gates, num_inputs)
    found = find_nand_circuit(table, num_inputs, max_gates)
    return {
        "source_truth_table": table,
        "nand": found,
        "exact": found is not None,
    }


def minimal_gate_counts(num_inputs, max_gates):
    """The smallest NAND circuit size for every Boolean function on num_inputs bits.

    Entries are None for functions no circuit within max_gates produces.
    """
    counts = []
    for value in range(2 ** (2 ** num_inputs)):
        table = []
        for position in range(2 ** num_inputs):
            table.append((value >> position) & 1)
        found = find_nand_circuit(tuple(table), num_inputs, max_gates)
        if found is None:
            counts.append(None)
        else:
            counts.append(found["num_gates"])
    return counts


def count_emulated_functions(num_inputs, max_gates):
    """How many of the 2^(2^n) Boolean functions a bounded NAND search covers."""
    counts = minimal_gate_counts(num_inputs, max_gates)
    covered = 0
    for count in counts:
        if count is not None:
            covered += 1
    return {"covered": covered, "total": len(counts)}
