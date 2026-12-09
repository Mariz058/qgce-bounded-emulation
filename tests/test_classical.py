"""Tests for the classical Boolean emulation."""

from qgce import classical


def test_truth_tables_of_the_basic_gates():
    """The four basic gates give the tables everybody knows."""
    assert classical.truth_table(classical.and_gate, 2) == (0, 0, 0, 1)
    assert classical.truth_table(classical.or_gate, 2) == (0, 1, 1, 1)
    assert classical.truth_table(classical.xor_gate, 2) == (0, 1, 1, 0)
    assert classical.truth_table(classical.nand_gate, 2) == (1, 1, 1, 0)
    assert classical.truth_table(classical.not_gate, 1) == (1, 0)


def test_circuit_truth_table_of_a_single_gate():
    """A circuit with one AND gate computes AND."""
    table = classical.circuit_truth_table([("AND", 0, 1)], num_inputs=2)
    assert table == (0, 0, 0, 1)


def test_empty_circuit_returns_the_last_input():
    """With no gates the output is the last input wire."""
    table = classical.circuit_truth_table([], num_inputs=2)
    assert table == (0, 0, 1, 1)


def test_and_is_emulated_with_two_nand_gates():
    """AND needs two NAND gates: NAND, then NOT."""
    result = classical.emulate_circuit([("AND", 0, 1)], num_inputs=2, max_gates=5)
    assert result["exact"]
    assert result["nand"]["num_gates"] == 2


def test_xor_needs_four_nand_gates():
    """XOR is the classic example that needs four NAND gates."""
    table = classical.truth_table(classical.xor_gate, 2)
    assert classical.find_nand_circuit(table, 2, max_gates=3) is None
    found = classical.find_nand_circuit(table, 2, max_gates=4)
    assert found["num_gates"] == 4


def test_every_two_input_boolean_function_is_covered():
    """NAND is functionally complete, so all 16 functions are reachable."""
    covered = classical.count_emulated_functions(2, max_gates=5)
    assert covered["covered"] == 16
    assert covered["total"] == 16


def test_emulated_circuit_has_the_same_truth_table():
    """The NAND circuit found must reproduce the source table exactly."""
    source = [("AND", 0, 1), ("OR", 0, 1)]
    result = classical.emulate_circuit(source, num_inputs=2, max_gates=5)
    nand_table = classical.circuit_truth_table(result["nand"]["gates"], 2)
    assert classical.truth_tables_equal(nand_table, result["source_truth_table"])


def test_three_input_and_is_covered():
    """The search also works for three inputs."""
    table = classical.truth_table(lambda a, b, c: a & b & c, 3)
    found = classical.find_nand_circuit(table, 3, max_gates=6)
    assert found is not None
    assert classical.circuit_truth_table(found["gates"], 3) == table
