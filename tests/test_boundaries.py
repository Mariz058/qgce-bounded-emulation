"""Tests for the boundary demonstration."""

from qgce import boundaries, qgcc
from qgce.circuits import gate_set


def make_net():
    """The fixed operation list used in the boundary tests."""
    return qgcc.build_net(gate_set("H", "T", "S", "X"), max_depth=2)


def test_scan_has_one_row_per_parameter():
    """201 parameters from 0 to 1 give 201 rows."""
    rows = boundaries.emulation_of_family(boundaries.scan_parameters(200), make_net())
    assert len(rows) == 201
    assert rows[0]["parameter"] == 0.0
    assert rows[-1]["parameter"] == 1.0


def test_lambda_zero_returns_the_identity():
    """RZ(0) is the identity, and the identity is in the list."""
    rows = boundaries.emulation_of_family(boundaries.scan_parameters(200), make_net())
    assert rows[0]["index"] == 0
    assert rows[0]["distance"] < 1e-12


def test_the_answer_switches_at_some_parameter():
    """Along a smooth family the chosen operation has to change."""
    rows = boundaries.emulation_of_family(boundaries.scan_parameters(200), make_net())
    assert len(boundaries.jump_parameters(rows)) > 0


def test_the_output_jumps_much_more_than_the_input_moves():
    """A tiny step in the parameter produces a large change in the answer."""
    net = make_net()
    rows = boundaries.emulation_of_family(boundaries.scan_parameters(200), net)
    worst = boundaries.largest_output_jump(rows, net)
    assert worst["jump"] > 1.0
    assert worst["jump"] > 100 * worst["step"]


def test_finitely_many_answers_are_used():
    """The emulator can only answer with an element of the finite list."""
    net = make_net()
    rows = boundaries.emulation_of_family(boundaries.scan_parameters(200), net)
    assert boundaries.distinct_answers(rows) >= 2
    assert boundaries.distinct_answers(rows) <= len(net)


def test_worst_error_stays_below_the_two_extremes():
    """Every family member is within the largest possible distance of the list."""
    rows = boundaries.emulation_of_family(boundaries.scan_parameters(200), make_net())
    assert boundaries.worst_error(rows) <= 2.0
