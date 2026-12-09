# Walkthrough of the code

This file explains every function in the project, one paragraph each, in the
order the functions appear in the files. The idea is that you can read the
paragraph next to the function and then explain it in your own words.

How the pieces fit: `main.py` calls the five demos, each demo calls functions
from one module, and every module talks to the simulator in `qgce/circuits.py`
and the distance functions in `qgce/distance.py`. Nothing else is imported
apart from numpy and `itertools`.

---

## qgce/circuits.py

### Gate functions

**identity_gate()** returns the 2x2 identity matrix as a complex numpy array.
It means "do nothing to the qubit", and it is used as the starting point when
the program multiplies gates into a circuit, because multiplying by the
identity changes nothing.

**pauli_x()** returns the matrix `[[0, 1], [1, 0]]`, the bit flip. On |0> it
gives |1> and the other way round.

**pauli_y()** returns `[[0, -i], [i, 0]]`. It is used only inside the Y
rotation, to keep the rotation formulas short.

**pauli_z()** returns `[[1, 0], [0, -1]]`, the phase flip. It leaves |0> alone
and turns |1> into -|1>.

**hadamard()** returns `(1/sqrt(2)) * [[1, 1], [1, -1]]`, the gate that turns
|0> into an equal superposition of |0> and |1>. It is its own inverse, which
one of the tests checks.

**phase_gate(theta)** returns the diagonal matrix `diag(1, exp(i*theta))`. It
leaves |0> alone and multiplies |1> by a phase, so it changes no measurement
probability but changes what happens later in the circuit.

**t_gate()** calls `phase_gate` with theta = pi/4. Together with the Hadamard
gate it forms the universal set {H, T} used in every emulation example.

**s_gate()** calls `phase_gate` with theta = pi/2, which is exactly the T gate
applied twice. That identity is the reason the search finds S in two gates.

**rotation_x(theta)** returns `cos(theta/2) * I - i * sin(theta/2) * X`. This is
the standard rotation around the X axis; the half angle is part of the formula
because a rotation by 2*pi has to bring the state back to minus itself, not to
itself.

**rotation_y(theta)** is the same formula with Y instead of X.

**rotation_z(theta)** returns `diag(exp(-i*theta/2), exp(i*theta/2))`. It is
used as the one-parameter family in the boundary demo, because lambda can be
moved smoothly and the matrix moves smoothly with it. Note that it differs
from `phase_gate` by a global phase, which the docstring says out loud.

### Gate sets and states

**gate_set(*names)** takes gate names such as `"H"` and `"T"` and returns a
dictionary from name to matrix, using the module level `GATES` dictionary. The
rest of the program always works with these dictionaries, so a gate is never
looked up by a hard coded matrix.

**basis_state(index, num_qubits=1)** returns a column vector with a single 1 at
position `index` and zeros elsewhere. For one qubit, index 0 is |0> and index
1 is |1>.

**probabilities(state)** returns the absolute value squared of every entry of
the state vector. These are the probabilities of the basis states if the qubit
is measured.

**embed_gate(gate, qubit, num_qubits)** builds the full matrix of a one-qubit
gate inside a bigger register, by taking the tensor product of identities with
the gate itself at position `qubit`. This is the only place where two-qubit
states appear, and it is what makes the two-qubit example in section 1 work.

### The Circuit class

**Circuit.__init__(num_qubits=1)** stores the number of qubits and starts an
empty list of gates. Each entry of that list is a triple (name, matrix, qubit),
so the circuit keeps the readable name next to the matrix.

**Circuit.add_gate(name, matrix, qubit=0)** appends one gate to the end of the
circuit. The order of the list is the order of application: the first entry is
applied to the state first.

**Circuit.depth()** returns the number of gates in the circuit. It is what the
depth cap in the search refers to.

**Circuit.names()** returns just the gate names as a list, which is what gets
printed and what a found sequence looks like.

**Circuit.unitary()** multiplies the embedded gate matrices together and
returns the matrix of the whole circuit. The loop does `total = gate @ total`,
so the first gate ends up on the right hand side of the product, which is the
side that acts on the state first.

**Circuit.run(initial_state=None)** applies the circuit to a state vector and
returns the new vector. If no state is given it starts from |0...0>, which is
the usual starting state.

### Helpers used by the search

**circuit_from_names(names, gate_set_map, num_qubits=1)** builds a `Circuit`
object from a list of gate names and a gate set. The search works with plain
tuples of names, so this is how a found sequence is turned back into something
that can be simulated and printed.

**sequence_unitary(sequence, gate_set_map)** does the same multiplication as
`Circuit.unitary` but for a one-qubit sequence of names, without building a
`Circuit` object. The search calls it thousands of times, so keeping it short
matters.

**standard_test_states()** returns six one-qubit states: |0>, |1>, |+>, |->,
|+i> and |-i>. Any one-qubit gate that agrees with another on all six has to
be the same gate, which is why they are used for the checks.

**worst_state_difference(first, second, states=None)** applies two gates to the
same test states and returns the largest distance between the outputs. It is
the check that an emulated circuit really behaves like the target, not only
that some number in a search was small.

---

## qgce/distance.py

**operator_distance(first, second)** returns the operator norm of the
difference, which numpy computes as the largest singular value. This is the
error measure the paper uses, and it has a physical meaning: it is the largest
change the two gates can make to any state.

**frobenius_distance(first, second)** returns the square root of the sum of the
squared entry differences. It is easier to read but less meaningful, so it is
used only in the tests to confirm that the operator norm is never larger.

**state_distance(first_state, second_state)** returns the length of the
difference of two state vectors. It is used when comparing what two gates do to
a state.

**matrices_close(first, second, tolerance=1e-9)** is a fast entry by entry
comparison with a tolerance. It is used where thousands of comparisons happen,
such as collecting the distinct gates of a group, because it is much cheaper
than a singular value.

**closest_in_list(target, matrices)** goes through a list of matrices and
returns the index of the closest one together with its distance. If the list is
empty it returns -1 and infinity, which the callers read as "nothing found".

**is_unitary(matrix, tolerance=1e-9)** multiplies the conjugate transpose by the
matrix and checks that the result is the identity. Every gate in the project is
checked this way in the tests.

---

## qgce/qgce.py

**all_sequences(gate_names, depth)** returns an iterator over every tuple of
gate names of exactly that length, using `itertools.product`. This is the whole
candidate set of the bounded search: with two gate names and depth 10 there are
1024 tuples.

**best_approximation(target, gate_set_map, max_depth)** is the search itself. It
starts from the empty circuit, then for every depth from 1 to the cap it tries
every sequence of that depth, computes its unitary and keeps it if the distance
to the target is smaller than the best so far. It returns a dictionary with the
best sequence, its distance and its depth.

**emulate_gate(target, gate_set_map, max_depth, delta)** calls
`best_approximation` and adds two entries to the result: the delta that was
asked for, and a `found` flag that says whether the best distance is within
that delta. This is the bounded QGCE function of the project: same idea as the
paper's function, but with a fixed gate set and a depth cap.

**distance_by_depth(target, gate_set_map, max_depth)** returns one row per
depth, where each row is the best distance reachable with at most that many
gates. It keeps a running minimum, which is why the printed table never goes
up. This is the function that shows the approximation improving in steps.

**reachable_unitary_count(gate_set_map, max_depth, tolerance=1e-9)** counts how
many different matrices the gate set can produce within the depth cap, adding
one row per depth. It is the number that keeps growing for a universal gate set
and stops for a finite group.

**_is_new(candidate, known, tolerance)** returns True when the candidate differs
from every matrix already in the list. It is the helper behind the counting and
the group closure.

**generated_group_size(gate_set_map, max_elements=200, tolerance=1e-9)** closes
the gate set under multiplication: it starts from the identity and the gates,
then keeps multiplying known elements by the gates and adding what is new. It
stops either when nothing new appears, which means the group is finite and the
count is exact, or when the count passes the cap, which is what an infinite
group looks like when you enumerate it. It returns the count and a `finished`
flag.

**number_of_circuits(gate_set_map, max_depth)** returns how many circuits the
search visits, which is the sum of |gate set|^d for d from 1 to the cap. It is
printed to show why a compiler cannot simply search: the number doubles with
every extra gate.

---

## qgce/qgcc.py

**build_net(gate_set_map, max_depth, tolerance=1e-9)** returns the finite list
of operations: every circuit up to the depth cap, with duplicates removed. This
is the project's version of the paper's delta-net, that is, the list of
operations the hardware can run.

**_sequences_up_to(gate_set_map, depth)** returns every gate name sequence of
exactly that depth. It is the small helper `build_net` uses to walk all
circuits.

**_already_in_net(candidate, net, tolerance)** returns True when a matrix equal
to the candidate is already in the list, comparing with the operator distance.
It is how the duplicates are removed.

**net_size_by_depth(gate_set_map, max_depth)** returns how many distinct
operations the list holds for each depth cap. The numbers 1, 5 and 17 in the
output come from here, and they show that most short circuits coincide.

**covering_radius(net, samples)** returns the largest distance from one of the
sampled gates to the nearest operation in the list. That is the delta for which
the list is a delta-net on those samples. It is a measured estimate over a
fixed set of 200 random gates, not a proof, and the docstring says so.

**concatenate_in_net(net, first, second, delta)** multiplies two operations of
the list and finds the list element closest to the product. It returns a
dictionary with the found flag, the index of the replacement and the distance.
This is the bounded QGCC function: a finite search over the list, so it always
terminates.

**closure_defect(net)** goes through every pair of operations, multiplies them
and measures the distance from the product to the closest element of the list.
It returns the worst pair and its distance. A value above zero means the list
is not closed under multiplication, which is why an exact replacement does not
always exist.

**exact_concatenations(net, tolerance=1e-9)** counts how many pairs multiply to
something that is already in the list, and returns that count together with the
total number of pairs. The output shows 97 out of 289 for the 17-operation
list, so 192 pairs have no exact answer.

---

## qgce/classical.py

**and_gate(first, second)**, **or_gate(first, second)**, **not_gate(first)**,
**xor_gate(first, second)** and **nand_gate(first, second)** are the five
Boolean gates, each a few lines of integer logic. They are written as separate
functions so the truth tables in the tests can call them directly.

**evaluate_gate(name, first, second)** looks a gate up by name and applies it.
NOT is the only gate with one input, so it ignores the second argument, which
is why this function exists instead of calling the dictionary directly.

**all_inputs(num_inputs)** returns every input bit string in counting order,
with the first input as the least significant bit. Everything on the classical
side uses this order, so truth tables are always indexed the same way.

**truth_table(function, num_inputs)** applies a Python function to every input
string and returns the outputs as a tuple. It is used in the tests and to build
the tables of the basic gates.

**circuit_truth_table(gates, num_inputs)** evaluates a circuit given as a list
of (gate name, wire a, wire b) triples. Wires 0 to N-1 are the inputs, every
gate writes its result to a new wire at the end, and the output of the circuit
is the value on the last wire. This is a straight line program, which is the
classical version of a gate circuit.

**truth_tables_equal(first, second)** compares two tables with `==`. It looks
trivial and it is the whole point of the classical side: the comparison is
exact, so no tolerance has to be chosen anywhere.

**all_nand_circuits(num_inputs, num_gates)** returns every NAND circuit with
exactly that many gates. It builds them level by level: at each step it takes
every partial circuit and adds one gate that reads any two of the wires that
exist at that moment. The number of circuits grows quickly, which is why the
demo stays at two and three inputs.

**find_nand_circuit(target_table, num_inputs, max_gates)** tries every circuit
size from 0 up to the cap and returns the first circuit whose truth table
equals the target table. It returns None when no circuit within the cap works.
This is the classical emulation: compute the table, then search for a circuit
with the same table.

**emulate_circuit(source_gates, num_inputs, max_gates)** takes a circuit over
any classical gate set, computes its truth table and looks for a NAND circuit
with that table. It returns the source table, the found circuit and an exact
flag. The examples are AND, OR, XOR and NOT.

**minimal_gate_counts(num_inputs, max_gates)** returns the smallest NAND
circuit size for every Boolean function of that many inputs, with None where
no circuit within the cap works. The number of functions is 2^(2^N), so 16 for
two inputs.

**count_emulated_functions(num_inputs, max_gates)** counts how many of those
functions were covered and returns the count with the total. For two inputs
with a cap of five gates the answer is 16 out of 16, which is NAND being
functionally complete, checked by search instead of by quoting the theorem.

---

## qgce/boundaries.py

**family_targets(parameters)** returns one pair per parameter: the parameter
itself and the matrix RZ(pi * lambda). That is the one-parameter family of gate
sets from the paper, reduced to the single gate that actually changes.

**emulation_of_family(parameters, net)** runs the bounded emulator along the
family. For each parameter it asks for the closest operation in the list and
records the parameter, the index that was chosen and the distance that was
reached.

**jump_parameters(rows)** goes through the rows and returns the parameters where
the chosen index changed. Those are the points where the emulator switched to a
different operation.

**largest_output_jump(rows, net)** measures the distance between the operations
returned for two neighbouring parameters and returns the biggest one, together
with the parameter where it happened and the size of the step. This is the
number that matters: a step of 0.005 in the input produced a jump of 1.8478 in
the output.

**worst_error(rows)** returns the largest distance from a family member to the
list over the whole scan. It is the delta the list would need to cover this
family, and it comes out as 1.4142.

**distinct_answers(rows)** counts how many different operations the emulator
returned over the scan. It is 4 for the 17-operation list, which shows that the
output set is finite while the input moves along a curve.

**scan_parameters(num_steps)** returns the parameters 0, 1/num_steps, ...,
1, both ends included. With 200 steps that is 201 values, which is the number
of rows in the scan.

---

## main.py

**print_header(title)** prints a line of equals signs, the title and another
line of equals signs, so the five sections are easy to find in the output.

**random_unitary_samples(count)** returns a fixed set of random one-qubit
unitaries, made by taking the QR decomposition of a complex random matrix and
correcting the phases. The random generator is seeded, so the printed covering
radius is the same on every run.

**show_sequence(sequence)** turns a tuple of gate names into a string with
spaces, or into "(empty circuit)" when the tuple is empty. It is only about
printing.

**demo_circuit_simulator()** runs section 1: H on |0>, H then T on |0>, X on
|0>, and a two-qubit circuit with H on the first qubit and X on the second. It
prints state vectors and probabilities, and it points out that the T gate
changed the phase but not the probabilities.

**demo_qgce()** runs section 2, the six emulation examples: S found exactly as
`T T`, RY(1.2) approximated as `T T T T H`, the table of distance by depth, the
same search failing at delta = 0.01, the non-universal set {H, S} stuck at
0.7654 with the group sizes 192 and no closure, and the count of circuits the
search visits. It also checks the found circuits on the six test states.

**demo_qgcc()** runs section 3: it builds the 17-operation list, measures how
dense it is, measures the worst closure defect (1.6629), shows that 97 of 289
pairs are exact, checks that every pair has a replacement at delta equal to the
defect, and prints one pair for five different deltas to show that only the
tolerance decides the answer.

**demo_classical()** runs section 4: it emulates AND, OR, XOR and NOT with NAND
gates, prints the truth tables and the circuits, then counts the NAND circuit
size of all 16 Boolean functions of two bits and reports that all 16 are
covered.

**demo_boundary()** runs section 5: it scans the family RZ(pi * lambda) with
201 parameters, prints the worst error, the number of distinct answers, the
number of switches, the largest jump and the step that produced it, and
explains in the printed text why a jump means the function cannot be computed.

**print_summary()** runs section 6: four short paragraphs that say what was
implemented, that both implemented versions are finite searches, and that the
classical version needs no bound because truth tables are finite and equality
is decidable.

**main()** calls the five demos in order and then the summary. The
`if __name__ == "__main__"` line at the bottom means `python main.py` runs
`main()`, while importing the file from the tests does not run anything.
