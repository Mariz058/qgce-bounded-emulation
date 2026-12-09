# Simplifications and differences from the paper

The paper proves a negative result about two functions defined on the whole
set of unitary matrices. This program does not implement those functions,
because they cannot be implemented. It implements the bounded versions that
can be implemented, and it shows where the boundary is. This file lists every
place where the program is smaller than the paper, and what that means for the
claims it makes.

## 1. Bounded depth and a fixed target gate set

**Paper.** A QGCE function takes a circuit description `y` and an arbitrary
input gate set `Gq`, and returns a circuit over one fixed target gate set
within delta. The function is defined for every input.

**Program.** `qgce/qgce.py` fixes the target gate set ({H, T} in the examples)
and caps the depth at `max_depth`. It then enumerates every circuit up to that
depth and keeps the closest one.

**Consequence.** The search is finite, so it terminates and is computable.
This is not a contradiction of the paper: the paper's result is about the
function that works for all inputs, and a bounded instance is a finite lookup
table, which the paper itself calls trivially computable. What the program
adds is the other side of the boundary: with delta = 0.01 and depth 10 the
same search fails for RY(1.2), which shows the cost of bounding.

## 2. One qubit, and only single-qubit gates in the search

**Paper.** The Hilbert space has dimension N, arbitrary but fixed, and gates
act on N qubits.

**Program.** Every example is one qubit, so all matrices are 2x2. The
simulator can place a gate on any qubit of a multi-qubit register
(`embed_gate`), and section 1 of the output shows a two-qubit example, but the
search only looks for single-qubit circuits. There is no CNOT and no
entanglement.

**Consequence.** The phenomena the paper is about all appear already for one
qubit: a continuous set of operations, a finite group that cannot approximate
(T over {H, S}), an exact answer for some targets and only an approximate one
for others, and a discontinuous emulator along a parameter family. What does
not appear is the extra structure of multi-qubit compiling, such as entangling
gate counts.

## 3. Floating point numbers instead of computable real numbers

**Paper.** The proofs are in computable analysis: computable real numbers Rμ,
computable sequences of rationals, numberings of computable unitary operators,
and the lemma that a total computable function on [0, 1] ∩ Rμ cannot satisfy
F(0) != F(1).

**Program.** Matrices are numpy doubles. Equality of gates is never decided
exactly; it is decided with a tolerance (`matrices_close`,
`operator_distance`).

**Consequence.** "Computable" in this project means "the procedure is finite
and it terminates", which is the intuitive notion and enough for a course
implementation. It is not a statement in the sense of effective analysis, and
the program does not claim to be one. The difference is visible in the code:
where the paper has an exact numbering of a set of operators, this project has
a tolerance and a finite list.

## 4. The error is the operator norm, and a global phase counts as an error

**Paper.** The error is `|| U - V ||`, the operator norm of the difference.

**Program.** `operator_distance` computes the largest singular value of the
difference, which is the same norm, and it is used everywhere.

**Consequence.** Two gates that differ only by a global phase are counted as
different, although no measurement can tell them apart. This shows up as a
floor in the numbers: the identity is at distance 0.196 from RZ(pi/8), and
0.390 from phase(-pi/8), and no circuit can ever do better for those targets
because the whole floor is the phase. A hardware-oriented version would
compare up to a phase, or use a distance that ignores it. The floor does not
affect any of the conclusions, but it is the reason some of the printed
distances look larger than expected.

## 5. The operation list is a small list we build, not hardware calibration data

**Paper.** `U` is a delta-net of operations that the hardware can execute,
which may contain all circuits of some depth, or a calibrated subset.

**Program.** `qgcc/build_net` builds the list as every circuit of at most
`max_depth` gates over a small gate set. With {H, T, S, X} and depth 2 the list
has 17 operations. Measured over 200 random one-qubit gates, the distance from
a random gate to the nearest operation in the list is at most 1.9075, so this
is a delta-net only for a large delta.

**Consequence.** The delta in the concatenation example (1.6629) is large, so
the demonstration is about structure, not about a real device: a finite list
is not closed under multiplication, some products are exactly in the list and
some are not, and the tolerance decides whether an approximate replacement
counts. A real hardware list has thousands of calibrated operations and a much
smaller delta. The code does not depend on the size of the list, only on it
being finite.

## 6. Brute force search instead of a compiler algorithm

**Paper.** The question is whether a Turing-computable function exists, not how
fast it is.

**Program.** The search enumerates all gate sequences up to the depth cap
(`all_sequences`), so it is exponential: 2046 circuits at depth 10 over two
gates. Real compilers use Solovay-Kitaev or number-theoretic synthesis, which
are polynomial in the target accuracy.

**Consequence.** Brute force is the right choice here because it makes the
computability question visible: the candidate set is finite and can be
inspected, and the printed table of distances by depth is a direct picture of
how the reachable set fills up. It is also the reason the program cannot go
much beyond depth 12 in reasonable time, which is stated in the output.

## 7. The classical side is small on purpose

**Paper.** The classical emulation is computable for all N, by computing the
truth table of the input circuit and then enumerating circuits over the target
gate set until the truth tables match.

**Program.** `qgce/classical.py` does exactly that for 2 and 3 inputs, with
NAND as the target gate set, and up to 5 gates.

**Consequence.** This is the paper's own argument implemented, not a
simplification of it: the comparison is exact integer equality, so no delta is
needed, and the enumeration terminates because the number of Boolean functions
on N bits is finite. The sizes are exponential in 2^N, which is why the paper
presents the enumeration as a proof of solvability and not as a practical
compiler. The program stops at N = 3 for the same reason.

## 8. The boundary is demonstrated, not proved

**Paper.** Theorems 1 to 4 are proved with the two technical lemmas about
computable real functions and the fact that a discontinuous function on
[0, 1] ∩ Rμ must be undefined somewhere.

**Program.** `qgce/boundaries.py` runs the emulator along the family
RZ(pi * lambda), records which operation of the finite list is returned for
each lambda, and measures how large the change in the answer is for one step
of the scan. The largest jump is 1.8478 for a step of 0.005, at lambda = 0.770.

**Consequence.** Section 5 of the output is evidence for the mechanism, not a
proof. It shows the jump that the proof turns into a contradiction, and it
shows that the answer set is finite (4 different operations along the whole
scan). The formal step, from the jump to "no total computable function with
F(0) != F(1) exists", is the paper's Lemma 2 and is quoted, not re-proved.

## 9. What the program adds beyond a straight implementation

* The distance to the target as a function of the depth cap, which shows that
  approximation improves in steps and not smoothly.
* The number of distinct gates a gate set generates, computed by closing the
  group: 192 for {H, S}, no closure for {H, T}. This is a concrete picture of
  the difference between a finite and an infinite group, and it explains why a
  non-universal gate set cannot approximate.
* The measurement of the closure defect of the operation list, which is the
  number that decides the smallest delta for which concatenation always
  succeeds.
* A check that a found circuit really acts like the target: both are applied
  to six states and the outputs are compared, so the result is not just a
  number from a search.
