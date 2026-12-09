# Bounded emulation of quantum gate circuits

Phase 2 (Python implementation) of the CS311 Introduction to Theoretical
Computer Science individual final project.

The paper from Phase 1 is:

> H. Boche, Y. N. Böck, Z. Garcia del Toro, F. H. P. Fitzek,
> "Feynman Meets Turing: The Uncomputability of Quantum Gate-Circuit
> Emulation and Concatenation",
> IEEE Transactions on Computers, vol. 74, no. 3, pp. 1053-1065, March 2025.
> DOI: [10.1109/TC.2024.3506861](https://doi.org/10.1109/TC.2024.3506861)

## What the paper proves

A quantum gate circuit is a product of unitary matrices. Two problems appear
whenever a digital computer has to control quantum hardware:

* **QGCE, gate-circuit emulation.** Rewrite a circuit written over some input
  gate set into a circuit over one fixed target gate set, with error below
  some tolerance delta.
* **QGCC, gate-circuit concatenation.** Given a finite list of operations the
  hardware can run, and two operations from that list, find one operation from
  the list that is close to their product.

Both problems are computable in the classical Boolean world, where every
function on N bits has a truth table and a compiler can enumerate circuits
until the tables match. The paper proves that neither problem has a
Turing-computable solution in the quantum case, even when the input gate set
is restricted to a one-parameter family. The reason is that unitary matrices
form a continuous set, while a program works on discrete descriptions, so an
emulator would have to return one of finitely many answers for a smoothly
varying input. Its output has to jump, and a function with that kind of jump
cannot be computed.

## What this program does

The paper's main result is negative, so the program implements the positive
part that the result leaves open: the **bounded** versions of the two
problems, which are finite searches and therefore computable, together with a
numerical demonstration of the jump that breaks the general case.

1. **A circuit simulator** (`qgce/circuits.py`). Gates are unitary matrices,
   circuits are lists of gates, states are vectors. Everything is numpy, no
   quantum SDK, so every matrix is visible in the code.
2. **Bounded QGCE** (`qgce/qgce.py`). With a fixed target gate set and a cap
   on the circuit depth, the set of candidate circuits is finite, so the
   search is finite and terminates. The program returns the closest circuit
   it found and the distance that was reached.
3. **Bounded QGCC** (`qgce/qgcc.py`). With a fixed finite list of operations,
   the replacement for a product is found by comparing against every element
   of the list. The program also measures how far the list is from being
   closed under multiplication, which is why an exact answer does not exist
   in general.
4. **The classical analogue** (`qgce/classical.py`). The same emulation
   problem for Boolean functions, solved exactly with NAND gates. Truth tables
   are compared as integers, so there is no tolerance anywhere.
5. **The boundary** (`qgce/boundaries.py`). The emulator is run along a
   one-parameter family of gate sets. The input moves smoothly and the answer
   jumps, which is the mechanism behind the paper's theorems, shown with
   numbers instead of only quoted.

## Requirements and how to run

Python 3.9 or newer and numpy. pytest is only needed for the tests.

```
python -m pip install -r requirements.txt
python main.py
```

`python main.py` runs all five sections and prints the results. A full run
takes about five seconds. To run the tests:

```
python -m pytest
```

The output of a full run is saved in `sample_outputs.txt`, and the numbers
quoted below come from that file.

## What the output shows

**Simulator.** H on |0> gives (|0> + |1>)/sqrt(2) with probabilities 0.5 and
0.5. H then T keeps the probabilities and changes only the phase, which is why
a phase gate is invisible in a single measurement.

**Exact emulation.** The S gate is emulated over the target set {H, T} by the
circuit `T T`, with distance 1.2e-16, so the search finds the exact answer
when the answer exists.

**Approximate emulation.** RY(1.2) has no exact circuit over {H, T}. The
search finds `T T T T H` at depth 5, distance 0.1851, and the same circuit
reproduces the target on all six test states to the same accuracy.

**The error goes down with depth, but not smoothly.** The best distance is
0.5910 up to depth 4, 0.1851 from depth 5, and RZ(2.0) stays at 0.9589 until
depth 10, where it drops to 0.6947. Longer circuits help only when the search
reaches a word that happens to be closer.

**A tighter tolerance fails.** With delta = 0.01 the same search up to depth
10 finds nothing, and reports the best distance 0.1851. That is the limit of
the bounded version: a smaller delta needs a larger depth, and the number of
circuits grows exponentially (2046 circuits at depth 10 over two gates).

**A gate set that is not universal can never get closer.** Emulating T over
{H, S} stops at distance 0.7654 at every depth, because {H, S} generates only
the Clifford group, which has 192 elements and is finite. The same function
applied to {H, T} does not close at all, which is what an infinite group looks
like when you enumerate it.

**Concatenation.** The list of all circuits of at most 2 gates from
{H, T, S, X} has 17 operations. 97 of the 289 pairs multiply to something that
is already in the list, so 192 pairs have no exact replacement. The worst pair
is off by 1.6629, and with delta equal to that value every pair gets an
answer. Only the tolerance decides whether the answer counts, the replacement
itself never changes.

**The classical contrast.** All 16 Boolean functions of two bits are emulated
by NAND circuits of at most 5 gates, and the sizes are exactly the ones known
from logic design: NOT needs 1 gate, AND needs 2, OR needs 3 and XOR needs 4.
No tolerance appears anywhere, because comparing two truth tables is exact.

**The boundary.** Along the family RZ(pi * lambda) with lambda from 0 to 1 in
steps of 0.005, the emulator switches its answer 17 times and uses only 4
different operations. The largest jump is 1.8478 at lambda = 0.770, produced
by a step of 0.005 in the input. A small change in the input gives a large
change in the answer, and that is the discontinuity the paper's proof is built
on.

## Files

```
main.py                 runs all five sections, prints the results
qgce/circuits.py        gates, states, the circuit simulator
qgce/distance.py        distances between gates, states and matrices
qgce/qgce.py            bounded emulation search
qgce/qgcc.py            bounded concatenation over a finite operation list
qgce/classical.py       Boolean functions and NAND emulation
qgce/boundaries.py      the one-parameter family and the jump
tests/                  55 tests, one file per module
docs/simplifications.md what was simplified and why
WALKTHROUGH.md          one paragraph per function, for studying the code
sample_outputs.txt      the real output of a full run and of the tests
requirements.txt        numpy, and pytest for the tests
```

## Simplifications and differences from the paper

The program is a bounded, floating point, one-qubit version of the paper's
setting, and the paper's theorems do not apply to it directly. The full list
is in [docs/simplifications.md](docs/simplifications.md). The three that
matter most:

* The depth cap and the fixed gate set replace the paper's function over all
  inputs. That is exactly why the search terminates: the paper's impossibility
  result is about the general function, not about one bounded instance.
* Numbers are numpy doubles, not the computable reals of effective analysis.
  "Computable" here means "the procedure is finite and terminates", not a
  proof in the sense of computable analysis.
* The error is the operator norm of the difference, as in the paper, and it
  counts a global phase as an error. A hardware-oriented version would ignore
  the phase.

## Tests

The tests check the gates (unitarity, H twice is the identity, T twice is S),
the distances (symmetry, the 0 to 2 range, the closest element of a list), the
search (S and X found exactly, a rotation approximated, a tight delta failing,
a non-universal gate set stuck, the distance never increasing with depth), the
operation list (17 operations, no repeats, the defect, tolerance deciding the
answer), the classical side (truth tables, XOR needing four NAND gates, all 16
functions covered) and the boundary (the switch, the size of the jump).

```
python -m pytest -q
55 passed
```

## Reference

H. Boche, Y. N. Böck, Z. Garcia del Toro, F. H. P. Fitzek, "Feynman Meets
Turing: The Uncomputability of Quantum Gate-Circuit Emulation and
Concatenation", IEEE Transactions on Computers, vol. 74, no. 3,
pp. 1053-1065, March 2025. DOI: 10.1109/TC.2024.3506861.
Open access PDF: https://doi.org/10.1109/TC.2024.3506861

The only external library used is numpy. The paper's Section V and VI proofs
use computable analysis (Pour-El and Richards, Weihrauch); this project uses
their result, not their machinery.
