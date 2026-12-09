"""Bounded emulation of quantum gate circuits.

Course project for CS311 Introduction to Theoretical Computer Science,
based on

  H. Boche, Y. N. Boeck, Z. Garcia del Toro, F. H. P. Fitzek,
  "Feynman Meets Turing: The Uncomputability of Quantum Gate-Circuit
  Emulation and Concatenation", IEEE Transactions on Computers,
  vol. 74, no. 3, pp. 1053-1065, March 2025.
  DOI: 10.1109/TC.2024.3506861

Modules:
  circuits    gates, states and a small circuit simulator
  distance    how far apart two quantum operations are
  qgce        bounded quantum gate-circuit emulation (search over circuits)
  qgcc        bounded quantum gate-circuit concatenation (finite net)
  classical   the Boolean analogue, which is exactly computable
  boundaries  the discontinuity that makes the general problem impossible
"""

from . import boundaries, circuits, classical, distance, qgcc, qgce

__all__ = ["circuits", "distance", "qgce", "qgcc", "classical", "boundaries"]
