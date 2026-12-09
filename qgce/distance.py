"""How far apart two quantum operations are.

The paper measures the error of an emulation with the operator norm

    || A || = sup over states of || A |psi> || / || |psi> ||,

so the distance between two gates U and V is || U - V ||. This is the
largest difference the two gates can make to any input state, which is why
it is the natural error measure here. numpy computes it as the largest
singular value of the difference.
"""

import numpy as np


def operator_distance(first, second):
    """Operator norm of the difference, the error measure used in the paper."""
    return float(np.linalg.norm(first - second, 2))


def frobenius_distance(first, second):
    """Frobenius norm of the difference. Easier to read, used only in checks."""
    return float(np.linalg.norm(first - second, "fro"))


def state_distance(first_state, second_state):
    """Euclidean distance between two state vectors."""
    return float(np.linalg.norm(first_state - second_state))


def matrices_close(first, second, tolerance=1e-9):
    """Fast entry-by-entry comparison. Used when many matrices are compared."""
    return bool(np.allclose(first, second, atol=tolerance))


def closest_in_list(target, matrices):
    """Index and distance of the matrix closest to target.

    Returns (best_index, best_distance). With an empty list it returns
    (-1, infinity), which the callers treat as "nothing found".
    """
    best_index = -1
    best_distance = float("inf")
    for index, matrix in enumerate(matrices):
        current = operator_distance(target, matrix)
        if current < best_distance:
            best_index = index
            best_distance = current
    return best_index, best_distance


def is_unitary(matrix, tolerance=1e-9):
    """True when matrix^dagger * matrix is the identity within tolerance."""
    product = matrix.conj().T @ matrix
    identity = np.eye(matrix.shape[0])
    return bool(np.allclose(product, identity, atol=tolerance))
