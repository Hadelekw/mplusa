import itertools
from collections.abc import Callable

import numpy as np

from .base import add, modulo, mult, power
from .convention import (
    ADD_MATRICES,
    HARD_EXTREME_COMPARISON,
    IDENTITY,
    ZERO,
    ZERO_COMPARISON,
)
from .domain import validate_domain


def add_matrices(*args : np.ndarray) -> np.ndarray:
    """
    Tropical matrix addition; performs validation and calculates item-wise extreme of arrays.
    """
    validate_domain(args)
    result = args[0]
    for A in args[1:]:
        result = ADD_MATRICES(result, A)
    return result


def mult_matrices(A : np.ndarray, B : np.ndarray) -> np.ndarray:
    """
    Tropical matrix multiplication; calculates equivalently to the linear matrix multiplication
    but with tropical operations instead.
    """
    if A.shape[1] != B.shape[0]:
        raise ValueError('Given matrices are not of MxN and NxP shapes.')
    result = np.zeros((A.shape[0], B.shape[1]))
    for i in range(A.shape[0]):
        for j in range(B.shape[1]):
            result[i, j] = add(*[mult(A[i, k], B[k, j]) for k in range(A.shape[1])])
    return result


def power_matrix(A : np.ndarray, k : int) -> np.ndarray:
    """
    Tropical matrix exponentiation; repeats tropical matrix multiplication k times.
    """
    result = unit_matrix(A.shape[0], A.shape[1])
    for _ in range(k):
        result = mult_matrices(A, result)
    return result


def modulo_matrices(A : np.ndarray, b : np.ndarray) -> np.ndarray:
    """
    Tropical matrix modulo; calculates the modulo value between the rows of the matrix and
    a vector.
    """
    if b.shape[1] != 1:
        raise ValueError('Given matrix b is not a vertical vector of shape Mx1')
    if A.shape[0] != b.shape[0]:
        raise ValueError('Given matrix b does not have an Mx1 shape against the MxN matrix A.')
    if np.any(A < 0) or np.any(b < 0):
        raise ValueError('Given matrices contain negative values.')
    result = np.zeros(A.shape)
    for i in range(A.shape[0]):
        for j in range(A.shape[1]):
            result[i, j] = modulo(A[i, j], b[i])
    return result


def mult_arrays(A : np.ndarray, B : np.ndarray) -> np.ndarray:
    """
    Performs tropical tensor multiplication of NumPy arrays of any shape.
    The operation is defined as:

    A_{i_0, ..., i_k} * B_{j_0, ..., j_k} = C_{i_0, ..., i_k, j_0, ..., j_k}

    where each element of C is calculated by tropical multiplication of the values in the arrays.
    """
    result = np.zeros((*A.shape, *B.shape))
    for i, value in np.ndenumerate(A):
        for j, other_value in np.ndenumerate(B):
            result[*i, *j] = mult(value, other_value)
    return result


def unit_matrix(width : int, height : int) -> np.ndarray:
    """
    Generates a tropical unit matrix of a given width and height.
    """
    result = np.eye(width, height)
    result[result == 0] = ZERO
    result[result == 1] = IDENTITY
    return result


def kleene_star(A : np.ndarray, iterations : int = -1) -> np.ndarray:
    """
    Calculates the value of tropical Kleene star for a given matrix.
    """
    result = unit_matrix(*A.shape)
    if iterations < 0:
        iterations = A.shape[0] + 1
    for i in range(1, iterations):
        last = power_matrix(A, i)
        result = add_matrices(result, last)
    return result


def kleene_star_series(A : np.ndarray, iterations : int = -1) -> list:
    """
    Calculates all matrices generated during the calculation of tropical Kleene star.
    """
    series = [unit_matrix(*A.shape)]
    if iterations < 0:
        iterations = A.shape[0] + 1
    for i in range(1, iterations):
        series.append(power_matrix(A, i))
    return series


def kleene_plus(A : np.ndarray, iterations : int = -1) -> np.ndarray:
    """
    Calculates the value of tropical Kleene plus for a given matrix.
    """
    result = A.copy()
    if iterations < 0:
        iterations = A.shape[0] + 1
    for i in range(2, iterations):
        last = power_matrix(A, i)
        result = add_matrices(result, last)
    return result


def kleene_plus_series(A : np.ndarray, iterations : int = -1) -> list:
    """
    Calculates all matrices generated during the calculation of tropical Kleene plus.
    """
    series = []
    if iterations < 0:
        iterations = A.shape[0] + 1
    for i in range(1, iterations):
        series.append(power_matrix(A, i))
    return series


def tdet(A : np.ndarray) -> float:
    """
    Calculates the tropical determinant of a matrix.
    """
    used = np.zeros(A.shape[0])
    best = ZERO

    def backtrack(row : int, current_sum : float) -> None|float:
        nonlocal best
        if row == A.shape[0]:
            best = add(best, current_sum)
            return
        if not HARD_EXTREME_COMPARISON(current_sum, best):
            return
        for column in range(A.shape[1]):
            if not used[column]:
                used[column] = 1
                backtrack(row + 1, mult(current_sum, A[row][column]))
                used[column] = 0

    backtrack(0, 0)
    return best


def is_matrix_singular(A : np.ndarray) -> bool:
    """
    Checks if a given matrix is tropically singular using a naive approach.
    """
    if A.shape[0] != A.shape[1]:
        raise ValueError('The matrix must be square.')
    tdet_value = tdet(A)
    times_achieved = 0
    columns = range(A.shape[1])
    for p in itertools.permutations(columns):
        value = mult(*[A[i, p[i]] for i in range(A.shape[0])])
        if value == tdet_value:
            times_achieved += 1
            if times_achieved >= 2:
                return True
    return False


def matrix_rank_tropical(A : np.ndarray) -> int|None:
    """
    A naive approach to calculating a tropical rank of a given matrix.
    """
    for r in range(min(A.shape) - 1, 2, -1):
        rows_to_remove = A.shape[0] - r
        columns_to_remove = A.shape[1] - r
        rows_permutations = itertools.permutations(range(A.shape[0]), rows_to_remove)
        columns_permutations = itertools.permutations(range(A.shape[1]), columns_to_remove)
        for rows in rows_permutations:
            for columns in columns_permutations:
                print(rows, columns)
                minor = A.copy()
                minor = np.delete(minor, rows, 0)
                minor = np.delete(minor, columns, 1)
                if not is_matrix_singular(minor):
                    return minor.shape[0]
    return 1

# TODO:
# def matrix_rank_barvinok  <- unfortunately an NP-hard problem; approximate?
# def matrix_rank_kapranov  <- requires symbolic calculations; decide what to do


def power_algorithm(A : np.ndarray, x_0 : np.ndarray|None = None, iterations : int = 1000) -> tuple:
    """
    An implementation of the power algorithm for finding the eigenvalue of a matrix.
    """
    if x_0 is None:
        xs = [np.ones((A.shape[1], 1))]
    else:
        xs = [x_0]
    for i in range(iterations):
        xs.append(mult_matrices(A, xs[i]))
        for j in range(len(xs) - 1):
            if len(np.unique(xs[-1] - xs[j])) == 1:
                p = len(xs) - 1
                q = j
                c = float(np.unique(xs[-1] - xs[j])[0])
                return p, q, c, xs
    raise ValueError(f'Unable to find the values using the power algorithm within {iterations} iterations.')


def karp_algorithm(A : np.ndarray) -> float:
    """
    An implementation of Karp's algorithm for finding the extreme cycle mean.
    """
    n = A.shape[0]
    dp = np.zeros((n + 1, n))
    for i in range(1, n + 1):
        for j in range(n):
            dp[i, j] = ZERO
            for k in range(n):
                if A[k, j] != ZERO:
                    dp[i, j] = add(dp[i, j], mult(dp[i - 1, k], A[k, j]))
    result = ZERO
    for i in range(n):
        for j in range(n):
            if ZERO_COMPARISON([n, i]) and ZERO_COMPARISON([j, i]) and n != j:
                avg = (dp[n, i] - dp[j, i]) / (n - j)
                result = add(result, avg)
    return result


def kleene_star_algorithm(A : np.ndarray, column : int = 0) -> np.ndarray:
    """
    Returns a non-normalized eigenvector of a tropical matrix.
    """
    l = karp_algorithm(A)  # the tropical cycle mean -- assumed eigenvector
    B = np.add(A, -l)
    B_star = kleene_star(B)
    return B_star[:, [column]]


def modified_kleene_star_algorithm(A : np.ndarray) -> np.ndarray:
    """
    A modified version of the Kleene star algorithm which uses Kleene plus to locate the critical column.
    """
    l = karp_algorithm(A)  # the tropical cycle mean -- assumed eigenvector
    B = np.add(A, -l)
    B_star = kleene_star(B)
    B_plus_diagonal = np.diagonal(kleene_plus(B))
    return B_star[:, np.where(B_plus_diagonal == IDENTITY)[0]]


def eigenvalue(A : np.ndarray, func : Callable = power_algorithm) -> float:
    """
    Calculate the eigenvalue of a matrix using one of the provided methods.
    """
    if func.__name__ == 'power_algorithm':
        p, q, c, _ = func(A)
        return c / (p - q)
    elif func.__name__ == 'karp_algorithm':
        return func(A)
    raise NotImplementedError('The provided function is not supported. Use one of the: power_algorithm, karp_algorihtm.')


def normalize_vector(v : np.ndarray) -> np.ndarray:
    """
    Normalize a vector by substracting the extreme value.
    """
    validate_domain(v)
    if len(v.shape) == 1:
        return v - add(*v)
    elif len(v.shape) == 2 and v.shape[1] == 1:  # check for vertical vectors -- preferred in many calculations
        return v - add(*v[:, 0])
    raise ValueError('Not a valid vector.')


def eigenvector(A : np.ndarray, func : Callable = power_algorithm, normalize : bool = True, **func_kwargs) -> np.ndarray:
    """
    Calculate the eigenvector of a matrix using one of the provided methods.
    """
    if func.__name__ == 'power_algorithm':
        p, q, c, xs = power_algorithm(A, **func_kwargs)
        eigenvalue = c / (p - q)
        result = np.ones_like(xs[0]) * ZERO
        for i in range(1, p - q + 1):
            result = add_matrices(result, power(eigenvalue, (p - q - i)) + xs[q + i - 1])
    elif func.__name__ in ['kleene_star_algorithm', 'modified_kleene_star_algorithm']:
        result = func(A, **func_kwargs)
    else:
        raise NotImplementedError('The provided function is not supported. Use one of the: power_algorithm, kleene_star_algorithm, modified_kleene_star_algorithm.')
    if normalize:
        return normalize_vector(result)
    return result
