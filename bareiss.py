"""Exact integer determinants and compact, checkable nonsingularity witnesses."""
from math import isqrt
from operator import index


def _matrix(rows):
    a = [[index(x) for x in row] for row in rows]
    if any(len(row) != len(a) for row in a):
        raise ValueError("expected a square matrix")
    return a


def determinant(rows):
    """Compute the signed determinant with fraction-free pivoted elimination."""
    a = _matrix(rows)
    if not a:
        return 1
    n = len(a)
    sign, previous = 1, 1
    for col in range(n-1):
        pivot_row = next((j for j in range(col,n) if a[j][col]), None)
        if pivot_row is None:
            return 0
        if pivot_row != col:
            a[col], a[pivot_row] = a[pivot_row], a[col]
            sign *= -1
        pivot = a[col][col]
        for i in range(col+1,n):
            for j in range(col+1,n):
                num = pivot*a[i][j] - a[i][col]*a[col][j]
                q, r = divmod(num, previous)
                if r:
                    raise ArithmeticError("non-exact Bareiss division")
                a[i][j] = q
        previous = pivot
    return sign * a[-1][-1]


def residue(rows, prime):
    """Compute the determinant residue by independent finite-field elimination.

    A nonzero answer certifies nonsingularity. Zero is inconclusive.
    The modulus must be a prime up to 2**32-1; trial division checks it.
    """
    p = index(prime)
    if p < 2 or p >= 2**32 or any(p % j == 0 for j in range(2, isqrt(p)+1)):
        raise ValueError("expected a prime below 2**32")
    a = [[x % p for x in row] for row in _matrix(rows)]
    n, det = len(a), 1
    for c in range(n):
        q = next((j for j in range(c,n) if a[j][c]), None)
        if q is None:
            return 0
        if q != c:
            a[c], a[q] = a[q], a[c]
            det = -det
        det = det*a[c][c] % p
        inv = pow(a[c][c], -1, p)
        for i in range(c+1,n):
            scale = a[i][c] * inv % p
            for j in range(c+1,n):
                a[i][j] = (a[i][j] - scale*a[c][j]) % p
    return det
