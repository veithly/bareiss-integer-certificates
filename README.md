# Bareiss integer certificates

A dependency-free Python 3.9+ module for signed integer determinants.
Use fraction-free elimination when you need the exact value, or a small
prime when you need a compact certificate of nonsingularity.

    >>> from bareiss import determinant, residue
    >>> a = [[0, 5], [2, 1]]
    >>> determinant(a)
    -10
    >>> residue(a, 7)
    4
    >>> residue(a, 5)
    0

A zero residue says only that the prime divides the determinant. It does
not prove singularity. Both functions accept square iterables of integers,
including one-pass generators, leave inputs untouched, and return one for
the empty determinant. Both use cubic arithmetic work and quadratic storage;
integer bit lengths may grow. The modular path accepts primes below 2^32,
verified by trial division.

Run the checks with `python -m unittest` and `python -m doctest README.md`.

MIT licensed.
