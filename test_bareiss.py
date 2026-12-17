import itertools
import math
import random
import unittest

from bareiss import determinant, residue


def leibniz(a):
    total = 0
    for p in itertools.permutations(range(len(a))):
        parity = sum(y > x for i,x in enumerate(p) for y in p[:i])
        total += (-1)**parity * math.prod(a[i][j] for i,j in enumerate(p))
    return total


class BareissTests(unittest.TestCase):
    def test_randomized_reference(self):
        rng = random.Random(7893)
        for n in range(7):
            for _ in range(24):
                a = [[rng.randrange(-7,8) for _ in range(n)] for _ in range(n)]
                v = leibniz(a)
                self.assertEqual(determinant(a),v)
                for p in (2,3,7,101):
                    self.assertEqual(residue(a,p),v%p)

    def test_one_pass(self):
        a = [[4,2],[1,2]]
        self.assertEqual(determinant(iter(iter(row) for row in a)),6)
        self.assertEqual(residue(a,3),0)
        self.assertEqual(a,[[4,2],[1,2]])

    def test_big_negative_and_swap(self):
        n = 2**3000+17
        a = [[0,0,n],[0,n,0],[n,0,0]]
        self.assertEqual(determinant(a),-n**3)
        self.assertEqual(residue(a,65537),(-n**3)%65537)

    def test_duplicate_rows(self):
        for a in ([[0]],[[1,2],[1,2]],[[1,4,1],[1,4,1],[3,5,0]]):
            self.assertEqual(determinant(a),0)
            self.assertEqual(residue(a,11),0)

    def test_invalid(self):
        for p in (0,1,4,9,121,2**40+1):
            with self.assertRaises(ValueError):
                residue([],p)
        with self.assertRaises(ValueError):
            determinant([[1,2]])
        with self.assertRaises(TypeError):
            determinant([[1.5]])
