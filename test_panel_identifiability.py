from fractions import Fraction
from itertools import product
import unittest
from panel_identifiability import analyze, first_failure


def matrix_rank(matrix):
    pivots = {}
    for row in matrix:
        row = list(map(Fraction, row))
        for i in range(len(row)):
            v = row[i]
            if not v:
                continue
            if i not in pivots:
                pivots[i] = [a/v for a in row]
                break
            row = [a-v*b for a,b in zip(row,pivots[i])]
    return len(pivots)


def direct(mask, gone, coords):
    r, c = len(mask), len(mask[0])
    nuisance, full = [], []
    for i,j in product(range(r),range(c)):
        if (i,j) not in gone:
            u = [int(k==i) for k in range(r)] + [int(k==j) for k in range(c)]
            nuisance.append(u)
            h = int(mask[i][j])
            full.append(u+[h,h*coords[i]])
    return matrix_rank(full)-matrix_rank(nuisance)


def check_witness(mask, erased, result, coords):
    if result.witness is None:
        z, w = result.constraints
        return z[0]*w[1] != z[1]*w[0]
    a,b,u,v = result.witness
    return (a != 0 or b != 0) and all(
        u[i]+v[j]+mask[i][j]*(a+b*coords[i]) == 0
        for i,row in enumerate(mask) for j in range(len(row)) if (i,j) not in erased
    )


class PanelChecks(unittest.TestCase):
    def test_full_ranks_all_3x3(self):
        coords = (-3,2,8)
        cs = tuple(product(range(3),repeat=2))
        for bits in product((False,True),repeat=9):
            mask = tuple(bits[i:i+3] for i in (0,3,6))
            for erased in [()]+[(c,) for c in cs]:
                result = analyze(mask,erased,coords)
                self.assertEqual(result.rank,direct(mask,erased,coords))
                self.assertTrue(check_witness(mask,erased,result,coords))

    def test_erasure_failure(self):
        mask = [[True,False],[False,True],[True,False]]
        self.assertEqual(analyze(mask).rank,2)
        erased,witness = first_failure(mask,1)
        self.assertEqual(len(erased),1)
        self.assertEqual(analyze(mask,erased).witness,witness)

    def test_coordinate_degeneracy(self):
        mask = [[True,False],[False,True],[True,False]]
        self.assertEqual(analyze(mask,coordinates=[7,7,7]).rank,1)

    def test_empty(self):
        self.assertEqual(analyze([]).witness,(1,0,(),()))
        self.assertEqual(analyze([[],[]]).rank,0)

    def test_validate(self):
        with self.assertRaises(TypeError): analyze([[1]])
        with self.assertRaises(TypeError): analyze([[True],[]])
        with self.assertRaises(TypeError): analyze([[True]],coordinates=[2,3])
        with self.assertRaises(ValueError): analyze([[True]],erased=[(1,0)])
        with self.assertRaises(ValueError): first_failure([[False]],-1)


if __name__ == "__main__":
    unittest.main()
