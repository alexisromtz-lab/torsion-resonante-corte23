import unittest

import torsion_resonante_corte24 as c24

c23 = c24.c23


class TestCorte24(unittest.TestCase):
    def test_contraejemplo_rm_igual(self):
        ta = c23.RMFormula(c24.CE_A, c24.D).symbolic()
        tb = c23.RMFormula(c24.CE_B, c24.D).symbolic()
        self.assertEqual(c23.terms_period(ta), 1)
        self.assertEqual(c23.terms_period(tb), 1)
        self.assertEqual(max(e for e, _ in ta), 6)
        self.assertEqual(max(e for e, _ in tb), 6)
        self.assertEqual([c23.eval_terms(ta, n) for n in range(2, 9)],
                         [281, 4388, 26697, 105008, 318185, 808836, 1811033])
        self.assertEqual([c23.eval_terms(ta, n) for n in range(1, 361)],
                         [c23.eval_terms(tb, n) for n in range(1, 361)])
        self.assertEqual(c23.eval_terms(ta, 3), c23.direct_rank_sum_Q(c24.CE_A, 3, c24.D))
        self.assertEqual(c23.eval_terms(tb, 3), c23.direct_rank_sum_Q(c24.CE_B, 3, c24.D))

    def test_contraejemplo_zj_distinto(self):
        za, _ = c23.fast_profile(c24.CE_A, 3, 2, 1)
        zb, _ = c23.fast_profile(c24.CE_B, 3, 2, 1)
        self.assertEqual(za, {0: 10206, 1: 4384, 2: 4})
        self.assertEqual(zb, {0: 10206, 1: 4380, 2: 8})
        self.assertNotEqual(za, zb)
        self.assertEqual(c24.mass(za), 4388)
        self.assertEqual(c24.mass(zb), 4388)
        self.assertEqual(c23.matroid_predict(c24.D, 3, c23.sets_of_matrix(c24.CE_A, c24.D), 2, 1, 10), za)
        self.assertEqual(c23.matroid_predict(c24.D, 3, c23.sets_of_matrix(c24.CE_B, c24.D), 2, 1, 10), zb)
        z5a, _ = c23.fast_profile(c24.CE_A, 5, 2, 1)
        z5b, _ = c23.fast_profile(c24.CE_B, 5, 2, 1)
        self.assertEqual(z5a[2], 16)
        self.assertEqual(z5b[2], 64)

    def test_contraejemplo_invariantes(self):
        self.assertEqual(c23.geom_sig(c24.CE_A), c23.geom_sig(c24.CE_B))
        self.assertEqual(c24.CE_A[0], [0, 0, 1, 1, 0, 1])
        self.assertEqual(c23.det_bareiss(c24.CE_A), 1)
        self.assertEqual(c23.det_bareiss(c24.CE_B), 1)
        self.assertEqual(c23.beta_support(c24.CE_A, c24.D), 11)
        self.assertEqual(c23.beta_support(c24.CE_B, c24.D), 11)

    def test_gemelos_6x6(self):
        self.assertEqual(len(c24.TWINS), 7)
        for A, B in c24.TWINS:
            ta = c23.RMFormula(A, c24.D).symbolic()
            tb = c23.RMFormula(B, c24.D).symbolic()
            self.assertEqual(c24.curve(ta), c24.curve(tb))
            self.assertNotEqual(c23.geom_sig(A), c23.geom_sig(B))
            self.assertNotEqual(c23.beta_support(A, c24.D), c23.beta_support(B, c24.D))
        A, B = c24.TWINS[0]
        self.assertEqual(c23.fast_profile(A, 3, 2, 1)[0], c23.fast_profile(B, 3, 2, 1)[0])
        self.assertEqual(c23.fast_profile(A, 2, 3, 1)[0], c23.fast_profile(B, 2, 3, 1)[0])
        self.assertNotEqual(c23.mode_snf_dist(A, 2, c24.D), c23.mode_snf_dist(B, 2, c24.D))


if __name__ == "__main__":
    unittest.main()
