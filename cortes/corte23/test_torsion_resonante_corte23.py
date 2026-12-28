import unittest

import torsion_resonante_corte23 as c23


class TestCorte23(unittest.TestCase):
    def test_formula_vs_direct(self):
        K4 = c23.K_matrix(4)
        K5 = c23.K_matrix(5)
        f4 = c23.RMFormula(K4, 5)
        self.assertEqual([f4.R(n) for n in (2, 3, 4)], [47, 322, 1131])
        self.assertEqual([f4.R(n) for n in (2, 3, 4)],
                         [c23.direct_rank_sum_Q(K4, n, 5) for n in (2, 3, 4)])
        f5 = c23.RMFormula(K5, 6)
        self.assertEqual([f5.R(n) for n in (2, 3)], [105, 1172])
        self.assertEqual([f5.R(n) for n in (2, 3)],
                         [c23.direct_rank_sum_Q(K5, n, 6) for n in (2, 3)])
        fs = c23.RMFormula(c23.SPARSE, 6)
        self.assertEqual(fs.R(2), 105)
        self.assertEqual(fs.R(3), 1172)

    def test_quasipoly_and_periods(self):
        termsK4 = c23.RMFormula(c23.K_matrix(4), 5).symbolic()
        self.assertEqual(c23.terms_period(termsK4), 3)
        self.assertEqual(max(e for e, inv in termsK4), 4)
        table = c23.canonical_table(termsK4, 3, 4)
        for n in range(1, 120):
            self.assertEqual(c23.eval_table(table, 3, n), c23.eval_terms(termsK4, n))
        termsA = c23.RMFormula(c23.ORBITS_DET4[0], 6).symbolic()
        self.assertEqual(c23.terms_period(termsA), 4)
        self.assertEqual(max(e for e, inv in termsA), 5)
        tableA = c23.canonical_table(termsA, 4, 5)
        self.assertEqual([c23.eval_table(tableA, 4, n) for n in (2, 3, 4, 5, 6)],
                         [105, 1172, 5405, 17264, 43989])
        for c, rq in [("B", [119, 1240, 5677, 17912, 45295]),
                      ("C", [122, 1244, 5680, 17904, 45258]),
                      ("D", [125, 1268, 5761, 18096, 45633])]:
            terms = c23.RMFormula(c23.ORBITS_DET4[c23.CLASS_REP[c]], 6).symbolic()
            self.assertEqual([c23.eval_terms(terms, n) for n in (2, 3, 4, 5, 6)], rq)

    def test_twins_extended(self):
        K4, K5 = c23.K_matrix(4), c23.K_matrix(5)
        for p, n, s in [(13, 8, 1), (17, 8, 3)]:
            za, _ = c23.fast_profile(K4, n, p, s)
            zb, _ = c23.fast_profile(c23.REP96, n, p, s)
            self.assertEqual(za, zb)
        for p, n, s in [(13, 8, 1), (17, 8, 3)]:
            za, _ = c23.fast_profile(K5, n, p, s)
            zb, _ = c23.fast_profile(c23.SPARSE, n, p, s)
            self.assertEqual(za, zb)
        terms = c23.RMFormula(K5, 6).symbolic()
        z, _ = c23.fast_profile(K5, 8, 13, 3)
        self.assertEqual(sum(c for e, c in z.items() if e > 0), c23.eval_terms(terms, 8))
        self.assertEqual(z, {0: 1376256, 3: 190009})

    def test_km_dp_and_formula(self):
        self.assertEqual(c23.R_Km_formula(4, 2), 47)
        self.assertEqual(c23.R_Km_formula(5, 3), 1172)
        self.assertEqual(c23.R_Km_formula(11, 3), 1591592)
        self.assertEqual(c23.R_Km_formula(13, 2), 61425)
        self.assertEqual(c23.R_Km_formula(13, 3), 16463720)
        self.assertEqual(c23.K_profile_dp(11, 3, 2),
                         {0: 4251528, 1: 1590226, 2: 332, 3: 924, 4: 110})
        self.assertEqual(c23.K_profile_dp(13, 2, 3),
                         {0: 114688, 1: 59708, 2: 1717})
        self.assertEqual(c23.K_profile_dp(13, 3, 2),
                         {0: 44641044, 1: 16457556, 2: 3588, 3: 2576})
        sets = c23.K_supports(5, 6)
        self.assertEqual(c23.K_profile_dp(5, 3, 2),
                         c23.matroid_predict(6, 3, sets, 2, 1, 10))

    def test_new_twins(self):
        for A, B, d, n_dist in [(c23.A4, c23.B4, 5, 3), (c23.A5, c23.B5, 6, 2)]:
            ta = c23.RMFormula(A, d).symbolic()
            tb = c23.RMFormula(B, d).symbolic()
            self.assertEqual([c23.eval_terms(ta, n) for n in range(1, 61)],
                             [c23.eval_terms(tb, n) for n in range(1, 61)])
            for p, n in [(2, 3), (3, 2), (2, 5)]:
                za, _ = c23.fast_profile(A, n, p, 1)
                zb, _ = c23.fast_profile(B, n, p, 1)
                self.assertEqual(za, zb)
            self.assertNotEqual(c23.geom_sig(A), c23.geom_sig(B))
            self.assertNotEqual(c23.mode_snf_dist(A, n_dist, d),
                                c23.mode_snf_dist(B, n_dist, d))

    def test_orbits_classes(self):
        K4, K5 = c23.K_matrix(4), c23.K_matrix(5)
        self.assertEqual(len(c23.ORBITS_DET4), 11)
        self.assertEqual(len({c23.canon5(M) for M in c23.ORBITS_DET4}), 11)
        self.assertEqual(c23.K5, c23.ORBITS_DET4[10])
        terms = [c23.RMFormula(M, 6).symbolic() for M in c23.ORBITS_DET4]
        groups = {}
        for i, t in enumerate(terms):
            sig = tuple(c23.eval_terms(t, n) for n in range(1, 361))
            groups.setdefault(sig, []).append(i)
        self.assertEqual(sorted(tuple(g) for g in groups.values()),
                         [(0, 10), (1, 3, 9), (2, 5, 7), (4, 6, 8)])
        for c, mem in c23.CLASS_MEMBERS.items():
            for p, n in [(2, 3), (3, 2)]:
                zs = {tuple(sorted(c23.fast_profile(c23.ORBITS_DET4[i], n, p, 1)[0].items()))
                      for i in mem}
                self.assertEqual(len(zs), 1)
        self.assertEqual(c23.beta_support(K4, 5), 8)
        self.assertEqual(c23.beta_support(c23.REP96, 5), 5)
        self.assertEqual(c23.beta_support(c23.ORBITS_DET4[0], 6), 7)
        self.assertEqual(c23.beta_support(c23.ORBITS_DET4[1], 6), 7)

    def test_generating_function(self):
        terms = c23.RMFormula(c23.K_matrix(4), 5).symbolic()
        L = c23.terms_period(terms)
        deg = max(e for e, inv in terms)
        table = c23.canonical_table(terms, L, deg)
        num = c23.gen_num_from_table(table, L, deg)
        for n in range(1, 41):
            self.assertEqual(c23.eval_gf(num, L, deg, n), c23.eval_terms(terms, n))


if __name__ == "__main__":
    unittest.main()
