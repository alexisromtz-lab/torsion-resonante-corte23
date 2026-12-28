import unittest

import torsion_resonante_corte26 as c26

c23 = c26.c23


class TestCorte26(unittest.TestCase):
    def test_lema_celda_AB(self):
        za, _ = c23.fast_profile(c26.CE_A, 3, 2, 1)
        zb, _ = c23.fast_profile(c26.CE_B, 3, 2, 1)
        self.assertEqual(za, {0: 10206, 1: 4384, 2: 4})
        self.assertEqual(zb, {0: 10206, 1: 4380, 2: 8})

        fam_a = [
            ((1, 2, 3, 4), (0, 1, 2, 3, 4), 2, [0, 2, 6, 12, 30]),
            ((1, 2, 3, 4), (1, 2, 3, 4), 1, [1, 2, 3, 4, 6]),
        ]
        fam_b = [
            ((0, 1, 4), (0, 1, 2, 5), 3, [0, 2, 12, 36, 150]),
            ((0, 1, 4), (0, 1, 5), 2, [0, 2, 6, 12, 30]),
            ((0, 1, 4), (0, 2, 5), 2, [1, 4, 9, 16, 36]),
        ]
        for lab, M, fam in (("A", c26.CE_A, fam_a), ("B", c26.CE_B, fam_b)):
            for Z, act, k, expected in fam:
                self.assertEqual(c26.cell_k(M, c26.D, Z, act), k)
                vals = [c26.family_count(M, c26.D, Z, act, n)
                        for n in (2, 3, 4, 5, 7)]
                self.assertEqual(vals, expected, msg=lab)
            total = [sum(c26.family_count(M, c26.D, Z, act, n)
                         for Z, act, _, _ in fam) for n in (2, 3, 4, 5, 7)]
            if lab == "A":
                self.assertEqual(total, [(n - 1) ** 2 for n in (2, 3, 4, 5, 7)])
            else:
                self.assertEqual(total, [(n - 1) ** 3 for n in (2, 3, 4, 5, 7)])

    def test_lema_celda_M69_t3(self):
        M = c26.M69
        self.assertEqual(c23.full_snf_vals(M, 2, 12), [0, 0, 0, 0, 0, 2])
        for Z, k, expected in (
            ((0, 1, 2, 3, 4, 5), 1, [1, 2, 3, 4, 6]),
            ((0, 1, 2, 3, 5), 2, [0, 2, 6, 12, 30]),
        ):
            act = tuple(range(6))
            self.assertEqual(c26.cell_k(M, c26.D, Z, act), k)
            vals = [c26.family_count(M, c26.D, Z, act, n)
                    for n in (2, 3, 4, 5, 7)]
            self.assertEqual(vals, expected)

    def test_bockstein_kernel_derecho(self):
        d69 = c26.lift_data(c26.M69)
        self.assertEqual(d69["vals"], [0, 0, 0, 0, 0, 2])
        self.assertEqual(d69["w_dot_r"], 0)
        self.assertEqual(d69["b_dot_w"], 0)
        dtb = c26.lift_data(c26.WITNESS_B)
        self.assertEqual(dtb["vals"], [0, 0, 1])
        self.assertEqual(dtb["w_dot_r"], 1)
        dk = c26.lift_data(c26.K5)
        self.assertEqual(dk["vals"], [0, 0, 0, 0, 2])
        self.assertEqual(dk["w_dot_r"], 0)
        self.assertEqual(dtb["r"], [1, 1, 1])

    def test_atomo_W5_K5(self):
        self.assertEqual(c23.full_snf_vals(c26.K5, 2, 12), [0, 0, 0, 0, 2])
        self.assertEqual(c23.full_snf_vals(c26.W5, 2, 12), [0, 0, 0, 1, 1])
        self.assertEqual(abs(c23.det_bareiss(c26.W5)), 4)
        zw5, _ = c23.fast_profile(c26.W5, 3, 2, 1)
        self.assertEqual(zw5, {0: 2916, 1: 1238, 2: 26})

    def test_vecino_dist2(self):
        z69, _ = c23.fast_profile(c26.M69, 3, 2, 1)
        zn, _ = c23.fast_profile(c26.M69_NEIGH, 3, 2, 1)
        self.assertEqual(c23.direct_rank_sum_Q(c26.M69, 4, c26.D),
                         c23.direct_rank_sum_Q(c26.M69_NEIGH, 4, c26.D) + 8)
        self.assertEqual({k: v for k, v in z69.items() if k > 0},
                         {1: 4438, 2: 58, 3: 4})
        self.assertEqual({k: v for k, v in zn.items() if k > 0},
                         {1: 4456, 2: 40, 3: 4})
        self.assertNotEqual(sum(e * c for e, c in z69.items()),
                            sum(e * c for e, c in zn.items()))


if __name__ == "__main__":
    unittest.main()
