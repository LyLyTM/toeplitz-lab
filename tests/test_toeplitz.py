import math
import unittest
from fractions import Fraction as F

from toeplitz_lab import *


class TestExactMatrices(unittest.TestCase):
    def test_ar1_entries(self):
        m = ar1_cov(4, F(1, 2))
        self.assertEqual(m[0], [F(1), F(1, 2), F(1, 4), F(1, 8)])
        self.assertEqual(m[2][0], F(1, 4))

    def test_tridiag_entries(self):
        m = tridiag_cov(5, F(1, 2))
        self.assertEqual(m[0], [F(1), F(1, 2), F(0), F(0), F(0)])
        self.assertEqual(trace_exact(m), F(5))

    def test_ones_rq_closed_form(self):
        for n in [1, 2, 4, 8, 16]:
            for rho in [F(1, 2), F(9, 10), F(-1, 3)]:
                self.assertEqual(ones_rq_ar1_closed(n, rho),
                                 rayleigh_exact(ar1_cov(n, rho), rect_envelope(n)))

    def test_ones_rq_values(self):
        self.assertEqual(ones_rq_ar1_closed(16, F(1, 2)), F(720897, 262144))
        self.assertEqual(rayleigh_exact(tridiag_cov(8, F(1, 2)), rect_envelope(8)),
                         F(15, 8))

    def test_corner_diff(self):
        for n in [4, 8, 16]:
            self.assertEqual(corner_diff_sq_exact(n, F(1, 2)), F(1, 2))
            self.assertEqual(corner_diff_sq_exact(n, F(1, 3)), F(2, 9))

    def test_circulant_ones_eigenvector(self):
        # ones is an exact eigenvector of the circulant with eigenvalue 2,
        # but not of the Toeplitz matrix (boundary rows sum to 3/2)
        n = 8
        c = circulant_tridiag(n, F(1, 2))
        self.assertTrue(all(sum(row) == 2 for row in c))
        t = tridiag_cov(n, F(1, 2))
        self.assertEqual(sum(t[0]), F(3, 2))
        self.assertEqual(sum(t[1]), F(2))

    def test_gershgorin_contains_spectrum(self):
        mat = ar1_cov(12, F(1, 2))
        lo, hi = gershgorin_bounds(mat)
        ev = jacobi_eig(mat)[0]
        self.assertLessEqual(float(lo), ev[-1] + 1e-9)
        self.assertGreaterEqual(float(hi), ev[0] - 1e-9)
        self.assertLess(hi, ar1_spectrum_max(F(1, 2)))  # finite-N rows are shorter


class TestEnvelopes(unittest.TestCase):
    def test_dirichlet_rect(self):
        for n in [4, 8, 16, 64]:
            self.assertEqual(dirichlet_energy_exact(rect_envelope(n)), F(2, n))

    def test_dirichlet_parabolic_values(self):
        self.assertEqual(dirichlet_energy_exact(parabolic_envelope(4)), F(5, 13))
        self.assertEqual(dirichlet_energy_exact(parabolic_envelope(8)), F(5, 41))
        self.assertEqual(dirichlet_energy_exact(parabolic_envelope(16)), F(1, 29))

    def test_parabolic_limit_10_vs_sine_pi2(self):
        n = 200
        e = float(dirichlet_energy_exact(parabolic_envelope(n)))
        self.assertAlmostEqual(e * (n + 1) ** 2, 10.0, delta=0.01)
        self.assertAlmostEqual(sine_dirichlet_energy(n) * (n + 1) ** 2,
                               math.pi ** 2, delta=0.01)
        self.assertLess(sine_dirichlet_energy(n), e)  # sine is optimal

    def test_rect_much_worse_than_sine(self):
        n = 64
        ratio = float(dirichlet_energy_exact(rect_envelope(n))) / sine_dirichlet_energy(n)
        self.assertGreater(ratio, 13)

    def test_parabolic_rq_near_lambda1_tridiag(self):
        n = 32
        parab = float(rayleigh_exact(tridiag_cov(n, F(1, 2)), parabolic_envelope(n)))
        lam1 = tridiag_eigenvalues(n, F(1, 2))[0]
        self.assertLess(parab, lam1)
        self.assertLess(lam1 - parab, 1e-4)


class TestKappa(unittest.TestCase):
    def test_single_peak_order(self):
        order = kappa_order([F(2)], 4)
        self.assertEqual([k for k, _, _ in order], [F(2), F(8), F(18), F(32)])

    def test_clusters(self):
        cl = kappa_clusters([F(1), F(4), F(9)], 4)
        self.assertEqual(cl[F(4)], [(0, 2), (1, 1)])
        self.assertEqual(cl[F(9)], [(0, 3), (2, 1)])
        self.assertEqual(cl[F(36)], [(1, 3), (2, 2)])

    def test_no_cluster_generic(self):
        self.assertEqual(kappa_clusters([F(1), F(2)], 3), {})


class TestSpectraFloat(unittest.TestCase):
    def test_tridiag_deficit_scaling(self):
        for n in [32, 64, 128]:
            lam1 = tridiag_eigenvalues(n, F(1, 2))[0]
            self.assertAlmostEqual((2 - lam1) * (n + 1) ** 2,
                                   math.pi ** 2 / 2, delta=0.01)

    def test_sine_is_tridiag_eigenvector(self):
        n = 16
        mat = tridiag_cov(n, F(1, 2))
        rq = rayleigh_float(mat, sine_envelope(n))
        self.assertAlmostEqual(rq, tridiag_eigenvalues(n, F(1, 2))[0], places=10)

    def test_mode_m_deficit_m_squared(self):
        n = 64
        mat = tridiag_cov(n, F(1, 2))
        d1 = 2 - rayleigh_float(mat, sine_envelope(n, 1))
        d3 = 2 - rayleigh_float(mat, sine_envelope(n, 3))
        self.assertAlmostEqual(d3 / d1, 9.0, delta=0.05)

    def test_ar1_curvature_exact(self):
        self.assertEqual(ar1_spectrum_max(F(1, 2)), F(3))
        self.assertEqual(ar1_curvature(F(1, 2)), F(6))
        self.assertEqual(ar1_curvature(F(9, 10)), F(1710))

    def test_ar1_deficit_approaches_prediction_from_below(self):
        vals = []
        for n in [16, 32, 64]:
            lam1 = power_lambda(ar1_cov_float(n, 0.5))
            vals.append((3 - lam1) * (n + 1) ** 2)
        self.assertTrue(vals[0] < vals[1] < vals[2] < 6 * math.pi ** 2)

    def test_sine_crossover(self):
        # rho=0.9: rect wins at N=16, sine wins at N=64; crossover at 46
        self.assertLess(ar1_rq_float(0.9, sine_envelope(16)),
                        ar1_rq_float(0.9, [1.0] * 16))
        self.assertGreater(ar1_rq_float(0.9, sine_envelope(64)),
                           ar1_rq_float(0.9, [1.0] * 64))
        self.assertLess(ar1_rq_float(0.99, sine_envelope(64)),
                        ar1_rq_float(0.99, [1.0] * 64))

    def test_ar1_matvec_matches_matrix(self):
        n, rho = 10, 0.7
        vec = [math.sin(i + 1) for i in range(n)]
        fast = ar1_matvec_float(rho, vec)
        mat = ar1_cov_float(n, rho)
        slow = [sum(mat[i][j] * vec[j] for j in range(n)) for i in range(n)]
        for a, b in zip(fast, slow):
            self.assertAlmostEqual(a, b, places=12)

    def test_narrowband_cluster_and_phase(self):
        n, w0 = 64, 1.0
        mat = narrowband_cov(n, 0.95, w0)
        ev, _ = jacobi_eig(mat)
        self.assertLess(ev[0] - ev[1], 0.2)          # clustered top pair
        self.assertGreater(ev[1] - ev[2], 5.0)       # separated from rest
        env = sine_envelope(n)
        rqs = [rayleigh_float(mat, [env[k] * math.cos(w0 * (k + 1) + phi)
                                     for k in range(n)])
               for phi in [i * math.pi / 8 for i in range(8)]]
        self.assertLess(max(rqs) - min(rqs), 0.02)   # phase nearly free

    def test_perturbation_sine_filter_robust(self):
        n = 32
        mat = ar1_cov(n, F(1, 2))
        sine_rq = rayleigh_float(mat, sine_envelope(n))
        _, vecs_p = jacobi_eig(perturb(mat, 0.2))
        sample_rq = rayleigh_float(mat, vecs_p[0])
        self.assertGreater(sine_rq, sample_rq)  # fixed filter beats overfit one

    def test_frobenius_identity(self):
        mat = ar1_cov(12, F(1, 2))
        ev = jacobi_eig(mat)[0]
        self.assertAlmostEqual(float(frobenius_sq_exact(mat)),
                               sum(x * x for x in ev), places=8)
        self.assertAlmostEqual(sum(ev), 12.0, places=8)


if __name__ == "__main__":
    unittest.main()
