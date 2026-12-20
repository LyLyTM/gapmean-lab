import math
import unittest
from decimal import Decimal as D
from fractions import Fraction

from gapmean_lab.core import (
    CFAlpha, QuadAlpha, RationalAlpha, alpha_e_m2, alpha_golden,
    alpha_growing_partials, alpha_pi_m3, alpha_spike, alpha_sqrt2m1,
    alpha_sqrt3m1, approx_exponent, convergents, count_points,
    displacement, enumerate_points, gap_forms, interior_boundary,
    mean_M, prime_pair_mean, prime_pair_points, score_R,
    score_R_decimal, sign_sqrt, three_distance,
)


class TestExactArithmetic(unittest.TestCase):
    def test_sign_sqrt(self):
        self.assertEqual(sign_sqrt(3, -2, 2), 1)    # 3 > 2.828
        self.assertEqual(sign_sqrt(7, -5, 2), -1)   # 7 < 7.071
        self.assertEqual(sign_sqrt(-1, 1, 2), 1)
        self.assertEqual(sign_sqrt(0, 0, 2), 0)
        self.assertEqual(sign_sqrt(5, 0, 3), 1)
        self.assertEqual(sign_sqrt(0, -1, 3), -1)

    def test_quad_compare_matches_decimal(self):
        al = alpha_sqrt2m1()
        for a1 in range(30):
            for b1 in range(10):
                for a2 in range(30):
                    for b2 in range(10):
                        exact = al.compare_points(a1, b1, a2, b2)
                        approx = (a1 * al.value + b1) - (a2 * al.value + b2)
                        self.assertEqual(exact, (approx > 0) - (approx < 0))

    def test_convergents_recurrence(self):
        conv = convergents([0, 2, 2, 5, 27])
        self.assertEqual(conv, [(0, 1), (1, 2), (2, 5), (11, 27), (299, 734)])
        for (p1, q1), (p2, q2) in zip(conv, conv[1:]):
            self.assertEqual(abs(p2 * q1 - p1 * q2), 1)

    def test_cf_interval_certifies_and_rejects(self):
        al = alpha_spike(2)
        self.assertEqual(al.gap_form_sign(27, 11), -1)  # 27a < 11
        self.assertEqual(al.gap_form_sign(-27, -11), 1)
        narrow = CFAlpha([0, 2, 2, 5, 1], "narrow")
        # alpha is strictly inside (13/32, 11/27): endpoint decided
        self.assertEqual(narrow.gap_form_sign(32, 13), 1)
        with self.assertRaises(ArithmeticError):
            narrow.gap_form_sign(59, 24)  # 24/59 strictly inside

    def test_cf_value_inside_interval(self):
        for al in (alpha_e_m2(), alpha_pi_m3(), alpha_spike(3),
                   alpha_growing_partials()):
            lo = min(D(al.p1) / al.q1, D(al.p2) / al.q2)
            hi = max(D(al.p1) / al.q1, D(al.p2) / al.q2)
            self.assertLess(lo, al.value)
            self.assertLess(al.value, hi)


class TestEnumeration(unittest.TestCase):
    def test_points_sorted_gaps_positive_le_1(self):
        for al in (alpha_sqrt2m1(), alpha_golden(), alpha_spike(2),
                   alpha_pi_m3()):
            pts = enumerate_points(al, 60)
            for p, nxt in zip(pts, pts[1:]):
                self.assertLess(p.t, nxt.t)
                self.assertAlmostEqual(p.gap, nxt.t - p.t, places=9)
            for p in pts:
                self.assertGreater(p.gap, 0)
                self.assertLessEqual(p.gap, 1.0 + 1e-12)
                self.assertEqual(al.gap_form_sign(p.gap_m, p.gap_n), 1)

    def test_count_matches_enumeration(self):
        al = alpha_sqrt3m1()
        for T in (10, 25, 50):
            self.assertEqual(count_points(al, T),
                             len(enumerate_points(al, T)))

    def test_count_area_asymptotic(self):
        al = alpha_sqrt2m1()
        ratio = count_points(al, 320) / (320 ** 2 / (2 * float(al.value)))
        self.assertAlmostEqual(ratio, 1.0, delta=0.01)

    def test_rational_duplicates_and_min_gap(self):
        al = RationalAlpha(Fraction(2, 5), "2/5")
        pts = enumerate_points(al, 80)
        self.assertGreater(enumerate_points.last_duplicates, 0)
        self.assertAlmostEqual(min(p.gap for p in pts), 0.2, places=12)
        # distinct points are exactly multiples of 1/5 beyond small t
        self.assertEqual(len(pts), 399)

    def test_rational_mean_decays_toward_zero(self):
        al = RationalAlpha(Fraction(2, 5), "2/5")
        m20 = mean_M(enumerate_points(al, 20), 2.0)["mean"]
        m320 = mean_M(enumerate_points(al, 320), 2.0)["mean"]
        self.assertLess(m320, m20)
        self.assertLess(m320, 0.6)


class TestScoresAndMeans(unittest.TestCase):
    def test_score_float_vs_decimal(self):
        al = alpha_sqrt2m1()
        for p in enumerate_points(al, 40):
            if p.t * math.log(2) <= 1:
                continue
            dec = score_R_decimal(D(p.t), D(p.gap), D(2))
            self.assertAlmostEqual(score_R(p.t, p.gap, 2.0),
                                   float(dec), places=9)

    def test_score_matches_direct_definition(self):
        # R_i = log(x_i/(x_{i+1}-x_i))/log log x_i with x_i = Q^t
        Q, t, h = 3.0, 7.3, 0.01
        x, x_next = Q ** t, Q ** (t + h)
        direct = math.log(x / (x_next - x)) / math.log(math.log(x))
        self.assertAlmostEqual(score_R(t, h, Q), direct, places=12)

    def test_mean_mu2_decreasing_above_1(self):
        al = alpha_sqrt2m1()
        means = [mean_M(enumerate_points(al, T), 2.0)["mean"]
                 for T in (40, 80, 160, 320)]
        self.assertTrue(all(m > 1 for m in means))
        self.assertTrue(all(x > y for x, y in zip(means, means[1:])))
        self.assertLess(means[-1], 1.4)

    def test_retained_fraction_tends_to_1(self):
        al = alpha_sqrt2m1()
        m = mean_M(enumerate_points(al, 160), 2.0)
        self.assertGreater(m["retained_frac"], 0.999)
        self.assertLess(m["last_rejected_t"], 2.0)

    def test_Q_dependence_finite_T(self):
        pts = enumerate_points(alpha_sqrt2m1(), 160)
        self.assertGreater(mean_M(pts, 1.1)["mean"], 3.0)
        self.assertLess(mean_M(pts, 100.0)["mean"], 0.8)
        self.assertGreater(mean_M(pts, 2.0)["mean"],
                           mean_M(pts, 10.0)["mean"])

    def test_spike_raises_mean_monotonically(self):
        means = [mean_M(enumerate_points(alpha_spike(s), 61), 2.0)["mean"]
                 for s in range(5)]
        self.assertTrue(all(x < y for x, y in zip(means, means[1:])))
        self.assertGreater(means[4] - means[0], 2.0)

    def test_spike_exponent(self):
        for s in (1, 2, 3, 4):
            self.assertAlmostEqual(approx_exponent(alpha_spike(s), 27),
                                   s + 1, delta=0.02)

    def test_interior_boundary_split(self):
        pts = enumerate_points(alpha_sqrt2m1(), 160)
        ib = interior_boundary(pts, 160, 0.8, 2.0)
        total = ib["interior_count"] + ib["boundary_count"]
        self.assertEqual(total, mean_M(pts, 2.0)["kept"])
        self.assertGreater(ib["interior_frac"], 0.2)
        self.assertLess(ib["interior_frac"], 0.5)


class TestLemmas(unittest.TestCase):
    def test_lemma22_translation(self):
        al = alpha_sqrt2m1()
        T, beta = 160, 0.8
        Dd = T ** beta
        pts = enumerate_points(al, T)
        interior = [p for p in pts if p.a > Dd and p.b > Dd]
        self.assertGreater(len(interior), 1000)
        for d in (5, 12, 29):
            _, v = displacement(al, d)
            disp = float(v)
            self.assertTrue(all(p.gap <= disp + 1e-12 for p in interior))
            # successor is always strictly closer than the translate
            self.assertTrue(all(p.gap < disp for p in interior))

    def test_lemma31_separation(self):
        al = alpha_sqrt2m1()
        af = float(al.value)
        for d in (70, 169, 408):  # convergent denominators
            T = int(af * d / 4)
            pts = enumerate_points(al, T)
            self.assertGreaterEqual(min(p.gap for p in pts),
                                    af / (8 * T) - 1e-15)

    def test_dirichlet_displacement(self):
        for al in (alpha_sqrt2m1(), alpha_golden(), alpha_pi_m3()):
            for Dd in (10, 50, 200):
                md = min(float(displacement(al, d)[1])
                         for d in range(1, Dd + 1))
                self.assertLessEqual(md, 1.0 / (Dd + 1) + 1e-15)

    def test_eq22_sandwich(self):
        al = alpha_sqrt2m1()
        Q = 2.0
        L, c = math.log(Q), math.log(math.log(Q))
        for p in enumerate_points(al, 80):
            if p.t * L <= 1:
                continue
            N = -math.log(math.expm1(p.gap * L))
            self.assertLessEqual(N, -math.log(p.gap) - c + 1e-12)
            self.assertGreaterEqual(N, -math.log(p.gap) - c - L - 1e-12)

    def test_three_distance(self):
        for al in (alpha_sqrt2m1(), alpha_spike(3), alpha_pi_m3()):
            self.assertLessEqual(three_distance(al, 120)["max_distinct"], 3)

    def test_gap_forms_few(self):
        pts = enumerate_points(alpha_sqrt2m1(), 320)
        forms = gap_forms(pts)
        self.assertLessEqual(len(forms), 20)
        self.assertEqual(sum(forms.values()), len(pts))


class TestPrimePairs(unittest.TestCase):
    def test_prime_points_exact_order(self):
        pts = prime_pair_points(2, 3, 30)
        ns = [e["n"] for e in pts]
        self.assertEqual(ns, sorted(ns))
        self.assertEqual(len(set(ns)), len(ns))
        for e in pts:
            self.assertEqual(e["n"], 2 ** e["a"] * 3 ** e["b"])
            self.assertLessEqual(e["n"], 3 ** 30)

    def test_prime_rho_matches_score(self):
        # rho_i = R(t_i) with Q = q, t = log n / log q
        for e in prime_pair_points(2, 3, 30):
            if e["rho"] is None or e["t"] * math.log(3) <= 1:
                continue
            self.assertAlmostEqual(e["rho"],
                                   score_R(e["t"], e["gap"], 3.0),
                                   places=9)

    def test_prime_mean_near_1(self):
        for p, q in ((2, 3), (2, 5), (3, 5)):
            r = prime_pair_mean(p, q, 80)
            self.assertAlmostEqual(r["mean"], 1.0, delta=0.15)
            self.assertGreater(r["retained_frac"], 0.999)

    def test_prime_last_rejected_small(self):
        self.assertLessEqual(prime_pair_mean(2, 3, 60)["last_rejected_n"], 2)
        self.assertLessEqual(prime_pair_mean(3, 7, 60)["last_rejected_n"], 9)


if __name__ == "__main__":
    unittest.main()
