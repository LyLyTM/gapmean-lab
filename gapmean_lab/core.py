"""Exact simulation of mean gap exponents in two-generator semigroups.

Paper: TianChi Huang, "Mean gap exponents and irrationality measures in
two-generator semigroups", arXiv:2612.29229 (submitted 17 Dec 2026).

For irrational 0 < alpha < 1 and Q > 1, arrange Q^(a*alpha+b)
(a, b >= 0 integers) increasingly as (x_i), put
R_i = log(x_i/(x_{i+1}-x_i)) / log log x_i for x_i > e, and average the
nonnegative R_i up to index k to get A_k.  Theorem 1.1: liminf A_k = 1
and limsup A_k = mu(alpha) - 1, where mu is the irrationality exponent.
Corollary 1.2: for two fixed primes p < q the analogous mean B_k over
{p^a q^b} tends to 1.

Ordering and gaps are exact or certified, standard library only:

* quadratic alpha = (u + v*sqrt(d))/w: points a*alpha+b have the form
  (P + Q*sqrt(d))/w with integers P, Q; ordering and gap comparisons
  are integer sign tests, no floating point.
* continued-fraction alpha: alpha is pinned between two consecutive
  convergents (an exact rational interval); a comparison m*alpha - n
  is certified whenever the interval does not contain n/m, which holds
  for all |m| below the sum of the two denominators by the Farey
  property.  Decimal values come from a long convergent.
* rational alpha: exact integer comparisons, duplicates counted.
* prime pairs: ordering by the exact integers p^a q^b.

Scores R(t) = -log(Q^h - 1) / log(t log Q) (eq. (1.1) of the paper,
h = successor gap in t = a*alpha+b space) are evaluated in float64
from the exact gap form h = m*alpha - n, and cross-checked against
Decimal at 50 digits in the tests.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 50

D = Decimal


def sign_sqrt(p: int, q: int, d: int) -> int:
    """Sign of p + q*sqrt(d) by integer arithmetic only."""
    if q == 0:
        return (p > 0) - (p < 0)
    if p == 0:
        return (q > 0) - (q < 0)
    if (p > 0) == (q > 0):
        return 1 if p > 0 else -1
    lhs, rhs = p * p, q * q * d
    if lhs == rhs:
        return 0
    if lhs > rhs:
        return 1 if p > 0 else -1
    return 1 if q > 0 else -1


# ----------------------------------------------------------------------
# alpha models.  Common interface:
#   value          Decimal alpha
#   compare_points(a1,b1,a2,b2)  sign of (a1*alpha+b1)-(a2*alpha+b2)
#   compare_point_int(a,b,t)     sign of (a*alpha+b)-t
#   gap_form_sign(m,n)           sign of m*alpha-n
# ----------------------------------------------------------------------
class QuadAlpha:
    """alpha = (u + v*sqrt(d))/w, 0 < alpha < 1, v,w > 0, d non-square."""

    def __init__(self, u: int, v: int, w: int, d: int, name: str):
        self.u, self.v, self.w, self.d, self.name = u, v, w, d, name
        self.value = (D(u) + D(v) * D(d).sqrt()) / D(w)
        assert 0 < self.value < 1

    def compare_points(self, a1, b1, a2, b2):
        # numerator difference: ((a1-a2)u + (b1-b2)w) + (a1-a2)v sqrt(d)
        return sign_sqrt((a1 - a2) * self.u + (b1 - b2) * self.w,
                         (a1 - a2) * self.v, self.d)

    def compare_point_int(self, a, b, t):
        return sign_sqrt(a * self.u + (b - t) * self.w, a * self.v, self.d)

    def gap_form_sign(self, m, n):
        return sign_sqrt(m * self.u - n * self.w, m * self.v, self.d)


def convergents(partials: list[int]) -> list[tuple[int, int]]:
    """Convergents (p_k, q_k) of [a0; a1, ...]."""
    out = []
    p_prev, p_cur = 0, 1
    q_prev, q_cur = 1, 0
    for a in partials:
        p_prev, p_cur = p_cur, a * p_cur + p_prev
        q_prev, q_cur = q_cur, a * q_cur + q_prev
        out.append((p_cur, q_cur))
    return out


class CFAlpha:
    """alpha given by a continued-fraction prefix [0; a1, ..., an]
    followed by an unspecified tail (all partial quotients >= 1).

    alpha lies strictly between the last two convergents; that rational
    interval certifies every comparison m*alpha - n with |m| below the
    sum of the two denominators (Farey).  The Decimal value uses the
    prefix extended by a tail of 1s, which agrees with every alpha
    sharing the prefix far beyond working precision whenever the last
    partial quotient is large or the prefix is long."""

    def __init__(self, partials: list[int], name: str, tail: int = 1):
        assert partials[0] == 0 and all(a >= 1 for a in partials[1:])
        self.partials = partials
        self.name = name
        conv = convergents(partials)
        (self.p1, self.q1), (self.p2, self.q2) = conv[-2], conv[-1]
        self.certified_m = self.q1 + self.q2
        p, q = convergents(partials + [tail] * 80)[-1]
        self.value = D(p) / D(q)
        assert 0 < self.value < 1

    def gap_form_sign(self, m, n):
        """Certified sign of m*alpha - n (raises if not certifiable)."""
        if m == 0:
            return (0 > n) - (0 < n)
        s1 = m * self.p1 - n * self.q1   # sign at one interval end
        s2 = m * self.p2 - n * self.q2   # sign at the other
        # alpha is strictly inside, so a zero at one end is decided
        # by the other end; opposite strict signs are not certifiable.
        if s1 >= 0 and s2 >= 0 and (s1 or s2):
            return 1
        if s1 <= 0 and s2 <= 0 and (s1 or s2):
            return -1
        raise ArithmeticError(
            f"comparison m={m}, n={n} not certified by CF interval "
            f"between {self.p1}/{self.q1} and {self.p2}/{self.q2}")

    def compare_points(self, a1, b1, a2, b2):
        return self.gap_form_sign(a1 - a2, b2 - b1)

    def compare_point_int(self, a, b, t):
        return self.gap_form_sign(a, t - b)


class RationalAlpha:
    """alpha = u/v in lowest terms: the semigroup has duplicates."""

    def __init__(self, alpha: Fraction, name: str):
        self.alpha = alpha
        self.name = name
        self.value = D(alpha.numerator) / D(alpha.denominator)

    def compare_points(self, a1, b1, a2, b2):
        v = (a1 - a2) * self.alpha.numerator \
            - (b2 - b1) * self.alpha.denominator
        return (v > 0) - (v < 0)

    def compare_point_int(self, a, b, t):
        v = a * self.alpha.numerator \
            + (b - t) * self.alpha.denominator
        return (v > 0) - (v < 0)

    def gap_form_sign(self, m, n):
        v = m * self.alpha.numerator - n * self.alpha.denominator
        return (v > 0) - (v < 0)


# standard alphas
def alpha_sqrt2m1() -> QuadAlpha:
    return QuadAlpha(-1, 1, 1, 2, "sqrt2-1")


def alpha_sqrt3m1() -> QuadAlpha:
    return QuadAlpha(-1, 1, 1, 3, "sqrt3-1")


def alpha_golden() -> QuadAlpha:
    return QuadAlpha(-1, 1, 2, 5, "(sqrt5-1)/2")


def alpha_e_m2() -> CFAlpha:
    # e - 2 = [0; 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, ...]
    partials = [0]
    k = 2
    while len(partials) < 40:
        partials += [1, k, 1]
        k += 2
    return CFAlpha(partials, "e-2 (CF prefix)")


def alpha_pi_m3() -> CFAlpha:
    # pi - 3 = [0; 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, ...]
    return CFAlpha(
        [0, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2],
        "pi-3 (CF prefix)")


def alpha_spike(s: int) -> CFAlpha:
    """[0; 2, 2, 5, 27^s, 1, 1, ...]: one planted huge partial quotient.

    Convergents before the spike: 0/1, 1/2, 2/5, 11/27, and
    |27*alpha - 11| ~ 1/27^(s+1), i.e. approximation exponent
    e(27) ~ s+1.  s = 0 gives a4 = 1 (no spike)."""
    return CFAlpha([0, 2, 2, 5, 27 ** s] + [1] * 10,
                   f"spike s={s} [0;2,2,5,27^{s},1,1,...]")


def alpha_growing_partials(n_terms: int = 12) -> CFAlpha:
    """[0; 1, 2, 3, 4, ...]: unbounded partial quotients but mu = 2."""
    return CFAlpha([0] + list(range(1, n_terms + 1)), "[0;1,2,3,...] mu=2")


# ----------------------------------------------------------------------
# enumeration of L_alpha up to height T (successors included via T+1)
# ----------------------------------------------------------------------
@dataclass
class Point:
    a: int
    b: int
    t: float            # a*alpha + b (float; exact form is (a, b))
    gap_m: int = 0      # successor gap h = gap_m*alpha - gap_n (exact)
    gap_n: int = 0
    gap: float = 0.0
    succ_a: int = -1
    succ_b: int = -1


def enumerate_points(alpha, T: int) -> list[Point]:
    """All distinct points t = a*alpha+b <= T, sorted increasingly,
    each with its successor gap in the full set L_alpha.

    Points up to T+1 are enumerated so every successor (h <= 1, since
    t+1 is always in the set) is present.  Sorting is by float value
    and then certified pairwise with the exact comparator; duplicates
    (rational alpha) are merged and counted in
    `enumerate_points.last_duplicates`."""
    limit = T + 1
    af = float(alpha.value)
    raw: list[tuple[int, int]] = []
    a = 0
    while a * af <= limit + 1e-9:
        b_hi = int(limit - a * af) + 1
        for b in range(max(b_hi, -1) + 1):
            if a * af + b <= limit - 1e-9:
                raw.append((a, b))
            elif alpha.compare_point_int(a, b, limit) <= 0:
                raw.append((a, b))
        a += 1
    raw.sort(key=lambda ab: ab[0] * af + ab[1])
    pts: list[tuple[int, int]] = []
    dups = 0
    for ab in raw:
        if pts:
            c = alpha.compare_points(*pts[-1], *ab)
            if c == 0:
                dups += 1
                continue
            if c > 0:
                raise ArithmeticError("float sort disagrees with exact order")
        pts.append(ab)
    enumerate_points.last_duplicates = dups
    out: list[Point] = []
    for i, (a, b) in enumerate(pts):
        if alpha.compare_point_int(a, b, T) > 0:
            break
        sa, sb = pts[i + 1]
        m, n = sa - a, b - sb
        out.append(Point(a=a, b=b, t=a * af + b, gap_m=m, gap_n=n,
                         gap=m * af - n, succ_a=sa, succ_b=sb))
    return out


enumerate_points.last_duplicates = 0


def count_points(alpha, T: int) -> int:
    """#S_T = #{(a,b) >= 0 : a*alpha+b <= T}, certified row by row."""
    af = float(alpha.value)
    total = 0
    a = 0
    while True:
        b = int(T - a * af)
        while b >= 0 and alpha.compare_point_int(a, b, T) > 0:
            b -= 1
        while alpha.compare_point_int(a, b + 1, T) <= 0:
            b += 1
        if b < 0:
            break
        total += b + 1
        a += 1
    return total


# ----------------------------------------------------------------------
# scores and means
# ----------------------------------------------------------------------
def score_R_decimal(t: Decimal, h: Decimal, Q: Decimal) -> Decimal:
    """R(t) = -log(Q^h - 1) / log(t log Q) at Decimal precision."""
    return -((Q ** h) - 1).ln() / (t * Q.ln()).ln()


def score_R(t: float, h: float, Q: float) -> float:
    logQ = math.log(Q)
    return -math.log(math.expm1(h * logQ)) / math.log(t * logQ)


def mean_M(points: list[Point], Q: float) -> dict:
    """M(T) of eq. (2.1): mean of retained R(t) over t <= T with
    Q^t > e and R(t) >= 0; also retained fraction, last rejected t,
    max R.  Empty mean is 0 by the paper's convention."""
    logQ = math.log(Q)
    total = 0.0
    kept = rejected = 0
    last_rejected_t = None
    max_R = None
    for p in points:
        if p.t * logQ <= 1.0:
            rejected += 1
            last_rejected_t = p.t
            continue
        r = score_R(p.t, p.gap, Q)
        if r < 0:
            rejected += 1
            last_rejected_t = p.t
            continue
        total += r
        kept += 1
        if max_R is None or r > max_R:
            max_R = r
    return {
        "mean": total / kept if kept else 0.0,
        "kept": kept,
        "rejected": rejected,
        "retained_frac": kept / len(points) if points else 0.0,
        "last_rejected_t": last_rejected_t,
        "max_R": max_R,
    }


def interior_boundary(points: list[Point], T: int, beta: float,
                      Q: float) -> dict:
    """Split retained points into interior (a, b > T^beta) and boundary
    E_T as in Section 2; report counts and mean R of each part."""
    Dd = T ** beta
    logQ = math.log(Q)
    sums = {"interior": [0.0, 0], "boundary": [0.0, 0]}
    for p in points:
        if p.t * logQ <= 1.0:
            continue
        r = score_R(p.t, p.gap, Q)
        if r < 0:
            continue
        g = sums["interior" if (p.a > Dd and p.b > Dd) else "boundary"]
        g[0] += r
        g[1] += 1
    out = {"D": Dd}
    for name, (s, c) in sums.items():
        out[name + "_count"] = c
        out[name + "_mean"] = s / c if c else None
    tot = sums["interior"][1] + sums["boundary"][1]
    out["interior_frac"] = sums["interior"][1] / tot if tot else 0.0
    return out


# ----------------------------------------------------------------------
# Diophantine quantities
# ----------------------------------------------------------------------
def displacement(alpha, d: int) -> tuple[int, Decimal]:
    """min_u |d*alpha - u| and the minimising u."""
    x = d * alpha.value
    u0 = int(x.to_integral_value(rounding="ROUND_FLOOR"))
    best_u, best_v = None, None
    for u in (u0 - 1, u0, u0 + 1, u0 + 2):
        v = abs(x - u)
        if best_v is None or v < best_v:
            best_u, best_v = u, v
    return best_u, best_v


def approx_exponent(alpha, d: int) -> float:
    """e(d) = -log|d*alpha-u| / log d; limsup over d equals mu(alpha)-1."""
    _, v = displacement(alpha, d)
    return float(-v.ln() / D(d).ln())


def gap_forms(points: list[Point]) -> dict[tuple[int, int], int]:
    """Multiplicity of each successor-gap form (m, n), h = m*alpha-n."""
    out: dict[tuple[int, int], int] = {}
    for p in points:
        key = (p.gap_m, p.gap_n)
        out[key] = out.get(key, 0) + 1
    return out


def three_distance(alpha, j_max: int) -> dict:
    """In each unit interval [j, j+1) the gaps of L_alpha take at most
    3 distinct values (three-distance theorem; Section 1 describes
    L_alpha cap [j, j+1) as {j + {a*alpha}}).  Returns the maximum
    number of distinct gap forms in any interval j <= j_max."""
    pts = enumerate_points(alpha, j_max + 1)
    by_j: dict[int, set] = {}
    for p in pts:
        j = int(math.floor(p.t + 1e-12))
        if j > j_max:
            continue
        by_j.setdefault(j, set()).add((p.gap_m, p.gap_n))
    worst = max((len(s) for s in by_j.values()), default=0)
    worst_j = next((j for j, s in by_j.items() if len(s) == worst), None)
    return {"max_distinct": worst, "at_j": worst_j, "intervals": len(by_j)}


# ----------------------------------------------------------------------
# prime pairs (Corollary 1.2)
# ----------------------------------------------------------------------
def prime_pair_points(p: int, q: int, T: int) -> list[dict]:
    """Enumerate {p^a q^b} with n <= q^T, sorted by the exact integer n.
    Each entry carries rho_i of eq. (1.5) and the t-space gap
    h = log(n_{i+1}/n_i)/log q with t = log n / log q."""
    limit = q ** (T + 1)
    entries = []
    pa, a = 1, 0
    while pa <= limit:
        n, b = pa, 0
        while n <= limit:
            entries.append((n, a, b))
            n *= q
            b += 1
        pa *= p
        a += 1
    entries.sort()
    assert all(entries[i][0] < entries[i + 1][0]
               for i in range(len(entries) - 1))
    logq = math.log(q)
    cutoff = q ** T
    out = []
    for i, (n, a, b) in enumerate(entries):
        if n > cutoff:
            break
        n_next = entries[i + 1][0]
        rho = (math.log(n) - math.log(n_next - n)) / math.log(math.log(n)) \
            if n > 1 else None
        out.append({
            "n": n, "a": a, "b": b,
            "t": math.log(n) / logq,
            "gap": (math.log(n_next) - math.log(n)) / logq,
            "rho": rho,
        })
    return out


def prime_pair_mean(p: int, q: int, T: int) -> dict:
    """B_k of Corollary 1.2 at height T (k = #{n_i <= q^T})."""
    pts = prime_pair_points(p, q, T)
    kept = [e for e in pts if e["rho"] is not None and e["rho"] >= 0]
    rejected = [e for e in pts if e["rho"] is None or e["rho"] < 0]
    return {
        "mean": sum(e["rho"] for e in kept) / len(kept) if kept else 0.0,
        "k": len(pts),
        "kept": len(kept),
        "retained_frac": len(kept) / len(pts) if pts else 0.0,
        "last_rejected_n": rejected[-1]["n"] if rejected else None,
    }
