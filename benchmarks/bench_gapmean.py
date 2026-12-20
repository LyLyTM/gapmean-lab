"""Benchmark tables for gapmean-lab (arXiv:2612.29229).

Run: python3 benchmarks/bench_gapmean.py
15 tables: mu=2 convergence, Q dependence, planted spikes,
interior/boundary split, approximation exponents, Lemma 2.2/3.1,
gap scaling and forms, three-distance, retained fraction,
rational contrast, prime pairs, counting and eq. (2.2).
"""
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gapmean_lab.core import (
    RationalAlpha, alpha_e_m2, alpha_golden, alpha_growing_partials,
    alpha_pi_m3, alpha_spike, alpha_sqrt2m1, alpha_sqrt3m1,
    approx_exponent, count_points, displacement, enumerate_points,
    gap_forms, interior_boundary, mean_M, prime_pair_mean, score_R,
    three_distance,
)

MU2 = [("sqrt2-1", alpha_sqrt2m1()), ("sqrt3-1", alpha_sqrt3m1()),
       ("golden", alpha_golden()), ("e-2", alpha_e_m2()),
       ("[0;1,2,3..]", alpha_growing_partials())]


def table1():
    print("== 1. M(T), Q=2, mu(alpha)=2 alphas: limit 1 from above ==")
    for name, al in MU2:
        row = []
        for T in (20, 40, 80, 160, 320):
            m = mean_M(enumerate_points(al, T), 2.0)
            row.append(f"T{T}: {m['mean']:.4f} (M-1)logT="
                       f"{(m['mean'] - 1) * math.log(T):.2f}")
        print(f"  {name:14s} " + " | ".join(row))


def table2():
    print("== 2. Q dependence at finite T (sqrt2-1); limit is Q-free ==")
    for Q in (1.01, 1.1, 1.5, 2, 3, 10, 100):
        row = [f"T{T}: {mean_M(enumerate_points(alpha_sqrt2m1(), T), Q)['mean']:.4f}"
               for T in (40, 80, 160, 320)]
        print(f"  Q={Q:<6} " + " | ".join(row))


def table3():
    print("== 3. Planted spike [0;2,2,5,27^s,1,1..]: e(27)=s+1 ==")
    for s in range(5):
        al = alpha_spike(s)
        _, v = displacement(al, 27)
        row = [f"T{T}: {mean_M(enumerate_points(al, T), 2.0)['mean']:.4f}"
               for T in (30, 45, 61, 80, 120, 200, 320)]
        print(f"  s={s} |27a-11|={float(v):.2e} e(27)="
              f"{approx_exponent(al, 27):.3f} " + " | ".join(row))


def table4():
    print("== 4. Spike anatomy at T=61, beta=0.85 (D=32.9) ==")
    for s in range(5):
        al = alpha_spike(s)
        pts = enumerate_points(al, 61)
        ib = interior_boundary(pts, 61, 0.85, 2.0)
        Rs = sorted(score_R(p.t, p.gap, 2.0) for p in pts if p.t > 10)
        print(f"  s={s} M={mean_M(pts, 2.0)['mean']:.4f} "
              f"interior mean={ib['interior_mean']:.4f} "
              f"({ib['interior_frac']:.3f} of points) "
              f"boundary mean={ib['boundary_mean']:.4f} "
              f"median R(t>10)={Rs[len(Rs) // 2]:.4f} "
              f"frac R>2={sum(1 for r in Rs if r > 2) / len(Rs):.3f}")


def table5():
    print("== 5. Approximation exponent e(d), d<2000; limsup = mu-1 ==")
    for name, al in MU2 + [("pi-3", alpha_pi_m3()),
                           ("spike s=2", alpha_spike(2))]:
        es = [(approx_exponent(al, d), d) for d in range(2, 2000)]
        e_max, d_max = max(es)
        print(f"  {name:14s} max e(d)={e_max:.3f} at d={d_max}")
    print("  Dirichlet: min_{d<=D} |d*a-u| * (D+1) <= 1 check")
    for name, al in MU2[:2] + [("pi-3", alpha_pi_m3())]:
        row = []
        for Dd in (10, 50, 200):
            md = min(float(displacement(al, d)[1]) for d in range(1, Dd + 1))
            row.append(f"D{Dd}: {md * (Dd + 1):.3f}")
        print(f"  {name:14s} " + " | ".join(row))


def table6():
    print("== 6. Lemma 2.2 translation: interior h(t) <= |d*a-u| ==")
    al = alpha_sqrt2m1()
    T, beta = 160, 0.8
    Dd = T ** beta
    pts = enumerate_points(al, T)
    interior = [p for p in pts if p.a > Dd and p.b > Dd]
    for d in (5, 12, 29, 50):
        u, v = displacement(al, d)
        disp = float(v)
        ratios = [p.gap / disp for p in interior]
        print(f"  d={d} u={u} disp={disp:.6f} interior={len(interior)} "
              f"violations={sum(1 for r in ratios if r > 1 + 1e-9)} "
              f"max gap/disp={max(ratios):.4f} "
              f"mean={sum(ratios) / len(ratios):.4f}")


def table7():
    print("== 7. Lemma 3.1 separation heights T=floor(a*d/4), sqrt2-1 ==")
    al = alpha_sqrt2m1()
    af = float(al.value)
    for d in (29, 70, 169, 408, 985):
        T = int(af * d / 4)
        pts = enumerate_points(al, T)
        mg = min(p.gap for p in pts)
        print(f"  d={d} T={T} min gap={mg:.6f} a/(8T)={af / (8 * T):.6f} "
              f"ratio={mg / (af / (8 * T)):.3f} min gap*T={mg * T:.4f} "
              f"M={mean_M(pts, 2.0)['mean']:.4f}")


def table8():
    print("== 8. Gap scaling and gap forms (sqrt2-1) ==")
    al = alpha_sqrt2m1()
    for T in (20, 40, 80, 160, 320):
        pts = enumerate_points(al, T)
        forms = gap_forms(pts)
        top = sorted(forms.items(), key=lambda kv: -kv[1])[:3]
        print(f"  T{T}: min gap*T={min(p.gap for p in pts) * T:.4f} "
              f"max gap*T (t>T/2)="
              f"{max(p.gap for p in pts if p.t > T / 2) * T:.4f} "
              f"distinct forms={len(forms)} top={top}")


def table9():
    print("== 9. Three-distance: distinct gap forms per unit interval ==")
    for name, al in MU2[:3] + [("pi-3", alpha_pi_m3()),
                               ("spike s=3", alpha_spike(3))]:
        r = three_distance(al, 200)
        print(f"  {name:14s} max distinct={r['max_distinct']} "
              f"first at j={r['at_j']} over {r['intervals']} intervals")


def table10():
    print("== 10. Interior vs boundary, T=320 sqrt2-1, beta grid ==")
    pts = enumerate_points(alpha_sqrt2m1(), 320)
    for beta in (0.5, 0.7, 0.8, 0.9, 0.95):
        ib = interior_boundary(pts, 320, beta, 2.0)
        im = f"{ib['interior_mean']:.4f}" if ib["interior_mean"] else "  -   "
        print(f"  beta={beta} D={ib['D']:.1f} interior frac="
              f"{ib['interior_frac']:.4f} interior mean={im} "
              f"boundary mean={ib['boundary_mean']:.4f}")


def table11():
    print("== 11. Retained fraction and last rejected t (Lemma 2.1) ==")
    al = alpha_sqrt2m1()
    for Q in (1.1, 1.5, 2, 3, 10, 100):
        row = []
        for T in (80, 320):
            m = mean_M(enumerate_points(al, T), Q)
            row.append(f"T{T}: ret={m['retained_frac']:.4f} "
                       f"last rej t={m['last_rejected_t']}")
        print(f"  Q={Q:<6} " + " | ".join(row))


def table12():
    print("== 12. Rational alpha contrast: duplicates, min gap, M->0 ==")
    for fr in (Fraction(2, 5), Fraction(5, 12), Fraction(41, 100)):
        al = RationalAlpha(fr, str(fr))
        row = []
        for T in (20, 80, 320):
            pts = enumerate_points(al, T)
            row.append(f"T{T}: distinct={len(pts)} "
                       f"dup={enumerate_points.last_duplicates} "
                       f"M={mean_M(pts, 2.0)['mean']:.4f} "
                       f"min gap={min(p.gap for p in pts):.4f}")
        print(f"  a={fr} " + " | ".join(row))


def table13():
    print("== 13. Prime pairs B_k (Corollary 1.2): limit 1 ==")
    for p, q in ((2, 3), (2, 5), (3, 5), (2, 7), (3, 7), (2, 11)):
        row = []
        for T in (20, 40, 60, 80, 100):
            r = prime_pair_mean(p, q, T)
            row.append(f"T{T}: k={r['k']} B={r['mean']:.4f}")
        last = prime_pair_mean(p, q, 100)["last_rejected_n"]
        print(f"  ({p},{q}) last rejected n={last} " + " | ".join(row))


def table14():
    print("== 14. Counting #S_T vs T^2/(2a); eq. (2.2) sandwich ==")
    al = alpha_sqrt2m1()
    af = float(al.value)
    for T in (20, 40, 80, 160, 320):
        c = count_points(al, T)
        print(f"  T{T}: #S_T={c} ratio to area={c / (T * T / (2 * af)):.4f}")
    Q = 2.0
    L, c = math.log(Q), math.log(math.log(Q))
    diffs = []
    for p in enumerate_points(al, 160):
        if p.t * L > 1:
            N = -math.log(math.expm1(p.gap * L))
            diffs.append(N - (-math.log(p.gap) - c))
    print(f"  N(t)-(-log h-c) in [{min(diffs):.4f}, {max(diffs):.4f}], "
          f"paper bounds [{-L:.4f}, 0]")


def table15():
    print("== 15. pi-3 CF prefix (partial 292) vs mu=2 alphas ==")
    al = alpha_pi_m3()
    row = [f"T{T}: {mean_M(enumerate_points(al, T), 2.0)['mean']:.4f}"
           for T in (20, 40, 80, 160, 320)]
    print("  pi-3 M(T): " + " | ".join(row))
    print(f"  pi-3 e(7)={approx_exponent(al, 7):.3f} "
          f"e(106)={approx_exponent(al, 106):.3f} "
          f"|106a-15|={float(displacement(al, 106)[1]):.3e}")
    grow = alpha_growing_partials()
    row = [f"T{T}: {mean_M(enumerate_points(grow, T), 2.0)['mean']:.4f}"
           for T in (20, 40, 80, 160, 320)]
    print("  [0;1,2,3..] M(T): " + " | ".join(row))


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10, table11, table12, table13,
               table14, table15):
        fn()
    print(f"total {time.time() - t0:.1f}s")
