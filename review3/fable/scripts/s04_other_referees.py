"""s04. "Other referees" (PROOFS.md, section 8; draft, Section 6): a referee who draws the interval class d with
probability pi_d. The single-voice term for unequal question probabilities, the closed form for balanced referees,
and what happens when the referee is not balanced.

Third review; nothing is imported from the package under review.
Run:  python -I s04_other_referees.py
"""
import cmath
import itertools
import math
import pathlib
import sys
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import minimize

import r3common as rc

FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def section(t):
    print("\n== " + t + " ==")


rng = np.random.default_rng(20261204)

# ------------------------------------------------------------------------------------------------------------
section("1. The identity for any weights pi_d, on behaviours that are not written plans")


def weighted_win_probability(n, C, P, pi, p):
    """Lower degree uniform, interval class d with probability pi[d]; p[(l,u)][(a,b)] a behaviour."""
    return sum(pi[d] / n * sum(p[(l, (l + d) % n)][(a, b)] for a in (1, -1) for b in (1, -1) if rc.move_wins(n, C, P, d, a, b))
               for l in range(n) for d in C)


worst = 0.0
for trial in range(600):
    n = int(rng.integers(3, 10))
    labels = rng.integers(0, 3, n)
    C = sorted(d for d in range(n) if labels[d])
    P = {d for d in C if labels[d] == 2}
    if not C:
        continue
    w = rng.uniform(0, 1, len(C)) * rng.integers(0, 2, len(C)) + 1e-3
    pi = dict(zip(C, w / w.sum()))
    kap, _ = rc.profile(n, set(C), P)
    flags = {d: (0 if d in P else 1, 1 if (d - 2) % n in C else 0, 1 if (d + 2) % n in C else 0) for d in C}
    if trial % 3 == 2:
        psi, EA, EB = rc.random_quantum_strategy(n, n, int(rng.integers(2, 4)), rng)
        p = rc.born(psi, EA, EB)
        m, mp_, E = rc.box_from_probabilities(p, n, n)
    else:
        m, mp_, E = rc.random_ns_box(n, n, rng, extreme=(trial % 3 == 1))
        p = rc.box_probabilities(m, mp_, E)
    c0pi = sum(pi[d] * (flags[d][0] / 2 + (flags[d][1] + flags[d][2]) / 4) for d in C)
    B = sum(pi[d] * (flags[d][1] - flags[d][2]) for d in C)
    formula = c0pi + sum(pi[d] * float(kap[d]) * E[l, (l + d) % n] for l in range(n) for d in C) / n + B / 4 * (m.mean() - mp_.mean())
    worst = max(worst, abs(weighted_win_probability(n, set(C), P, pi, p) - formula))
check(worst < 1e-12, f"Pr[win] = c0(pi) + (1/n) sum pi_d kappa_d E(l, l+d) + (B/4)(m - m'), B = sum pi_d (i_d - o_d): 600 random systems, weights and behaviours (largest error {worst:.1e})")
C7, P7 = {0, 2, 4, 5}, {0, 4}
fl = {d: (1 if (d - 2) % 7 in C7 else 0) - (1 if (d + 2) % 7 in C7 else 0) for d in sorted(C7)}
print("  counterpoint system, i_d - o_d by interval class:", fl)
check(fl == {0: 0, 2: 0, 4: 1, 5: -1}, "for the counterpoint system B = pi_fifth - pi_sixth")

# ------------------------------------------------------------------------------------------------------------
section("2. Balanced referees: the closed form against an exact upper bound and an exact classical value")
kap7, _ = rc.profile(7, C7, P7)


def analyse(pi):
    """pi: dict d -> Fraction. Returns (c0, closed form, exact upper bound, classical value) for a balanced referee."""
    den = 1
    for v in pi.values():
        den = den * v.denominator // math.gcd(den, v.denominator)
    c0 = sum(pi[d] * ((0 if d in P7 else 1) * F(1, 2) + F((1 if (d - 2) % 7 in C7 else 0) + (1 if (d + 2) % 7 in C7 else 0), 4)) for d in C7)
    # Pr = c0 + (1/7) sum_l sum_d pi_d kappa_d E = c0 + (1/(28 den)) sum N E with the integer matrix N = 4 den pi_d kappa_d
    N = [[int(4 * den * pi.get((u - l) % 7, F(0)) * kap7[(u - l) % 7]) for u in range(7)] for l in range(7)]
    val, U, _ = rc.sdp_bound(rc.level1_matrix(N, [0] * 7, [0] * 7), rank=6, sweeps=20000, restarts=3, seed=1)
    upper = c0 + U / (28 * den)
    closed = float(c0) + max(abs(sum(float(pi[d] * kap7[d]) * cmath.exp(2j * math.pi * k * d / 7) for d in C7)) for k in range(7))
    Nf = np.array(N, dtype=float)
    S = np.array(list(itertools.product((1.0, -1.0), repeat=7)))
    classical = c0 + F(int(round(np.abs(S @ Nf).sum(axis=1).max())), 28 * den)
    return c0, closed, upper, classical


referees = {"uniform": {0: F(1, 4), 2: F(1, 4), 4: F(1, 4), 5: F(1, 4)},
            "fifths and sixths only": {0: F(0), 2: F(0), 4: F(1, 2), 5: F(1, 2)},
            "octaves three times as often": {0: F(1, 2), 2: F(1, 6), 4: F(1, 6), 5: F(1, 6)},
            "no thirds, octaves rare": {0: F(1, 10), 2: F(0), 4: F(9, 20), 5: F(9, 20)},
            "octaves only rarely, thirds often": {0: F(1, 20), 2: F(11, 20), 4: F(1, 5), 5: F(1, 5)},
            "random balanced": None}
printed = {"uniform": (0.84635, 0.821429), "fifths and sixths only": (0.743732, 0.714286), "octaves three times as often": (0.897187, 0.880952),
           "no thirds, octaves rare": (0.724934, 0.685714)}
for name, pi in referees.items():
    if pi is None:
        a, b, c = (int(x) for x in rng.integers(1, 9, 3))
        tot = a + b + 2 * c
        pi = {0: F(a, tot), 2: F(b, tot), 4: F(c, tot), 5: F(c, tot)}
    c0, closed, upper, classical = analyse(pi)
    print(f"  {name:34s} pi = {[str(pi[d]) for d in (0, 2, 4, 5)]}: c0 = {c0}, closed form {closed:.6f}, exact upper bound {float(upper):.9f}, classical {classical} = {float(classical):.6f}")
    check(closed <= float(upper) < closed + 1e-8, f"{name}: the closed form is the entangled value (exact bound within 1e-8)")
    if name in printed:
        check(abs(closed - printed[name][0]) < 1e-6 and abs(float(classical) - printed[name][1]) < 1e-6, f"{name}: as printed in RESULTS.md E13 Part B")
c0, closed, upper, classical = analyse(referees["fifths and sixths only"])
check(abs(closed - (1 / 4 + math.cos(math.pi / 28) ** 2 / 2)) < 1e-12 and classical == F(5, 7), "fifths and sixths only: the odd cycle game itself, 1/4 + varpi/2: 5/7 against 1/4 + cos^2(pi/28)/2")

# ------------------------------------------------------------------------------------------------------------
section("3. Referees who are not balanced: fifths and sixths unequally likely")
S = np.array(list(itertools.product((1, -1), repeat=7)))
print("  (octave, third, fifth, sixth) | B | classical | best two-qubit strategy found | exact level-1 bound (with positivity) | naive formula (does not apply)")
for weights in ((F(1, 4), F(1, 4), F(26, 100), F(24, 100)), (F(1, 4), F(1, 4), F(27, 100), F(23, 100)), (F(1, 4), F(1, 4), F(3, 10), F(1, 5)),
                (F(1, 4), F(1, 4), F(7, 20), F(3, 20)), (F(1, 4), F(1, 4), F(3, 20), F(7, 20)), (F(1, 4), F(1, 4), F(23, 100), F(27, 100))):
    pi = dict(zip((0, 2, 4, 5), weights))
    den = 100
    # Pr = c0 + (1/(28 den)) [ sum N E + nA.m + nB.m' ], integers:  N = 4 den pi_d kappa_d,  nA = den B = -nB  (from (B/4)(m - m'))
    c0 = sum(pi[d] * ((0 if d in P7 else 1) * F(1, 2) + F((1 if (d - 2) % 7 in C7 else 0) + (1 if (d + 2) % 7 in C7 else 0), 4)) for d in C7)
    N = [[int(4 * den * pi.get((u - l) % 7, F(0)) * kap7[(u - l) % 7]) for u in range(7)] for l in range(7)]
    Bbal = pi[4] - pi[5]
    nA, nB = [int(den * Bbal)] * 7, [-int(den * Bbal)] * 7
    w2 = 0.0
    for trial in range(40):                         # the integer form against the rules, on random behaviours
        m, mp_, E = rc.random_ns_box(7, 7, rng, extreme=(trial % 2 == 1))
        p = rc.box_probabilities(m, mp_, E)
        form = float(c0) + (sum(N[l][u] * E[l, u] for l in range(7) for u in range(7)) + sum(nA[l] * m[l] for l in range(7)) + sum(nB[u] * mp_[u] for u in range(7))) / (28 * den)
        w2 = max(w2, abs(weighted_win_probability(7, C7, P7, {d: float(v) for d, v in pi.items()}, p) - form))
    assert w2 < 1e-12
    naive = float(c0) + max(abs(sum(float(pi[d] * kap7[d]) * cmath.exp(2j * math.pi * k * d / 7) for d in C7)) for k in range(7))
    Ni, nAi, nBi = np.array(N), np.array(nA), np.array(nB)
    classical = c0 + F(int((np.abs(S @ Ni + nBi[None, :]).sum(axis=1) + S @ nAi).max()), 28 * den)

    def planar(params):
        s_, ta, tb = params[0], params[1:8], params[8:15]
        corr = np.outer(np.cos(ta), np.cos(tb)) + math.sin(2 * s_) * np.outer(np.sin(ta), np.sin(tb))
        return float(c0) + ((Ni * corr).sum() + math.cos(2 * s_) * (nAi @ np.cos(ta) + nBi @ np.cos(tb))) / (28 * den)

    best = None
    for t in range(120):
        x0 = np.concatenate([[rng.uniform(0.3, 1.2)], rng.uniform(0, 2 * math.pi, 14)])
        res = minimize(lambda x: -planar(x), x0, method="BFGS", options={"gtol": 1e-10})
        if best is None or -res.fun > best[0]:
            best = (-res.fun, res.x)
    psi, EA, EB = rc.planar_strategy(best[1][0], list(best[1][1:8]), list(best[1][8:15]))
    born_score = weighted_win_probability(7, C7, P7, {d: float(v) for d, v in pi.items()}, rc.born(psi, EA, EB))
    sv, U1 = rc.level1_with_positivity(N, nA, nB, [(l, (l + d) % 7) for l in range(7) for d in sorted(C7)])
    upper1 = float(c0 + U1 / (28 * den))
    assert abs(born_score - best[0]) < 1e-9 and born_score <= upper1 + 1e-9
    verdict = (f"advantage of at least {100 * (born_score - float(classical)):.3f} points" if born_score > float(classical) + 1e-7
               else ("no advantage (the exact bound meets the classical value to %.0e)" % max(upper1 - float(classical), 1e-12) if upper1 - float(classical) < 1e-6 else "none found; not excluded by this bound"))
    print(f"  {[str(x) for x in weights]} | {str(Bbal):6s} | {str(classical):9s} = {float(classical):.6f} | {born_score:.6f} | {upper1:.6f} | {naive:.6f} | {verdict}")
print("  (total variation distance from the uniform referee: 0.01, 0.02, 0.05, 0.10, 0.10, 0.02; half the gap of the generic game is 0.0125)")

print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
