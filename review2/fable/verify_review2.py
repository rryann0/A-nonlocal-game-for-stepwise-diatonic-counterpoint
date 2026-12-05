#!/usr/bin/env python3
"""verify_review2.py  -  second independent review of the package qsound-paper-v3 (4 December 2026).

Written by the reviewer from the statement of the games in the review brief, PLAN.md ("The rules used") and
PROOFS.md section 8. It does not import the package. With --pkg <folder> it additionally reads three of the
package's RESULT files (two stored strategies and the 630-row search table) and scores / cross-checks them.

    python verify_review2.py                                       # everything that needs no file of the package (about 4 minutes)
    python verify_review2.py --pkg path/to/qsound-paper            # adds D3 to D5: stored strategies, the search table, an independent strategy search (about 2 more minutes)
    python verify_review2.py --pkg path/to/qsound-paper --bounds   # adds D6: own upper bounds for the 16 'no' verdicts that rest on a bound (about 15 more minutes)

Needs: numpy, scipy, cvxpy with the CLARABEL solver (SCS is used as a fallback in one place).
Every line "[ok]" is a comparison with a number the review relies on; the last lines count the failures.
The strategy searches are randomised with fixed seeds. They return explicit strategies scored by the Born rule, so a
value they print is a valid lower bound whatever the seed; on another linear-algebra library the last digits, and for
the two marginal games of D5 the local dimension that first succeeds, can differ.

Sections
  A  the family theorem (T12, C12.1, C12.2, hypothesis of C12.3; claims C10 and C15)
  B  forced correlations and the circle of fifths (C12.3, C12.4; claim C16)
  C  upper bounds evaluated in exact arithmetic from the reviewer's own relaxation (P10; C10, C11, C14)
  D  exact C major and the ranged games (T9, C11, C14)
  E  the statistics (P6', P11)
  F  long passages and interval spelling (P8, E11)
"""
import argparse
import csv
import itertools
import json
import math
import os
import re
import time
import warnings
from collections import defaultdict
from fractions import Fraction

import numpy as np
import scipy.sparse as sp
from scipy import stats as sps
from scipy.optimize import linprog
from scipy.special import betaincinv

import cvxpy as cp

warnings.filterwarnings("ignore")
T0 = time.time()
FAILS = []


def head(title):
    print("\n" + "=" * 110 + f"\n{title}   [t = {time.time() - T0:.0f} s]\n" + "=" * 110, flush=True)


def check(label, ok, detail=""):
    print(f"   [{'ok' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail else ""), flush=True)
    if not ok:
        FAILS.append(label)


# ============================================================================================================
# A. The family: n scale degrees in a circle, consonant interval classes C, perfect ones P, each voice +-1 step
# ============================================================================================================
def wins_from_rules(n, C, P, d, a, b):
    """R1-R3 as stated in PROOFS.md section 8. d = u - l (mod n); the new interval is d' = d + b - a."""
    dp = (d + b - a) % n
    if dp not in C:                 # R1: the new vertical is consonant
        return False
    if d in P and dp == d:          # R2: a perfect consonance is not repeated
        return False
    if dp in P and a == b:          # R3: no similar motion into a perfect consonance
        return False
    return True


def build_game(n, C, P):
    """Questions (l, u) with u - l in C, uniform. W[ia][ib] in {0,1}; index 0 <-> +1 (up), index 1 <-> -1 (down)."""
    C, P = frozenset(C), frozenset(P)
    Q = []
    for l in range(n):
        for d in sorted(C):
            W = np.zeros((2, 2))
            for ia, a in enumerate((1, -1)):
                for ib, b in enumerate((1, -1)):
                    W[ia, ib] = 1.0 if wins_from_rules(n, C, P, d, a, b) else 0.0
            Q.append((l, (l + d) % n, W))
    return Q


_PLANS = {}


def plans_matrix(n):
    if n not in _PLANS:
        _PLANS[n] = np.array(list(itertools.product((0, 1), repeat=n)), dtype=np.int8)
    return _PLANS[n]


def classical_allpairs(n, Q):
    """Wins of ALL 4^n pairs of written plans. Returns (max wins, number of optimal pairs, table)."""
    A = plans_matrix(n)
    tot = np.zeros((A.shape[0], A.shape[0]), dtype=np.int32)
    for (l, u, W) in Q:
        tot += W.astype(np.int32)[A[:, l][:, None], A[:, u][None, :]]
    m = int(tot.max())
    return m, int((tot == m).sum()), tot


def classical_bestresponse(Q, nx, ny, na=2):
    """Exact classical value for any game given by its win tables: every plan of the lower voice, best reply of the upper."""
    A = np.array(list(itertools.product(range(na), repeat=nx)), dtype=np.int8)
    S = np.zeros((na, A.shape[0], ny), dtype=np.int32)
    for (l, u, W) in Q:
        Wi = W.astype(np.int32)
        for b in range(na):
            S[b][:, u] += Wi[A[:, l], b]
    return int(S.max(axis=0).sum(axis=1).max())


def profile(n, C, P):
    """kappa and c0 of PROOFS.md section 8 (used for the closed forms only, never to build a game)."""
    C, P = frozenset(C), frozenset(P)
    kappa, c0 = [Fraction(0)] * n, Fraction(0)
    for d in C:
        s = 0 if d in P else 1
        i = 1 if (d - 2) % n in C else 0
        o = 1 if (d + 2) % n in C else 0
        kappa[d] = Fraction(s, 2) - Fraction(i + o, 4)
        c0 += Fraction(s, 2) + Fraction(i + o, 4)
    return kappa, c0 / len(C)


def closed_form(n, C, P):
    kappa, c0 = profile(n, C, P)
    k = np.array([float(x) for x in kappa])
    w = np.exp(2j * np.pi / n)
    khat = np.array([sum(k[d] * w ** (kk * d) for d in range(n)) for kk in range(n)])
    return float(c0) + np.max(np.abs(khat)) / len(C), khat, kappa, c0


def formula_a(n, C, P):
    """T12(a): c0 + (1/(n|C|)) max_a sum_u |sum_l kappa_(u-l) a_l|, as an exact rational."""
    kappa, c0 = profile(n, C, P)
    k4 = np.array([int(4 * x) for x in kappa], dtype=np.int64)
    K = np.array([[k4[(u - l) % n] for u in range(n)] for l in range(n)], dtype=np.int64)
    S = 1 - 2 * plans_matrix(n).astype(np.int64)
    return c0 + Fraction(int(np.abs(S @ K).sum(axis=1).max()), 4 * n * len(C))


Zm = np.array([[1, 0], [0, -1]], float)
Xm = np.array([[0, 1], [1, 0]], float)
I2 = np.eye(2)


def born_planar(Q, s, tA, tB):
    """State cos(s)|00> + sin(s)|11>, observables cos(t) Z + sin(t) X (+1 = up), explicit projectors, Born rule."""
    psi = np.array([np.cos(s), 0, 0, np.sin(s)])

    def proj(t, sg):
        return (I2 + sg * (np.cos(t) * Zm + np.sin(t) * Xm)) / 2
    tot = 0.0
    for (l, u, W) in Q:
        for ia, a in enumerate((1, -1)):
            for ib, b in enumerate((1, -1)):
                if W[ia, ib]:
                    tot += psi @ np.kron(proj(tA[l], a), proj(tB[u], b)) @ psi
    return tot / len(Q)


def born_value_T12(n, C, P, Q):
    """The strategy of T12(b), scored on the rule-built game."""
    _, khat, _, _ = closed_form(n, C, P)
    kk = int(np.argmax(np.abs(khat)))
    g = np.angle(khat[kk])
    return born_planar(Q, np.pi / 4, [2 * np.pi * kk * l / n for l in range(n)], [2 * np.pi * kk * u / n - g for u in range(n)])


class NPA1:
    """Level-1 NPA relaxation (moments of 1, A_l, B_u): an UPPER bound on the entangled value of a two-answer game.
    One compiled problem per n; the objective enters as a parameter."""

    def __init__(self, n):
        self.n = n
        N = 2 * n + 1
        self.G = cp.Variable((N, N), PSD=True)
        self.M = cp.Parameter((N, N), symmetric=True)
        self.prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(self.M, self.G))), [cp.diag(self.G) == 1])

    def value(self, Q):
        n = self.n
        M = np.zeros((2 * n + 1, 2 * n + 1))
        const = 0.0
        for (l, u, W) in Q:
            for ia, a in enumerate((1, -1)):
                for ib, b in enumerate((1, -1)):
                    if W[ia, ib]:
                        const += 0.25
                        M[0, 1 + l] += a / 8; M[1 + l, 0] += a / 8
                        M[0, 1 + n + u] += b / 8; M[1 + n + u, 0] += b / 8
                        M[1 + l, 1 + n + u] += a * b / 8; M[1 + n + u, 1 + l] += a * b / 8
        self.M.value = M
        self.prob.solve(solver="CLARABEL")
        return (self.prob.value + const) / len(Q)


def all_systems(n):
    for lab in itertools.product((0, 1, 2), repeat=n):       # 0 out, 1 imperfect, 2 perfect
        C = tuple(d for d in range(n) if lab[d] > 0)
        if C:
            yield C, tuple(d for d in range(n) if lab[d] == 2)


def enumerate_family(n):
    L = np.array(list(itertools.product((0, 1, 2), repeat=n)), dtype=np.int8)[1:]
    f = (L > 0).astype(np.int16)
    g = (L == 1).astype(np.int16)
    k4 = 2 * g - f * (np.roll(f, 2, axis=1) + np.roll(f, -2, axis=1))     # 4*kappa_d; i_d = f[d-2], o_d = f[d+2]
    return L, k4


def classical_bias4(k4rows, n, chunk=256):
    """max over sign vectors a of sum_u |sum_l a_l (4 kappa)[(u-l) mod n]|: exact small integers held in float32."""
    S = (1 - 2 * plans_matrix(n)[: 2 ** (n - 1)]).astype(np.float32)        # a_0 = +1 without loss
    idx = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
    out = np.empty(len(k4rows), dtype=np.int64)
    for s in range(0, len(k4rows), chunk):
        K = k4rows[s:s + chunk][:, idx].astype(np.float32)
        out[s:s + chunk] = np.rint(np.abs(np.matmul(S[None], K)).sum(axis=2).max(axis=1)).astype(np.int64)
    return out


def classify(n, use_symmetry=True):
    """Every (C, P) on n degrees: classical bias (x4, exact) and n * max |kappa^| (x4, float)."""
    L, k4 = enumerate_family(n)

    def key(rows):
        return ((rows + 2).astype(np.int64) * (5 ** np.arange(n, dtype=np.int64))[None, :]).sum(axis=1)
    keys = key(k4)
    if use_symmetry:          # a rotation of the profile relabels the upper voice's notes; a reflection swaps up and down
        for base in (k4, k4[:, ::-1]):
            for r in range(n):
                keys = np.minimum(keys, key(np.roll(base, r, axis=1)))
    _, first, inv = np.unique(keys, return_index=True, return_inverse=True)
    b4 = classical_bias4(k4[first], n)[inv]
    khat = np.abs(np.fft.fft(k4.astype(float), axis=1))
    return L, k4, b4, n * khat.max(axis=1), khat


def section_A(args):
    head("A1. The generic diatonic game (C10), rebuilt from R1-R3")
    n, C, P = 7, (0, 2, 4, 5), (0, 4)
    Q7 = build_game(n, C, P)
    m, nopt, _ = classical_allpairs(n, Q7)
    val, khat, kappa, c0 = closed_form(n, C, P)
    w = np.exp(2j * np.pi / 7)
    print(f"   verticals {len(Q7)}; best written plans win {m} of {len(Q7)}; optimal pairs of plans {nopt}")
    print(f"   kappa = {[str(x) for x in kappa]}; c0 = {c0}; |kappa^(k)|, k=0..3 = {np.round(np.abs(khat[:4]), 6)}")
    print(f"   -arg kappa^(2) = {-np.degrees(np.angle(khat[2])):.4f} degrees")
    print(f"   closed form {val:.10f};  5/8 + (1/4)|1/2 + (w - w^3)/4| = {5 / 8 + abs(0.5 + (w - w ** 3) / 4) / 4:.10f}")
    bv = born_value_T12(n, C, P, Q7)
    ub = NPA1(7).value(Q7)
    print(f"   Born-rule value of the explicit strategy {bv:.10f}; reviewer's level-1 SDP {ub:.10f}")
    check("classical value 23/28 with 14 optimal pairs", m == 23 and nopt == 14 and len(Q7) == 28)
    check("closed form 0.8463495234 reached by the explicit strategy and not exceeded by the SDP", abs(val - 0.8463495234) < 1e-9 and abs(bv - val) < 1e-12 and abs(ub - val) < 1e-7)
    check("robustness quoted in PLAN.md: half the gap = 0.0125", abs((val - 23 / 28) / 2 - 0.0125) < 1e-4, f"half the gap = {(val - 23 / 28) / 2:.5f}")

    head("A2. Every system on 3 to 8 degrees: all 4^n pairs of plans against T12(a); SDP and Born rule against T12(b) up to 7")
    counts = {}
    for n in (3, 4, 5, 6, 7, 8):
        npa = NPA1(n) if n <= 7 else None
        w_npa = w_born = 0.0
        adv = cnt = 0
        for (C, P) in all_systems(n):
            Q = build_game(n, C, P)
            m, _, _ = classical_allpairs(n, Q)
            assert Fraction(m, len(Q)) == formula_a(n, C, P), (n, C, P)
            cf = closed_form(n, C, P)[0]
            if npa is not None:
                w_npa = max(w_npa, abs(npa.value(Q) - cf))
                w_born = max(w_born, abs(born_value_T12(n, C, P, Q) - cf))
            adv += cf > m / len(Q) + 1e-9
            cnt += 1
        counts[n] = (cnt, int(adv))
        extra = f"; max |SDP - closed form| = {w_npa:.1e}; max |Born - closed form| = {w_born:.1e}" if npa is not None else ""
        print(f"   n = {n}: {cnt} systems, T12(a) exact on all; with an advantage {adv}{extra}   [{time.time() - T0:.0f} s]", flush=True)
        if npa is not None:
            check(f"n = {n}: SDP and explicit strategy agree with the closed form on every system", w_npa < 1e-6 and w_born < 1e-12)
    check("advantage counts n = 3..8 are 6, 0, 105, 216, 1274, 2016", [counts[n][1] for n in range(3, 9)] == [6, 0, 105, 216, 1274, 2016])

    head("A3. Random systems on 9 to 12 degrees: best response from the rule table, SDP, Born rule")
    rng = np.random.default_rng(20261204)
    w_npa = w_born = 0.0
    cnt = 0
    for n in (9, 10, 11, 12):
        npa = NPA1(n)
        for _ in range(40 if n < 12 else 20):
            lab = rng.integers(0, 3, size=n)
            if not (lab > 0).any():
                continue
            C = tuple(int(d) for d in range(n) if lab[d] > 0)
            P = tuple(int(d) for d in range(n) if lab[d] == 2)
            Q = build_game(n, C, P)
            m = classical_bestresponse(Q, n, n)
            if n == 9:
                assert m == classical_allpairs(n, Q)[0]
            assert Fraction(m, len(Q)) == formula_a(n, C, P), (n, C, P)
            cf = closed_form(n, C, P)[0]
            w_npa = max(w_npa, abs(npa.value(Q) - cf))
            w_born = max(w_born, abs(born_value_T12(n, C, P, Q) - cf))
            cnt += 1
    print(f"   {cnt} systems; max |SDP - closed form| = {w_npa:.1e}; max |Born - closed form| = {w_born:.1e}")
    check("random systems n = 9..12 agree with T12", w_npa < 1e-6 and w_born < 1e-12)

    head("A4. Single-voice terms: the identity of T12 for no-signalling behaviours, and its failure with signalling")
    rng = np.random.default_rng(3)
    worst = 0.0
    for _ in range(300):
        n = int(rng.integers(3, 10))
        lab = rng.integers(0, 3, size=n)
        if not (lab > 0).any():
            continue
        C = tuple(int(d) for d in range(n) if lab[d] > 0); P = tuple(int(d) for d in range(n) if lab[d] == 2)
        Q = build_game(n, C, P)
        kappa, c0 = profile(n, C, P)
        mA, mB, E = rng.uniform(-.3, .3, n), rng.uniform(-.3, .3, n), rng.uniform(-.3, .3, (n, n))      # any such table is a valid no-signalling behaviour
        direct = sum(W[ia, ib] * (1 + a * mA[l] + b * mB[u] + a * b * E[l, u]) / 4 for (l, u, W) in Q for ia, a in enumerate((1, -1)) for ib, b in enumerate((1, -1))) / len(Q)
        formula = float(c0) + sum(float(kappa[(u - l) % n]) * E[l, u] for l in range(n) for u in range(n)) / len(Q)
        worst = max(worst, abs(direct - formula))
    print(f"   random no-signalling behaviours: max |P(win) - (c0 + sum kappa E / n|C|)| = {worst:.1e}")
    check("no term depends on one voice alone, for no-signalling behaviours", worst < 1e-12)
    Q7 = build_game(7, (0, 2, 4, 5), (0, 4))
    print(f"   a behaviour that signals (each voice sees both notes) wins {sum(W.max() for (_, _, W) in Q7) / len(Q7):.4f} > 7/8, so the hypothesis is needed")

    head("A5. All 797,138 systems on 3 to 12 degrees: counts, and every part of C12.1, C12.2 and the hypothesis of C12.3")
    for n in range(3, 10):
        assert np.array_equal(classify(n, True)[2], classify(n, False)[2])
    print("   (symmetry reduction used for speed agrees with direct enumeration for n = 3..9)")
    TOL = 1e-9
    fam, total, hyp_total = {}, 0, 0
    viol = dict(c121i=0, c121ii=0, c121iii=0, pe=0, pc=0, sign=0, c122i=0, c122ii=0, c122iii=0, c123=0, zero=0)
    for n in range(3, 13):
        L, k4, b4, q4, khat = classify(n, True)
        gap = q4 - b4
        adv = gap > TOL
        mx = khat.max(axis=1)
        Dm = khat >= mx[:, None] - TOL
        near = np.where(Dm, np.inf, mx[:, None] - khat).min()
        has0 = Dm[:, 0]
        hasH = Dm[:, n // 2] if n % 2 == 0 else np.zeros(len(L), bool)
        viol["c121i"] += int((has0 & adv).sum()); viol["c121ii"] += int((hasH & adv).sum())
        perf_neg = ((L == 2) & (k4 < 0)).any(axis=1); imp_pos = ((L == 1) & (k4 > 0)).any(axis=1)
        viol["c121iii"] += int((adv & ~(perf_neg & imp_pos)).sum())
        viol["pe"] += int((adv & ~(L == 2).any(axis=1)).sum()); viol["pc"] += int((adv & ~(L == 1).any(axis=1)).sum())
        viol["sign"] += int(((L == 2) & (k4 > 0)).sum() + ((L == 1) & (k4 < 0)).sum())
        zero = np.abs(k4).sum(axis=1) == 0
        viol["zero"] += int((zero & adv).sum())
        line = ""
        if n % 2 == 1:
            viol["c122i"] += int((adv != ~has0).sum())
        if n % 4 == 2:
            viol["c122ii"] += int((adv != ~(has0 | hasH)).sum())
        if n % 4 == 0:
            q = n // 4
            none4 = ~(Dm[:, 0] | Dm[:, q] | Dm[:, 2 * q] | Dm[:, 3 * q])
            qdom = Dm[:, q] & ~has0 & ~hasH
            if n % 8 == 4:
                viol["c122iii"] += int((none4 & ~adv).sum())
                line += f" | C12.2(iii) applies to {int(none4.sum())} systems"
            line += f" | n/4 dominant (0, n/2 not): {int((qdom & adv).sum())} with / {int((qdom & ~adv).sum())} without an advantage"
            if n % 8 == 0:
                line += f" | none of 0, n/4, n/2, 3n/4 dominant: {int((none4 & adv).sum())} with / {int((none4 & ~adv).sum())} without"
            kq = np.fft.fft(k4.astype(float), axis=1)[:, q]
            only_q = qdom & (Dm.sum(axis=1) == 2)
            on_axis = (np.abs(kq.real) < 1e-9) | (np.abs(kq.imag) < 1e-9)
            line += f" | D = {{n/4, 3n/4}}: advantage <=> kappa^(n/4) neither real nor imaginary fails in {int((only_q & (adv == on_axis)).sum())}"
        hyp = np.zeros(len(L), bool)
        for k in range(1, n):
            if k != (n - k) % n and n // math.gcd(n, 2 * k) >= 3:
                hyp |= Dm[:, k] & Dm[:, (n - k) % n] & (Dm.sum(axis=1) == 2)
        viol["c123"] += int((hyp & ~adv).sum()); hyp_total += int(hyp.sum())
        gains = gap / (4 * n * (L > 0).sum(axis=1))
        total += len(L)
        fam[n] = dict(L=L, k4=k4, adv=adv, Dm=Dm, gains=gains)
        pos = gains[adv]
        print(f"   n = {n:2d}: systems {len(L):6d}, with an advantage {int(adv.sum()):6d} ({100 * adv.mean():5.2f}%), largest gain {100 * gains.max():.3f} pts, smallest positive gain {100 * pos.min() if len(pos) else float('nan'):.4f} pts,"
              f" closest non-dominant |kappa^| to the maximum {near:.1e}{line}", flush=True)
    print(f"   systems in all: {total}; meeting the hypothesis of C12.3: {hyp_total}")
    print(f"   violations: {viol}")
    check("counts n = 3..12 are 6, 0, 105, 216, 1274, 2016, 12597, 28295, 119724, 257256 of 797,138",
          [int(fam[n]["adv"].sum()) for n in range(3, 13)] == [6, 0, 105, 216, 1274, 2016, 12597, 28295, 119724, 257256] and total == 797138)
    check("no counterexample to C12.1 (i)-(iii), C12.2 (i)-(iii), or to 'the hypothesis of C12.3 implies an advantage'", all(v == 0 for v in viol.values()))
    check("353,625 systems meet the hypothesis of C12.3", hyp_total == 353625)

    head("A6. What '1274 of 2186' counts; which circle the optimum uses; rank of the counterpoint system")
    F = fam[7]
    L, adv, Dm, gains = F["L"], F["adv"], F["Dm"], F["gains"]
    i_std = [i for i in range(len(L)) if tuple(L[i]) == (2, 0, 1, 0, 2, 1, 0)][0]

    def canon(lab, refl):
        cands = [tuple(int(x) for x in np.roll(lab, r)) for r in range(7)]
        if refl:
            cands += [tuple(int(x) for x in np.roll(lab[::-1], r)) for r in range(7)]
        return min(cands)
    class_counts = {}
    for refl, nm in ((False, "translation of the interval labels (a relabelling of the upper voice's notes)"), (True, "translation and inversion")):
        cls = {}
        for i in range(len(L)):
            cls.setdefault(canon(L[i], refl), []).append(i)
        assert all(np.ptp(gains[v]) < 1e-12 for v in cls.values())
        g = {k: gains[v[0]] for k, v in cls.items()}
        mine = g[canon(L[i_std], refl)]
        na = sum(x > 1e-12 for x in g.values())
        larger = sum(x > mine + 1e-12 for x in g.values()); tied = sum(abs(x - mine) < 1e-12 for x in g.values())
        class_counts[refl] = (len(cls), na, larger, tied)
        print(f"   distinct games under {nm}: {len(cls)}, with an advantage {na} ({100 * na / len(cls):.1f}%); a larger gain than the counterpoint system in {larger}, the same gain in {tied} (itself included)")
    for nm, mask in (("unison/octave consonant (0 in C)", L[:, 0] > 0), ("unison/octave perfect (0 in P)", L[:, 0] == 2),
                     ("unison/octave perfect and an imperfect consonance present", (L[:, 0] == 2) & (L == 1).any(axis=1))):
        print(f"   {nm}: {int(mask.sum())} systems, with an advantage {int((adv & mask).sum())} ({100 * (adv & mask).sum() / mask.sum():.1f}%)")
    split = {}
    for i in np.flatnonzero(adv):
        ks = tuple(k for k in range(1, 4) if Dm[i, k])
        split[ks] = split.get(ks, 0) + 1
    print(f"   dominant frequency among the 1274: k = 1,6 (scale order) {split.get((1,), 0)}; k = 2,5 (circle of fifths) {split.get((2,), 0)}; k = 3,4 (circle of thirds) {split.get((3,), 0)}; ties {sum(v for k, v in split.items() if len(k) > 1)}")
    n_larger = int((gains > gains[i_std] + 1e-12).sum())
    print(f"   counterpoint system: gain {100 * gains[i_std]:.4f} pts; among the 2186 labelled systems a strictly larger gain in {n_larger}; equal gain in {int((np.abs(gains - gains[i_std]) < 1e-12).sum())} (itself included)")
    check("seven degrees: 314 distinct games of which 182 have an advantage (112 larger, 4 tied); fifths order in 434 of 1274; 784 labelled systems larger",
          class_counts[False] == (314, 182, 112, 4) and split.get((2,), 0) == 434 and n_larger == 784)

    head("A7. Rule variants (E12 Part C), from the rule-built games")
    VARS = [(7, "counterpoint rules", (0, 2, 4, 5), (0, 4), "23/28", 0.8463), (7, "parallel fifths allowed (P = {0})", (0, 2, 4, 5), (0,), "13/14", 0.9642),
            (7, "parallel octaves allowed (P = {4})", (0, 2, 4, 5), (4,), "6/7", 0.8719), (7, "fourth consonant, imperfect", (0, 2, 3, 4, 5), (0, 4), "4/5", 0.8397),
            (7, "fourth consonant and perfect", (0, 2, 3, 4, 5), (0, 3, 4), "4/5", 0.8000), (7, "no octaves: thirds, fifths, sixths", (2, 4, 5), (4,), "5/7", 0.7787),
            (12, "12 pitch classes: counterpoint rules", (0, 3, 4, 7, 8, 9), (0, 7), "2/3", 0.6667), (12, "12: fourth also perfect", (0, 3, 4, 5, 7, 8, 9), (0, 5, 7), "5/7", 0.7143),
            (12, "12: only the octave perfect", (0, 3, 4, 7, 8, 9), (0,), "5/6", 0.8333)]
    ok = True
    for n, nm, C, P, cl_ref, q_ref in VARS:
        Q = build_game(n, C, P)
        m = classical_bestresponse(Q, n, n)
        cf, khat, _, _ = closed_form(n, C, P)
        D = [k for k in range(n) if abs(khat[k]) >= np.abs(khat).max() - 1e-9]
        print(f"   n = {n:2d} {nm:38s}: classical {str(Fraction(m, len(Q))):6s} entangled {cf:.4f} gain {100 * abs(cf - m / len(Q)):6.3f} pts; dominant k = {D}")
        ok &= str(Fraction(m, len(Q))) == cl_ref and abs(cf - q_ref) < 6e-5
    check("variants agree with the table in RESULTS.md", ok)
    return Q7


# ============================================================================================================
# B. Forced correlations and the circle of fifths
# ============================================================================================================
def section_B(Q7):
    head("B1. The optimal written plans of the diatonic game (C12.4)")
    n = 7
    m, nopt, tot = classical_allpairs(n, Q7)
    A = plans_matrix(n)
    opt = [(A[i], A[j]) for i, j in zip(*np.where(tot == m))]
    fifths = [(4 * mm) % 7 for mm in range(7)]
    names = "CDEFGAB"
    print(f"   degrees in order of measurement angle (frequency 2): {[names[d] for d in fifths]}")
    val, khat, kappa, c0 = closed_form(7, (0, 2, 4, 5), (0, 4))
    g = np.angle(khat[2])

    def is_arc(up):
        pos = sorted(fifths.index(d) for d in up)
        return any(all(((s + i) % 7) in pos for i in range(len(pos))) for s in range(7))
    cuts = {}
    for t0 in np.linspace(0, 2 * np.pi, 200001)[:-1]:
        ca = np.cos(4 * np.pi * np.arange(7) / 7 - t0); cb = np.cos(4 * np.pi * np.arange(7) / 7 - g - t0)
        if min(np.abs(ca).min(), np.abs(cb).min()) < 1e-9:
            continue
        cuts[(tuple(int(x) for x in (ca < 0)), tuple(int(x) for x in (cb < 0)))] = 1
    idx = {tuple(int(x) for x in A[i]): i for i in range(len(A))}
    wins_of_cuts = {}
    for (a, b) in cuts:
        wv = int(tot[idx[a], idx[b]])
        wins_of_cuts[wv] = wins_of_cuts.get(wv, 0) + 1
    opp = sum(int(np.all(b == 1 - a)) for a, b in opt)
    arcs = sum(int(is_arc([d for d in range(7) if a[d] == 0])) for a, b in opt)
    sizes = sorted(int((a == 0).sum()) for a, b in opt)
    are_cuts = sum(int((tuple(int(x) for x in a), tuple(int(x) for x in b)) in cuts) for a, b in opt)
    print(f"   optimal pairs {len(opt)}; upper voice opposite on every degree in {opp}; lower voice's 'up' set an arc of the circle of fifths in {arcs}; arc sizes {sizes}")
    print(f"   equal to a cut of the entangled strategy by one direction: {are_cuts}; all distinct cuts: {len(cuts)}, their win counts {wins_of_cuts}")
    check("14 optimal pairs, all opposite, all arcs of 3 or 4, all cuts", len(opt) == 14 and opp == 14 and arcs == 14 and are_cuts == 14 and set(sizes) == {3, 4})

    head("B2. Are the correlations forced (C12.3)?  Range of each Gram entry over near-optimal Gram matrices of 14 unit vectors")
    L7 = np.max(np.abs(khat)); kap = np.array([float(x) for x in kappa])
    forced_cross = [np.cos(4 * np.pi * d / 7 - g) for d in range(7)]
    forced_same = [np.cos(4 * np.pi * d / 7) for d in range(7)]
    print(f"   forced E(l, l+d), d = 0..6: {np.round(forced_cross, 6)}")
    ratios = []
    for short in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7):
        G = cp.Variable((14, 14), PSD=True)
        bias = sum(kap[(u - l) % 7] * G[l, 7 + u] for l in range(7) for u in range(7))
        cons = [cp.diag(G) == 1, bias >= 7 * L7 - 28 * short]
        dc = ds = 0.0
        failed = 0
        for d in range(7):           # by the cyclic symmetry (l, u) -> (l+1, u+1) the pairs (0, d) cover all 49
            for (i, j, target, same) in ((0, 7 + d, forced_cross[d], False), (0, d, forced_same[d], True)):
                if same and d == 0:
                    continue
                for sense in (cp.Minimize, cp.Maximize):
                    pr = cp.Problem(sense(G[i, j]), cons)
                    try:
                        pr.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=1000)
                        v = pr.value
                    except Exception:
                        try:
                            pr.solve(solver="SCS", eps=1e-9, max_iters=200000)
                            v = pr.value
                        except Exception:
                            v = None
                    if v is None or not np.isfinite(v):
                        failed += 1
                        continue
                    if same:
                        ds = max(ds, abs(v - target))
                    else:
                        dc = max(dc, abs(v - target))
        ratios.append(dc / np.sqrt(short))
        print(f"   value within {short:.0e} of the optimum: a voice-to-voice correlation strays at most {dc:.5f} = {dc / np.sqrt(short):.2f} sqrt(s); a same-voice inner product {ds:.5f}; failed solves {failed}   [{time.time() - T0:.0f} s]", flush=True)
    check("the range closes like the square root of the shortfall (ratio 14.2 to 14.3)", all(14.0 < r < 14.5 for r in ratios))
    print(f"   so a strategy 0.1 percentage points short of the optimum may have a correlation off by {ratios[0] * np.sqrt(1e-3):.2f}; the whole gain over written plans is {100 * (val - 23 / 28):.2f} points")

    head("B3. A less entangled pure two-qubit state falls short (C12.3, last sentence): best value found at fixed Schmidt angle s")
    const, mA, mB, M = xor_decomp(Q7, 7, 7)
    rng = np.random.default_rng(8)
    vals = []
    for s in (np.pi / 4, 0.75, 0.70, 0.60, 0.45, 0.30):
        best = -1
        for _ in range(30):
            a = rng.normal(size=(7, 3)); a /= np.linalg.norm(a, axis=1)[:, None]
            b = rng.normal(size=(7, 3)); b /= np.linalg.norm(b, axis=1)[:, None]
            T = np.diag([np.sin(2 * s), -np.sin(2 * s), 1.0]); r = np.array([0, 0, np.cos(2 * s)])
            last = -1
            for _ in range(3000):
                gA = mA[:, None] * r[None, :] + M @ (b @ T.T); a = gA / np.linalg.norm(gA, axis=1)[:, None]
                gB = mB[:, None] * r[None, :] + M.T @ (a @ T); b = gB / np.linalg.norm(gB, axis=1)[:, None]
                v = const + mA @ (a @ r) + mB @ (b @ r) + np.sum(M * ((a @ T) @ b.T))
                if v - last < 1e-15:
                    break
                last = v
            best = max(best, v)
        vals.append(best / 28)
        print(f"   s = {s:.4f} (Schmidt probabilities {np.cos(s) ** 2:.3f}/{np.sin(s) ** 2:.3f}): best value found {best / 28:.10f}")
    check("only the maximally entangled pair reaches 0.8463495234 in this search", abs(vals[0] - 0.8463495234) < 1e-9 and all(v < vals[0] - 1e-6 for v in vals[1:]))


# ============================================================================================================
# C. Upper bounds in exact arithmetic, from the reviewer's own relaxation
# ============================================================================================================
def _reduce(word):
    out = []
    for t in word:
        if out and out[-1] == t:
            out.pop()                     # A_x^2 = 1
        else:
            out.append(t)
    return tuple(out)


class NPA:
    """NPA relaxation for +-1 observables A_x, B_y with [A, B] = 0 and A^2 = B^2 = 1, monomials 1, A_x, B_y (, A_x B_y).
    The moment matrix is real: its entries are real parts of <w>. Besides the algebra, the only identification is
    Re<w> = Re<w^dagger> (both words reversed together), which holds for every quantum strategy."""

    def __init__(self, nx, ny, level="1+AB"):
        mons = [((), ())] + [((x,), ()) for x in range(nx)] + [((), (y,)) for y in range(ny)]
        if level == "1+AB":
            mons += [((x,), (y,)) for x in range(nx) for y in range(ny)]
        self.N = N = len(mons)
        self.keys, self.entry_key = {}, {}
        rows, cols, g0 = [], [], np.zeros(N * N)
        for i, m1 in enumerate(mons):
            for j, m2 in enumerate(mons):
                aw = _reduce(tuple(reversed(m1[0])) + m2[0]); bw = _reduce(tuple(reversed(m1[1])) + m2[1])
                k = min((aw, bw), (tuple(reversed(aw)), tuple(reversed(bw))))
                if k == ((), ()):
                    g0[i * N + j] = 1.0; self.entry_key[(i, j)] = None
                else:
                    idx = self.keys.setdefault(k, len(self.keys))
                    rows.append(i * N + j); cols.append(idx); self.entry_key[(i, j)] = idx
        self.K = len(self.keys)
        self.M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N * N, self.K)); self.g0 = g0

    def objective(self, Q):
        """V * P(win) = c.v + c0 with exact rational data."""
        c, c0 = [Fraction(0)] * self.K, Fraction(0)
        for (l, u, W) in Q:
            for ia, a in enumerate((1, -1)):
                for ib, b in enumerate((1, -1)):
                    if W[ia, ib]:
                        c0 += Fraction(1, 4)
                        c[self.keys[((l,), ())]] += Fraction(a, 4); c[self.keys[((), (u,))]] += Fraction(b, 4); c[self.keys[((l,), (u,))]] += Fraction(a * b, 4)
        return c, c0

    def solve(self, Q, tol=1e-10):
        """max c.v + c0 over moment matrices Gamma(v) >= 0. (|v_k| <= 1 is implied by the unit diagonal and is left out,
        so that the solver's dual matrix S satisfies c_k + <S, B_k> = 0 up to its residuals.)"""
        c, c0 = self.objective(Q)
        v = cp.Variable(self.K)
        con = cp.reshape(self.M @ v + self.g0, (self.N, self.N), order="C") >> 0
        prob = cp.Problem(cp.Maximize(np.array([float(x) for x in c]) @ v + float(c0)), [con])
        prob.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=2000)
        return prob.value, con.dual_value, prob.status, c, c0

    def project(self, S, c):
        """Least-norm change of S that makes c_k + <S, B_k> = 0 for every moment k in floating point (the classes of
        entries are disjoint, so the correction is spread evenly inside each class). What is left after rounding is
        charged in full by certified_bound."""
        S = (S + S.T) / 2
        cls = [[] for _ in range(self.K)]
        for (i, j), idx in self.entry_key.items():
            if idx is not None:
                cls[idx].append((i, j))
        S2 = S.copy()
        for k, ent in enumerate(cls):
            r = float(c[k]) + sum(S[i, j] for (i, j) in ent)
            for (i, j) in ent:
                S2[i, j] -= r / len(ent)
        return S2


def certified_bound(npa, S_float, c, c0, V, bits=44, rbits=60):
    """For ANY positive semidefinite S and every quantum strategy:  V*P(win) <= c0 + <S, G0> + sum_k |c_k + <S, B_k>|
    (PROOFS.md P10 with mu = 0; |v_k| <= 1 because each v_k is the real part of <psi| product of unitaries |psi>).
    S is the given matrix rounded to dyadic rationals plus a multiple of the identity. Positive definiteness is PROVED
    in integer arithmetic by a route different from the package's (Bareiss / Sylvester): with R the float eigenvector
    matrix converted exactly to dyadic rationals, T = R S R^T is strictly diagonally dominant with positive diagonal,
    hence T > 0, hence R is nonsingular and S > 0. Everything after the rounding is exact."""
    N = npa.N
    S = (S_float + S_float.T) / 2
    w, U = np.linalg.eigh(S)
    Sint = np.array([[int(round(S[i, j] * (1 << bits))) for j in range(N)] for i in range(N)], dtype=object)
    Sint = Sint + Sint.T                                                    # symmetric integers, scale 2^(bits+1)
    Rint = np.array([[int(round(U[k, i] * (1 << rbits))) for k in range(N)] for i in range(N)], dtype=object)
    T_, RR = Rint.dot(Sint).dot(Rint.T), Rint.dot(Rint.T)

    def dominant(T):
        return all(T[i, i] > sum(abs(T[i, j]) for j in range(N) if j != i) for i in range(N))
    d = max(int((-min(float(w.min()), 0.0)) * (1 << (bits + 1))), 0) + 16
    for _ in range(80):
        if dominant(T_ + d * RR):
            break
        d *= 2
    else:
        raise RuntimeError("no certificate")
    scale = Fraction(1, 1 << (bits + 1))
    r, sg0 = list(c), Fraction(0)
    for (i, j), idx in npa.entry_key.items():
        sij = (Sint[i, j] + (d if i == j else 0)) * scale
        if idx is None:
            sg0 += sij
        else:
            r[idx] += sij
    return (c0 + sg0 + sum(abs(x) for x in r)) / V, float(d * scale)


def bound_for(name, Q, nx, ny, level, quiet=False):
    npa = NPA(nx, ny, level)
    val, S, status, c, c0 = npa.solve(Q)
    best = None
    for sign in (1, -1):            # sign convention of the solver's dual; a wrong sign gives no certificate or a useless bound
        try:
            b, shift = certified_bound(npa, npa.project(sign * S, c), c, c0, len(Q))
            if best is None or b < best[0]:
                best = (b, shift)
        except RuntimeError:
            pass
    if not quiet:
        print(f"   {name:34s} level {level:5s} (matrix {npa.N}, {npa.K} moments): solver value {val / len(Q):.10f} [{status}]; "
              f"bound evaluated exactly = {float(best[0]):.12f}  (identity shift {best[1]:.1e})   [{time.time() - T0:.0f} s]", flush=True)
    return float(best[0])


# ============================================================================================================
# D. Games on actual pitches
# ============================================================================================================
CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}
SCALES = {"major": [0, 2, 4, 5, 7, 9, 11], "melodic minor": [0, 2, 3, 5, 7, 9, 11], "harmonic minor": [0, 2, 3, 5, 7, 8, 11], "harmonic major": [0, 2, 4, 5, 7, 8, 11]}
SIZES = {0: (0,), 2: (3, 4), 4: (7,), 5: (8, 9)}
ALL = [m for m in range(24, 120) if m % 12 in SCALES["major"]]          # the white keys, as MIDI numbers
LIM = {"none": None, "perfect twelfth": 19, "major tenth": 16}


def game_pc(scale, spelled=False, repeats=False):
    """Pitch-class circle, voices in different octaves, each voice one scale step up or down (or, with repeats, staying).
    Intervals judged in semitones; 'spelled' also requires the size in scale steps to fit."""
    n = len(scale)
    moves = (1, -1, 0) if repeats else (1, -1)

    def interval(l, u):
        s = (scale[u % n] - scale[l % n]) % 12
        if spelled and s not in SIZES.get((u - l) % n, ()):
            return 1
        return s
    Q = []
    for l in range(n):
        for u in range(n):
            d = interval(l, u)
            if d not in CONS:
                continue
            W = np.zeros((len(moves), len(moves)))
            for ia, sa in enumerate(moves):
                for ib, sb in enumerate(moves):
                    d2 = interval(l + sa, u + sb)
                    ok = d2 in CONS and not (sa == 0 and sb == 0)
                    if ok and d in PERF and d2 == d and sa != 0 and sb != 0:
                        ok = False                                   # no parallel perfect consonances
                    if ok and d2 in PERF and sa == sb and sa != 0:
                        ok = False                                   # no similar motion into a perfect consonance
                    W[ia, ib] = float(ok)
            Q.append((l, u, W))
    return Q


def game_ranged(Lp, Up, limit=None):
    """Real pitches (MIDI), C major, stepwise, hard range limits: a move must stay inside the voice's range.
    Valid vertical: lower strictly below upper, consonant modulo the octave, at most `limit` semitones apart."""
    def valid(pl, pu):
        return pl < pu and (pu - pl) % 12 in CONS and (limit is None or pu - pl <= limit)
    Q = []
    for i, pl in enumerate(Lp):
        for j, pu in enumerate(Up):
            if not valid(pl, pu):
                continue
            W = np.zeros((2, 2))
            for ia, sa in enumerate((1, -1)):
                for ib, sb in enumerate((1, -1)):
                    i2, j2 = i + sa, j + sb
                    if not (0 <= i2 < len(Lp) and 0 <= j2 < len(Up)):
                        continue
                    pl2, pu2 = Lp[i2], Up[j2]
                    ok = valid(pl2, pu2)
                    d, d2 = pu - pl, pu2 - pl2
                    if ok and sa == sb and d2 % 12 in PERF:
                        ok = False
                    if ok and d % 12 in PERF and d2 % 12 == d % 12:
                        ok = False
                    W[ia, ib] = float(ok)
            Q.append((i, j, W))
    return Q


def diatonic(lo, hi):
    return [p for p in range(lo, hi + 1) if p % 12 in SCALES["major"]]


def notes_from(lo, size):
    return ALL[ALL.index(lo): ALL.index(lo) + size]


def twin_of(size, lo, hi):
    """Inversion about D (p -> 124 - p) maps the white keys onto themselves and exchanges the two voices; with an octave
    shift it sends the placement (lower from lo, upper from hi) to another placement of the same search."""
    low, high = notes_from(lo, size), notes_from(hi, size)
    new_low = [124 - p for p in reversed(high)]; new_high = [124 - p for p in reversed(low)]
    k = 0
    while new_low[0] + 12 * k < 48:
        k += 1
    while new_low[0] + 12 * k > 59:
        k -= 1
    return new_low[0] + 12 * k, new_high[0] + 12 * k


def nosignalling_value(Q, nx, ny):
    """Linear program over no-signalling boxes with two answers: marginals and correlators for every pair of questions."""
    nv = nx + ny + nx * ny
    c = np.zeros(nv); const = 0.0
    for (l, u, W) in Q:
        for ia, a in enumerate((1, -1)):
            for ib, b in enumerate((1, -1)):
                if W[ia, ib]:
                    const += 0.25; c[l] += a / 4; c[nx + u] += b / 4; c[nx + ny + l * ny + u] += a * b / 4
    Aub = []
    for x in range(nx):
        for y in range(ny):
            for a in (1, -1):
                for b in (1, -1):
                    row = np.zeros(nv); row[x] = -a; row[nx + y] = -b; row[nx + ny + x * ny + y] = -a * b
                    Aub.append(row)
    r = linprog(-c, A_ub=np.array(Aub), b_ub=np.ones(len(Aub)), bounds=[(-1, 1)] * nv, method="highs")
    return const - r.fun            # in wins (x number of verticals)


def nosignalling_multi(Q, nx, ny, na):
    idx = lambda x, y, a, b: ((x * ny + y) * na + a) * na + b
    nv = nx * ny * na * na
    c = np.zeros(nv)
    for (l, u, W) in Q:
        for a in range(na):
            for b in range(na):
                if W[a, b]:
                    c[idx(l, u, a, b)] -= 1.0
    Aeq, beq = [], []
    for x in range(nx):
        for y in range(ny):
            row = np.zeros(nv); row[[idx(x, y, a, b) for a in range(na) for b in range(na)]] = 1; Aeq.append(row); beq.append(1.0)
    for x in range(nx):
        for a in range(na):
            for y in range(1, ny):
                row = np.zeros(nv)
                for b in range(na):
                    row[idx(x, y, a, b)] += 1; row[idx(x, 0, a, b)] -= 1
                Aeq.append(row); beq.append(0.0)
    for y in range(ny):
        for b in range(na):
            for x in range(1, nx):
                row = np.zeros(nv)
                for a in range(na):
                    row[idx(x, y, a, b)] += 1; row[idx(0, y, a, b)] -= 1
                Aeq.append(row); beq.append(0.0)
    return -linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(0, 1), method="highs").fun


def xor_decomp(Q, nx, ny):
    """V*P(win) = const + mA.<A> + mB.<B> + sum M <AB> for answers +-1 (index 0 = +1)."""
    const, mA, mB, M = 0.0, np.zeros(nx), np.zeros(ny), np.zeros((nx, ny))
    for (l, u, W) in Q:
        for ia, a in enumerate((1, -1)):
            for ib, b in enumerate((1, -1)):
                if W[ia, ib]:
                    const += 0.25; mA[l] += a / 4; mB[u] += b / 4; M[l, u] += a * b / 4
    return const, mA, mB, M


def seesaw(Q, nx, ny, d=2, restarts=20, iters=600, seed=0, tol=1e-12):
    """Reviewer's own search for an entangled strategy: a pure state in C^d x C^d and +-1 observables on C^d (complex
    Hermitian; a deterministic answer is the observable +1 or -1). Each step is exact: the best observable of one voice
    for one question given everything else, then the best state for the observables. The result is the Born-rule value
    of an explicit strategy, so it is a LOWER bound on the entangled value.
    Returns (best V*P(win), V*P(win) of the same observables on the maximally mixed state, Schmidt probabilities)."""
    const, mA, mB, M = xor_decomp(Q, nx, ny)
    rng = np.random.default_rng(seed)
    I = np.eye(d)

    def sign_op(G):
        w, U = np.linalg.eigh((G + G.conj().T) / 2)
        return (U * np.where(w >= 0, 1.0, -1.0)) @ U.conj().T
    best = (-1.0, None, None)
    for _ in range(restarts):
        A = [sign_op(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) for _ in range(nx)]
        B = [sign_op(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) for _ in range(ny)]
        psi = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); psi /= np.linalg.norm(psi)      # |psi> = sum psi_ij |i>|j>
        last = -1e9
        for _ in range(iters):
            for x in range(nx):          # <psi| A (x) B |psi> = tr(A psi B^T psi^dagger)
                A[x] = sign_op(psi @ (mA[x] * I + sum(M[x, y] * B[y] for y in range(ny) if M[x, y] != 0)).T @ psi.conj().T)
            for y in range(ny):
                B[y] = sign_op(psi.T @ (mB[y] * I + sum(M[x, y] * A[x] for x in range(nx) if M[x, y] != 0)).T @ psi.conj())
            Op = sum(mA[x] * np.kron(A[x], I) for x in range(nx)) + sum(mB[y] * np.kron(I, B[y]) for y in range(ny))
            for x in range(nx):
                for y in range(ny):
                    if M[x, y] != 0:
                        Op = Op + M[x, y] * np.kron(A[x], B[y])
            w, U = np.linalg.eigh((Op + Op.conj().T) / 2)
            v = float(w[-1]); psi = U[:, -1].reshape(d, d)
            if v - last < tol:
                break
            last = v
        if const + v > best[0]:
            tA = np.array([np.trace(a).real for a in A]) / d; tB = np.array([np.trace(b).real for b in B]) / d
            best = (const + v, const + mA @ tA + mB @ tB + tA @ M @ tB, np.sort(np.linalg.svd(psi, compute_uv=False) ** 2)[::-1])
    return best


def midi(name):
    m = re.fullmatch(r"([A-G]#?)(-?\d+)", name)
    return ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"].index(m.group(1)) + 12 * (int(m.group(2)) + 1)


def section_CD(args, Q7):
    head("D1. Exact C major (C11, T9), rebuilt from the rule text")
    QC = game_pc(SCALES["major"])
    cC = classical_bestresponse(QC, 7, 7)
    gen = {(l, u): W for (l, u, W) in Q7}; ex = {(l, u): W for (l, u, W) in QC}
    names = "CDEFGAB"
    print(f"   verticals {len(QC)}; best written plans win {cC}; no-signalling {nosignalling_value(QC, 7, 7):.4f} wins")
    print(f"   asked in the generic game only: {[(names[l], names[u]) for (l, u) in gen if (l, u) not in ex]}; verticals whose winning moves differ: "
          f"{[(names[l] + ' under ' + names[u], ex[(l, u)].tolist()) for (l, u) in ex if not np.array_equal(gen[(l, u)], ex[(l, u)])]} (rows: lower up/down; columns: upper up/down)")
    val, khat, _, _ = closed_form(7, (0, 2, 4, 5), (0, 4))
    phi = -np.angle(khat[2]); Lg = abs(khat[2])
    tA = [4 * np.pi * j / 7 for j in range(7)]; tB = [4 * np.pi * j / 7 + phi for j in range(7)]
    v9 = born_planar(QC, np.pi / 4, tA, tB)
    lossBF = (1 - np.cos(16 * np.pi / 7 + phi)) / 4; lossCE = (1 - np.cos(8 * np.pi / 7 + phi)) / 4
    print(f"   T9: the generic strategy scores {v9:.10f} on exact C major by the Born rule; by hand (35/2 + 7L - {lossBF:.6f} - {lossCE:.6f})/27 = {(17.5 + 7 * Lg - lossBF - lossCE) / 27:.10f}; 23/27 = {23 / 27:.10f}")
    vC, rC, schC = seesaw(QC, 7, 7, d=2, restarts=40, seed=1)
    print(f"   reviewer's own search, one qubit pair: {vC / 27:.10f} (Schmidt probabilities {np.round(schC, 4)})")
    check("exact C major: 27 verticals, classical 23/27, T9 value 0.8614175812, own search 0.8654815265", len(QC) == 27 and cC == 23 and abs(v9 - 0.8614175812) < 1e-9 and abs(vC / 27 - 0.8654815265) < 2e-9)
    r7, r9 = xor_decomp(Q7, 7, 7)[0], xor_decomp(QC, 7, 7)[0]        # wins of traceless observables on the maximally mixed state
    print(f"   visibility needed (white noise on the state): generic {(23 - r7) / (28 * val - r7):.4f}; C major, generic angles {(23 - r9) / (27 * v9 - r9):.4f}; C major, own best {(23 - rC) / (vC - rC):.4f}")

    head("D2. The ranged games (C14), rebuilt from the rule text")
    E3, C3, C4 = 52, 48, 60
    Lp, Up = notes_from(E3, 8), notes_from(C4, 8)
    QR = game_ranged(Lp, Up, 19)
    cR = classical_bestresponse(QR, 8, 8)
    nsR = nosignalling_value(QR, 8, 8)
    dead = [(Lp[l], Up[u]) for (l, u, W) in QR if W.sum() == 0]
    print(f"   E3-E4 under C4-C5, at most a twelfth: verticals {len(QR)}; best written plans win {cR}; no-signalling {nsR:.4f}; dead ends (MIDI) {dead}")
    vR, rR, schR = seesaw(QR, 8, 8, d=2, restarts=40, seed=1)
    print(f"   reviewer's own search, one qubit pair: {vR / len(QR):.10f} (x31 = {vR:.6f}; Schmidt probabilities {np.round(schR, 4)}); visibility needed {(cR - rR) / (vR - rR):.4f}")
    check("E3-E4 / C4-C5 under a twelfth: 31 verticals, classical 24/31, no-signalling 25/31, own search 0.7923569489", len(QR) == 31 and cR == 24 and abs(nsR - 25) < 1e-6 and abs(vR / 31 - 0.7923569489) < 2e-9)
    Ld = notes_from(C3, 8)
    print("   C3-C4 under C4-C5 (the placement declared in advance) for every largest distance from an octave to two octaves:")
    QD, first_adv = None, None
    for cap in list(range(12, 25)) + [None]:
        Q = game_ranged(Ld, Up, cap)
        c = classical_bestresponse(Q, 8, 8); ns = nosignalling_value(Q, 8, 8)
        extra = ""
        if ns > c + 1e-7:
            v, _, _ = seesaw(Q, 8, 8, d=2, restarts=12, seed=2)
            extra = f"; own search {v:.6f} wins"
            if v > c + 1e-6 * len(Q) and first_adv is None:
                first_adv = cap
        print(f"      limit {str(cap):>4s} semitones: verticals {len(Q):2d}, classical {c:2d}, no-signalling {ns:.4f}{extra}")
        if cap is None:
            QD = Q
            check("C3-C4 / C4-C5 without a limit: 35 verticals, classical 26/35", len(Q) == 35 and c == 26)
        if cap == 19:
            check("C3-C4 / C4-C5 under a twelfth: classical value equals the no-signalling value (24/31)", len(Q) == 31 and c == 24 and abs(ns - 24) < 1e-6)
    check("C3-C4 / C4-C5: an advantage appears first at a limit of 21 semitones (a major thirteenth), not at 20", first_adv == 21)

    head("C. Upper bounds from the reviewer's own relaxation, evaluated in exact rational arithmetic (P10)")
    b_gen = bound_for("generic diatonic", Q7, 7, 7, "1")
    b_C = bound_for("exact C major", QC, 7, 7, "1+AB")
    b_R = bound_for("E3-E4 under C4-C5, twelfth", QR, 8, 8, "1+AB")
    b_D = bound_for("C3-C4 under C4-C5, no limit", QD, 8, 8, "1+AB")
    print(f"   own bound minus best strategy: generic {b_gen - val:.1e}; C major {b_C - vC / 27:.1e}; E3-E4 {b_R - vR / 31:.1e}")
    check("generic: own bound within 1e-9 of the closed form 0.8463495234", 0 <= b_gen - val < 1e-9)
    check("exact C major: own bound between the strategy 0.8654815265 and the package's bound 0.8654815970", 0.8654815264 <= b_C <= 0.8654815970)
    check("E3-E4 / C4-C5: own bound between the strategy 0.7923569489 and the package's bound 0.7923570355", 0.7923569489 <= b_R <= 0.7923570355)
    check("C3-C4 / C4-C5, no limit: own bound between the strategy 0.7462241097 and the package's bound 0.7462244389", 0.7462241096 <= b_D <= 0.7462244389)

    if args.pkg:
        head("D3. The package's stored strategies, scored by the Born rule on the reviewer's games")
        S = json.load(open(os.path.join(args.pkg, "results", "e10_best_under_twelfth_strategy.json")))
        cm = lambda pairs: np.array([[complex(z[0], z[1]) for z in row] for row in pairs])
        psi = cm(S["psi"]).reshape(-1)
        E = {midi(x): {midi(y): cm(op) for y, op in d.items()} for x, d in S["lower_voice"].items()}
        F = {midi(x): {midi(y): cm(op) for y, op in d.items()} for x, d in S["upper_voice"].items()}
        ops = [m for d in list(E.values()) + list(F.values()) for m in d.values()]
        print(f"   file check: | |psi|^2 - 1 | = {abs(np.vdot(psi, psi).real - 1):.1e}; POVM sums off the identity by {max(np.abs(sum(d.values()) - np.eye(2)).max() for d in list(E.values()) + list(F.values())):.1e}; "
              f"smallest eigenvalue of an element {min(np.linalg.eigvalsh((m + m.conj().T) / 2).min() for m in ops):.1e}; Schmidt probabilities {np.round(np.linalg.svd(cm(S['psi']), compute_uv=False) ** 2, 4)}")
        tot = totmix = 0.0
        rho_mix = np.eye(4) / 4
        for (i, j, W) in QR:
            for ia, sa in enumerate((1, -1)):
                for ib, sb in enumerate((1, -1)):
                    if W[ia, ib] and Lp[i + sa] in E[Lp[i]] and Up[j + sb] in F[Up[j]]:
                        op = np.kron(E[Lp[i]][Lp[i + sa]], F[Up[j]][Up[j + sb]])
                        tot += np.vdot(psi, op @ psi).real; totmix += np.trace(op @ rho_mix).real
        print(f"   E3-E4 / C4-C5 strategy file: {tot / 31:.10f} (x31 = {tot:.6f}); classical {24 / 31:.10f}; visibility needed {(24 - totmix) / (tot - totmix):.4f}")
        check("stored ranged strategy scores 0.7923569489 on the reviewer's game, below the reviewer's bound", abs(tot / 31 - 0.7923569489) < 2e-10 and tot / 31 <= b_R)
        CS = json.load(open(os.path.join(args.pkg, "qharmony", "data", "cmajor_planar_strategy.json")))
        vS = born_planar(QC, CS["state_angle"], CS["angles_A"], CS["angles_B"])
        print(f"   C major planar strategy file: {vS:.10f} (Schmidt probabilities {np.cos(CS['state_angle']) ** 2:.4f}/{np.sin(CS['state_angle']) ** 2:.4f}); visibility needed {(23 - r9) / (27 * vS - r9):.4f}")
        check("stored C major strategy scores 0.8654815265, below the reviewer's bound", abs(vS - 0.8654815265) < 2e-10 and vS <= b_C)

        head("D4. The 630-game search table (E10): verticals, classical and no-signalling values recomputed; nesting; mirror images")
        rows = list(csv.DictReader(open(os.path.join(args.pkg, "results", "e10_placement_search.csv"))))
        mism = 0
        table, games = {}, {}
        for r in rows:
            size, lo, hi = int(r["notes per voice"]), int(r["lower from (MIDI)"]), int(r["upper from (MIDI)"])
            Q = game_ranged(notes_from(lo, size), notes_from(hi, size), LIM[r["limit"]])
            c = classical_bestresponse(Q, size, size)
            ns = nosignalling_value(Q, size, size) if c < len(Q) else float(len(Q))
            bad = len(Q) != int(r["verticals"]) or abs(c - float(r["classical wins"])) > 1e-9 or (r["no-signalling wins"] not in ("", "nan") and abs(ns - float(r["no-signalling wins"])) > 1e-5)
            mism += bad
            table[(size, lo, hi, r["limit"])] = r; games[(size, lo, hi, r["limit"])] = (Q, c)
        print(f"   rows {len(rows)}; mismatches in verticals / classical wins / no-signalling wins: {mism}")
        check("all 630 rows agree with the reviewer's recomputation", len(rows) == 630 and mism == 0)
        tally = defaultdict(int)
        for r in rows:
            tally[(r["limit"], r["advantage"])] += 1
        print(f"   verdicts in the table: {dict(sorted(tally.items()))}")
        by = {}
        for r in rows:
            by.setdefault((r["notes per voice"], r["lower voice"], r["upper voice"]), {})[r["limit"]] = r["advantage"]
        y12 = [k for k, v in by.items() if v["perfect twelfth"] == "yes"]; y10 = [k for k, v in by.items() if v["major tenth"] == "yes"]
        print(f"   of the {len(y12)} placements with an advantage under a twelfth, {sum(by[k]['none'] == 'yes' for k in y12)} also have one without a limit and {sum(by[k]['none'] == 'no' for k in y12)} do not;"
              f" of the {len(y10)} under a tenth, {sum(by[k]['none'] == 'yes' for k in y10)} also have one without a limit")
        check("12 positives under a twelfth, of which only 5 are also positive without a limit", len(y12) == 12 and sum(by[k]["none"] == "yes" for k in y12) == 5)
        cb = [r for r in rows if r["decided by"].startswith("exactly checked")]
        print(f"   'no' decided by a certified bound within 1e-6 of the classical value: {len(cb)} rows; largest (bound - classical)/verticals = {max((float(r['certified upper bound x verticals']) - float(r['classical wins'])) / int(r['verticals']) for r in cb):.2e}")
        pos = [r for r in rows if r["advantage"] == "yes"]
        print(f"   positives {len(pos)}; with a gain below 0.01 percentage points: {sum(float(r['gain (percentage points)']) < 0.01 for r in pos)}; undecided {sum(r['advantage'] == 'undecided' for r in rows)}")
        # mirror images: the same game under another name
        bad_iso, self_twin, diffs = 0, 0, []
        for key, r in table.items():
            size, lo, hi, lim = key
            tkey = (size,) + twin_of(size, lo, hi) + (lim,)
            assert tkey in table
            self_twin += tkey == key
            Qa = {(i, j): W for (i, j, W) in games[key][0]}; Qb = {(i, j): W for (i, j, W) in games[tkey][0]}
            ok = len(Qa) == len(Qb)
            for (ip, jp), Wt in Qb.items():           # new lower note i' is the old upper note size-1-i', and up <-> down
                W = Qa.get((size - 1 - jp, size - 1 - ip))
                ok = ok and W is not None and all(Wt[a, b] == W[1 - b, 1 - a] for a in (0, 1) for b in (0, 1))
            bad_iso += not ok
            if r["advantage"] != table[tkey]["advantage"]:
                diffs.append(f"{lim}: {r['lower voice']}/{r['upper voice']} '{r['advantage']}' ({r['entangled strategy x verticals']} against {r['classical wins']})")
        print(f"   mirror image (inversion about D, voices exchanged): in the table for all {len(table)} rows; own mirror image {self_twin} rows; win tables not identical under the relabelling: {bad_iso}")
        print(f"   rows whose verdict differs from that of their mirror image, which is the same game: {len(diffs)}")
        for dline in diffs:
            print(f"      {dline}")
        check("every placement and its mirror image are the same game (0 mismatching win tables)", bad_iso == 0)
        check("the table gives 'yes' to one and 'undecided' to the other in exactly 2 mirror pairs", len(diffs) == 4)
        for lim in LIM:
            cls = {}
            for key in table:
                if key[3] == lim:
                    tkey = (key[0],) + twin_of(key[0], key[1], key[2]) + (lim,)
                    cls.setdefault(min(key, tkey), set()).update([key, tkey])
            t_cls, t_rows = defaultdict(int), defaultdict(int)
            for rep, members in cls.items():
                vs = {table[m_]["advantage"] for m_ in members}
                v = "yes" if "yes" in vs else ("undecided" if "undecided" in vs else "no")
                t_cls[v] += 1; t_rows[v] += len(members)
            print(f"   {lim:16s}: distinct games {len(cls)}: {dict(t_cls)}; placements once mirror images share a verdict: {dict(t_rows)}")

        head("D5. Reviewer's own strategy search on the 53 positives and 4 undecided games of the table (local dimension 2, then 3, then 4)")
        found_dim, done = defaultdict(int), {}
        n_yes = 0
        for key, r in table.items():
            if r["advantage"] not in ("yes", "undecided"):
                continue
            Q, c = games[key]
            rep = min(key, (key[0],) + twin_of(key[0], key[1], key[2]) + (key[3],))
            if rep not in done:
                res = None
                for d in (2, 3, 4):
                    v, _, sch = seesaw(Q, key[0], key[0], d=d, restarts=30 if d == 2 else 16, seed=11)
                    if v > c + 1e-6 * len(Q):
                        res = (d, v)
                        break
                done[rep] = res if res else (None, v)
            d, v = done[rep]
            pk = float(r["entangled strategy x verticals"])
            if r["advantage"] == "yes":
                n_yes += d is not None
                found_dim[d] += 1
                assert d is None or abs(v - pk) < 2e-5, (key, v, pk)
            else:
                print(f"      undecided in the table: {r['limit']:16s} {r['lower voice']:6s} {r['upper voice']:6s} V = {len(Q)} classical {c} package's best {pk:.6f}; own search: "
                      + (f"{v:.6f} wins with local dimension {d}, an advantage" if d else f"nothing above the classical value up to dimension 4 (best {v:.6f})"))
        print(f"   positives of the table reproduced by the reviewer's search: {n_yes} of {len(pos)}; smallest local dimension that worked: {dict(found_dim)}")
        check("the reviewer's search reproduces the positives of the table (all 53 in the reviewer's run, 51 of them with one qubit pair; the check asks for 51)", n_yes >= 51 and found_dim[2] >= 49)

        if args.bounds:
            head("D6 (--bounds). The 16 'no' verdicts that rest on a certified bound: reviewer's own bound for each distinct game")
            done, okb = {}, True
            for r in cb:
                key = (int(r["notes per voice"]), int(r["lower from (MIDI)"]), int(r["upper from (MIDI)"]), r["limit"])
                rep = min(key, (key[0],) + twin_of(key[0], key[1], key[2]) + (key[3],))
                Q, c = games[key]
                if rep not in done:
                    done[rep] = bound_for("", games[rep][0], key[0], key[0], "1+AB", quiet=True)
                b = done[rep]
                okb &= b <= c / len(Q) + 1e-6
                print(f"      {r['limit']:16s} {r['lower voice']:6s} {r['upper voice']:6s} V = {len(Q)} classical {c / len(Q):.10f}; package's bound exceeds it by {float(r['certified upper bound x verticals']) / len(Q) - c / len(Q):+.2e}; own bound by {b - c / len(Q):+.2e}   [{time.time() - T0:.0f} s]", flush=True)
            check("own bound within 1e-6 of the classical value in all 16 rows", okb)
    return QC, QR


# ============================================================================================================
# E. Statistics
# ============================================================================================================
def cp_lower(k, n, alpha=0.025):
    return 0.0 if k <= 0 else float(betaincinv(k, n - k + 1, alpha))


def cp_upper(k, n, alpha=0.025):
    return 1.0 if k >= n else float(betaincinv(k + 1, n - k, 1 - alpha))


def h2(e):
    return 0.0 if e <= 0 or e >= 1 else float(-e * np.log2(e) - (1 - e) * np.log2(1 - e))


def fano(e, m, d):
    """f(e) = h(e) + (1 - e) log m + e log(d - m), evaluated at min(e, 1 - m/d)  (PROOFS.md P6')."""
    if m >= d:
        return float(np.log2(d))
    e = min(max(e, 0.0), 1 - m / d)
    return h2(e) + (1 - e) * np.log2(m) + (e * np.log2(d - m) if e > 0 else 0.0)


def section_E(Q7):
    head("E1. P11: the pooled Clopper-Pearson limit when circuits have different success rates (exact convolution)")
    for (k, n) in ((23, 28), (95000, 114688)):
        L_, U_ = cp_lower(k, n), cp_upper(k, n)
        print(f"   definition check k = {k}, n = {n}: lower {L_:.8f} with P(Bin(n, lower) >= k) = {sps.binom.sf(k - 1, n, L_):.6f}; upper {U_:.8f} with P(Bin(n, upper) <= k) = {sps.binom.cdf(k, n, U_):.6f}")

    def false_claim(rates, shots, alpha=0.025):
        """P(pooled lower limit > true mean success rate) for independent shots, `shots` per question; same for the upper limit."""
        n = shots * len(rates); mean = float(np.mean(rates))
        dist = np.ones(1)
        for p in rates:
            dist = np.convolve(dist, sps.binom.pmf(np.arange(shots + 1), shots, p))
        sf = sps.binom.sf(np.arange(n + 1) - 1, n, mean)                 # P(Bin(n, mean) >= k)
        kstar = int(np.argmax(sf < alpha)) if (sf < alpha).any() else n + 1
        assert kstar > n or cp_lower(kstar, n, alpha) > mean - 1e-12
        assert kstar == 0 or cp_lower(kstar - 1, n, alpha) <= mean + 1e-12
        cdf = sps.binom.cdf(np.arange(n + 1), n, mean)
        ks = np.where(cdf < alpha)[0]
        return float(dist[kstar:].sum()), (float(dist[: ks.max() + 1].sum()) if len(ks) else 0.0)
    rng = np.random.default_rng(11)
    _, khat, _, _ = closed_form(7, (0, 2, 4, 5), (0, 4)); phi = -np.angle(khat[2])
    rates_T7 = [sum(W[ia, ib] * (1 + a * b * np.cos(4 * np.pi * (u - l) / 7 + phi)) / 4 for ia, a in enumerate((1, -1)) for ib, b in enumerate((1, -1))) for (l, u, W) in Q7]
    m, _, tot = classical_allpairs(7, Q7)
    A = plans_matrix(7)
    optimal = [(A[i], A[j]) for i, j in zip(*np.where(tot == m))]
    rates_mix = [float(np.mean([W[pa[l], pb[u]] for pa, pb in optimal])) for (l, u, W) in Q7]      # shared randomness over the 14 optimal plans: a classical model exactly at the bound
    cases = {"all equal to 23/28 (the binomial itself)": [23 / 28] * 28, "one optimal written plan (23 ones, 5 zeros)": [1.0] * 23 + [0.0] * 5,
             "classical: uniform mixture of the 14 optimal plans": rates_mix, "optimal entangled strategy of T7": rates_T7,
             "0.5 / 1.0 mixture averaging 23/28": [1.0] * 18 + [0.5] * 10, "half at 0.65, half at 0.99": [0.65] * 14 + [0.99] * 14,
             "one question near 0, the rest near 1": [0.999] * 27 + [0.001], "27 at 1.0 and one at 0.9": [1.0] * 27 + [0.9],
             "random uniform(0.5, 1)": list(rng.uniform(0.5, 1, 28)), "random beta(0.3, 0.3)": list(rng.beta(0.3, 0.3, 28)), "all at 0.01": [0.01] * 28}
    worst_lo = worst_hi = 0.0
    for shots in (1, 5, 40, 1024, 4096):
        for name, rates in cases.items():
            lo, hi = false_claim(rates, shots)
            worst_lo, worst_hi = max(worst_lo, lo), max(worst_hi, hi)
            if shots == 4096:
                print(f"   4096 shots per question | {name:52s} mean {np.mean(rates):.4f} | P(lower limit > mean) = {lo:.5f} | P(upper limit < mean) = {hi:.5f}")
    worst_small = 0.0
    for _ in range(3000):
        V = int(rng.integers(2, 13)); shots = int(rng.integers(1, 9)); kind = rng.integers(0, 3)
        rates = rng.uniform(0, 1, V) if kind == 0 else (rng.beta(0.2, 0.2, V) if kind == 1 else rng.choice([0.0, 1.0, rng.uniform()], V))
        worst_small = max(worst_small, false_claim(list(rates), shots)[0])
    print(f"   largest probability over the named cases and five shot counts: lower {worst_lo:.5f}, upper {worst_hi:.5f}; over 3000 random small cases: {worst_small:.5f}")
    check("the pooled limit errs with probability at most 2.5% in every case tried above", worst_lo <= 0.025 + 1e-12 and worst_hi <= 0.025 + 1e-12 and worst_small <= 0.025 + 1e-12)
    het, hom = false_claim([0.0251, 0.0], 1)[0], false_claim([0.01255, 0.01255], 1)[0]
    het28 = false_claim([0.0253] + [0.0] * 27, 1)[0]
    print(f"   the corner that the proof of P11 excludes and its statement does not: 2 questions, 1 shot each, rates 0.0251 and 0: P(limit > mean) = {het:.5f}"
          f" (equal rates: {hom:.5f}); 28 questions, 1 shot each, one rate 0.0253: {het28:.5f}")
    check("without the proof's condition the statement of P11 fails (2.51% > 2.5%)", het > 0.025 and hom < 0.025 and het28 > 0.025)
    wgrid = np.concatenate([np.linspace(1e-6, 0.2, 4000), np.linspace(0.2, 1 - 1e-6, 1200)])
    bad_in = bad_out = 0
    for n in range(1, 401):
        cond = sps.binom.sf(np.ceil(n * wgrid - 1e-12) - 1, n, wgrid) >= 0.025          # the proof's condition: c* >= n w + 1
        corner = (1 - wgrid) ** n > 0.975                                                  # even one win has probability below 2.5%
        bad_in += int((~cond & corner).sum()); bad_out += int((~cond & ~corner).sum())
    print(f"   grid n = 1..400, 5200 rates: the proof's condition fails at {bad_in} points where one win in the whole run has probability below 2.5%, and at {bad_out} points elsewhere")
    check("the proof's condition holds whenever one win in the whole run is not rarer than 2.5%", bad_out == 0 and bad_in > 0)

    head("E2. P6': the set-membership (Fano-type) bound and the certificate on separable states")
    rng = np.random.default_rng(5)

    def cond_entropy(P):
        col = P.sum(axis=0); nz = P > 0
        return float(-(P[nz] * np.log2((P / np.where(col > 0, col, 1)[None, :])[nz])).sum())
    viol, slack = 0, 1e9
    for _ in range(20000):
        d = int(rng.integers(2, 13)); m = int(rng.integers(1, d + 1))
        P = rng.random((d, d)) ** rng.uniform(1, 6); P /= P.sum()
        inside = sum(P[rng.choice(d, size=m, replace=False), b].sum() for b in range(d))
        gap = fano(1 - inside, m, d) - cond_entropy(P)
        viol += gap < -1e-12; slack = min(slack, gap)
    print(f"   bound below the true H(A|B) in {viol} of 20000 random joint distributions with arbitrary prediction sets (smallest slack {slack:.1e})")
    mono = all(np.all(np.diff([fano(e, m, d) for e in np.linspace(0, 1, 2001)]) >= -1e-12) and abs(fano(1.0, m, d) - np.log2(d)) < 1e-12 for (m, d) in ((1, 4), (2, 4), (3, 8), (6, 12), (1, 12), (11, 12)))
    check("f(min(e, 1 - m/d)) is never below H(A|B), is non-decreasing and ends at log d", viol == 0 and mono)
    fired_total = 0
    for (d, m, label, e_note, e_four) in ((4, 1, "note-correlated classical pair (W = log d exactly)", 0.0, 0.75), (4, 1, "Fourier-correlated classical pair (W = log d exactly)", 0.75, 0.0),
                                          (8, 1, "note-correlated classical pair, d = 8", 0.0, 7 / 8), (12, 6, "product state: A on one note, B uniform", 0.5, 11 / 12)):
        for shots in (64, 4096):
            en = rng.binomial(shots, e_note, size=20000); ef = rng.binomial(shots, e_four, size=20000)
            fired = sum(fano(cp_upper(int(a), shots), m, d) + fano(cp_upper(int(b), shots), 1, d) < np.log2(d) for a, b in zip(en, ef))
            fired_total += fired
            print(f"   d = {d:2d}, m = {m}, {label:54s} {shots:5d} shots per basis: certified in {fired} of 20000 experiments")
    check("separable states at the bound are certified in at most 5% of experiments (here: never)", fired_total == 0)


# ============================================================================================================
# F. Long passages (P8) and interval spelling (E11)
# ============================================================================================================
def section_F():
    head("F1. P8: bulk bound on the growth of the entanglement between the two lines")
    MEL = {0, 1, 2, 3, 4, 5, 7}

    def graph(notes):
        V = [(l, u) for l in notes for u in notes if l < u and (u - l) % 12 in CONS]

        def ok(a, b):
            (l1, u1), (l2, u2) = a, b; dl, du = l2 - l1, u2 - u1
            if abs(dl) not in MEL or abs(du) not in MEL or (dl == 0 and du == 0):
                return False
            i1, i2 = (u1 - l1) % 12, (u2 - l2) % 12
            if i1 in PERF and i2 == i1 and dl != 0 and du != 0:
                return False
            if i2 in PERF and np.sign(dl) == np.sign(du) and dl != 0:
                return False
            return True
        return V, np.array([[1.0 if ok(a, b) else 0.0 for b in V] for a in V])
    res = []
    for name, (lo, hi) in (("compact: both voices C4-C5", (60, 72)), ("wide: both voices C3-C5", (48, 72))):
        notes = diatonic(lo, hi); V, T = graph(notes)
        w, vr = np.linalg.eig(T); k = int(np.argmax(w.real)); lam = w[k].real; r = np.abs(vr[:, k].real)
        wl, vl = np.linalg.eig(T.T); lv = np.abs(vl[:, int(np.argmax(wl.real))].real)
        pi = lv * r / (lv @ r); Pm = T * r[None, :] / (lam * r[:, None])
        H = lambda p: float(-(p[p > 1e-15] * np.log2(p[p > 1e-15])).sum())
        rate = 0.0
        for i in range(len(V)):
            J = np.zeros((len(notes), len(notes)))
            for j in np.flatnonzero(Pm[i]):
                J[notes.index(V[j][0]), notes.index(V[j][1])] = Pm[i, j]
            rate += pi[i] * (H(J.sum(axis=1)) + H(J.sum(axis=0)) - H(J.ravel()))
        prim = bool((np.linalg.matrix_power(T, 2 * len(V)) > 0).all())
        res.append(rate)
        print(f"   {name}: {len(V)} verticals, {int(T.sum())} transitions, growth rate {lam:.3f}, primitive {prim}; bulk bound {rate:.7f} bits per step; upper bound log2 K = {np.log2(len(notes)):.4f}")
    check("bulk bounds 1.2196449 and 1.2269041 bits per step", abs(res[0] - 1.2196449) < 5e-8 and abs(res[1] - 1.2269041) < 5e-8)

    head("F2. E11: interval spelling on the four seven-note scales (verticals, classical wins, no-signalling wins)")
    ok = True
    expect = {"major": [(27, 23, 24), (27, 23, 24)], "melodic minor": [(27, 26, 26), (25, 23, 23)], "harmonic minor": [(29, 26, 26), (25, 23, 23)], "harmonic major": [(29, 26, 26), (25, 23, 23)]}
    for nm, sc in SCALES.items():
        out = []
        for spelled in (False, True):
            Q = game_pc(sc, spelled, False)
            out.append((len(Q), classical_bestresponse(Q, 7, 7), int(round(nosignalling_value(Q, 7, 7)))))
        Qr = game_pc(sc, True, True)
        rep = (len(Qr), classical_bestresponse(Qr, 7, 7, 3), round(nosignalling_multi(Qr, 7, 7, 3), 4))
        print(f"   {nm:15s}: by semitones {out[0]}; spelled {out[1]}; spelled, repeats allowed {rep}")
        ok &= out == expect[nm]
    check("spelling removes nothing from C major and leaves the other three scales at classical = no-signalling", ok)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pkg", default=None, help="folder of the package (qsound-paper); only three result files are read from it")
    ap.add_argument("--bounds", action="store_true", help="with --pkg: also compute the reviewer's own upper bound for the 16 'no' verdicts that rest on a bound")
    args = ap.parse_args()
    print(f"numpy {np.__version__}, cvxpy {cp.__version__}")
    Q7 = section_A(args)
    section_B(Q7)
    section_CD(args, Q7)
    section_E(Q7)
    section_F()
    head("Summary")
    print(f"   checks failed: {len(FAILS)}" + ("" if not FAILS else "\n      " + "\n      ".join(FAILS)))
    print(f"   total time {time.time() - T0:.0f} s")


if __name__ == "__main__":
    main()
