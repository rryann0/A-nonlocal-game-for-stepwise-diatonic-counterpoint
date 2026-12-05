"""s01. The generic game, the family formula on small systems, the odd cycle game inside (C12.5),
the cuts of the circle of fifths, Table 2 and the census on seven degrees.

Third review; written from the draft's text. Nothing is imported from the package under review.
Run:  python -I s01_generic_and_odd_cycle.py
"""
import cmath
import itertools
import math
import pathlib
import sys
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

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
section("1. Lemma 1 and the cancellation of Theorem 1, every system on 3 to 8 degrees")
systems = bad_lemma = bad_cancel = 0
for n in range(3, 9):
    for labels in itertools.product((0, 1, 2), repeat=n):
        C = {d for d in range(n) if labels[d]}
        P = {d for d in range(n) if labels[d] == 2}
        if not C:
            continue
        systems += 1
        kap, c0 = rc.profile(n, C, P)
        tot = 0
        for d in C:
            s = 0 if d in P else 1
            i = 1 if (d - 2) % n in C else 0
            o = 1 if (d + 2) % n in C else 0
            tot += i - o
            for a in (1, -1):
                for b in (1, -1):
                    ind = F(s, 2) + F(i + o, 4) + kap[d] * a * b + F(i - o, 4) * (a - b)
                    bad_lemma += ind != (1 if rc.move_wins(n, C, P, d, a, b) else 0)
        bad_cancel += tot != 0
check(systems == sum(3 ** m - 1 for m in range(3, 9)) and bad_lemma == 0, f"Lemma 1: indicator = rules R1-R3 in all {systems} systems (n = 3..8)")
check(bad_cancel == 0, "sum over d in C of (i_d - o_d) = 0 in all of them")

# Theorem 1 on behaviours that are NOT written plans: random no-signalling boxes, extreme ones, random quantum strategies
worst = 0.0
for trial in range(400):
    n = int(rng.integers(3, 10))
    labels = rng.integers(0, 3, n)
    C = {d for d in range(n) if labels[d]}
    P = {d for d in range(n) if labels[d] == 2}
    if not C:
        continue
    g = rc.cyclic_game(n, C, P)
    kap, c0 = rc.profile(n, C, P)
    if trial % 4 == 3:
        psi, EA, EB = rc.random_quantum_strategy(n, n, int(rng.integers(2, 4)), rng)
        p = rc.born(psi, EA, EB)
        m, mp_, E = rc.box_from_probabilities(p, n, n)
    else:
        m, mp_, E = rc.random_ns_box(n, n, rng, extreme=(trial % 4 == 2))
        p = rc.box_probabilities(m, mp_, E)
    direct = g.win_probability(p) / g.V
    formula = float(c0) + sum(float(kap[d]) * E[l, (l + d) % n] for l in range(n) for d in C) / (n * len(C))
    worst = max(worst, abs(direct - formula))
check(worst < 1e-12, f"Theorem 1, displayed formula, on 400 random systems with random no-signalling and quantum behaviours (largest error {worst:.1e})")
# and the hypothesis is needed: a signalling behaviour wins every vertical of the diatonic game
g7 = rc.cyclic_game(7, {0, 2, 4, 5}, {0, 4})
sig = {(l, u): {(a, b): 0.0 for a in (1, -1) for b in (1, -1)} for (l, u) in g7.verticals}
for (l, u) in g7.verticals:
    sig[(l, u)][(-1, 1) if (u - l) % 7 == 5 else (1, -1)] = 1.0
check(abs(g7.win_probability(sig) - 28) < 1e-12, "a signalling behaviour wins 28 of 28 (so 'without signalling' is needed; the no-signalling value is 7/8)")

# ------------------------------------------------------------------------------------------------------------
section("2. The diatonic game (Corollary 1)")
n, C, P = 7, {0, 2, 4, 5}, {0, 4}
kap, c0 = rc.profile(n, C, P)
print("  kappa (octave .. seventh):", [str(x) for x in kap], " c0 =", c0)
check([kap[0], kap[2], kap[4], kap[5]] == [F(-1, 2), F(0), F(-1, 4), F(1, 4)] and c0 == F(5, 8), "profile -1/2, 0, -1/4, +1/4; c0 = 5/8")
kh = rc.fourier(kap)
sizes = [abs(z) for z in kh]
print("  |kappa^(k)|, k = 0..6:", [round(s, 6) for s in sizes])
check([f"{s:.3f}" for s in sizes[:4]] == ["0.500", "0.357", "0.885", "0.525"], "sizes 0.500, 0.357, 0.885, 0.525 as printed")
mp.mp.dps = 50
w = mp.exp(2j * mp.pi / 7)
L2 = abs(mp.mpf(1) / 2 + (w - w ** 3) / 4) ** 2
check(abs(L2 - (mp.mpf(1) / 8 + mp.cos(mp.pi / 7) ** 4)) < mp.mpf(10) ** -45, "|1/2 + (w - w^3)/4|^2 = 1/8 + cos^4(pi/7) to 45 digits")
y = 16 * L2
check(abs(y ** 3 - 19 * y ** 2 + 90 * y - 113) < mp.mpf(10) ** -40, "16 L^2 is a root of y^3 - 19y^2 + 90y - 113 (45 digits)")
L = math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)
value = 5 / 8 + L / 4
print(f"  L = {L:.12f}; entangled value 5/8 + L/4 = {value:.12f}; 28 x value = {28 * value:.6f}")
check(abs(sizes[2] - L) < 1e-14 and f"{value:.6f}" == "0.846350" and f"{28 * value:.2f}" == "23.70", "0.846350 and 23.70 as printed")
phi = -cmath.phase(kh[2])
print(f"  -arg kappa^(2) = {math.degrees(phi):.4f} degrees = {phi:.6f} rad; 4 pi/7 = {math.degrees(4 * math.pi / 7):.3f} degrees")
check(f"{math.degrees(phi):.1f}" == "174.4", "-arg kappa^(2) = 174.4 degrees")

# all 2^14 pairs of plans, straight from the rules
plans = list(itertools.product((1, -1), repeat=7))
table = {(a, b): g7.wins_of_plans(a, b) for a in plans for b in plans}
best = max(table.values())
optimal = [ab for ab, v in table.items() if v == best]
hist = {}
for v in table.values():
    hist[v] = hist.get(v, 0) + 1
print("  pairs of plans by verticals won:", dict(sorted(hist.items())))
check(best == 23 and len(optimal) == 14, "classical value 23/28; exactly 14 optimal pairs of plans")
printed = (1, 1, -1, 1, 1, -1, -1)
check((printed, tuple(-x for x in printed)) in optimal, "the printed plan (up, up, down, up, up, down, down; upper voice opposite) wins 23")
check(g7.classical_wins()[0] == 23, "best-reply enumeration gives 23 as well")
by_kind = set()
for a, b in optimal:
    by_kind.add(tuple(sum((a[l], b[(l + d) % 7]) in g7.win[(l, (l + d) % 7)] for l in range(7)) for d in (0, 2, 4, 5)))
print("  optimal plans win (octaves, thirds, fifths, sixths):", sorted(by_kind))
check(all(k[2] + k[3] == 9 for k in by_kind), "every optimal plan loses 5 of the 14 fifths and sixths")

# no-signalling value: the formula of Theorem 1 with E free in [-1, 1], and a linear program over the full polytope
ns_formula = c0 + sum(abs(k) for k in kap) / len(C)
idx = {}
for (l, u) in g7.verticals:
    for a in (1, -1):
        for b in (1, -1):
            idx[(l, u, a, b)] = len(idx)
nv = len(idx)
ma = {(l, a): nv + 2 * l + (0 if a == 1 else 1) for l in range(7) for a in (1, -1)}
mb = {(u, b): nv + 14 + 2 * u + (0 if b == 1 else 1) for u in range(7) for b in (1, -1)}
rows, rhs = [], []
for (l, u) in g7.verticals:
    for a in (1, -1):
        r = np.zeros(nv + 28); r[[idx[(l, u, a, b)] for b in (1, -1)]] = 1; r[ma[(l, a)]] = -1; rows.append(r); rhs.append(0)
    for b in (1, -1):
        r = np.zeros(nv + 28); r[[idx[(l, u, a, b)] for a in (1, -1)]] = 1; r[mb[(u, b)]] = -1; rows.append(r); rhs.append(0)
for l in range(7):
    r = np.zeros(nv + 28); r[[ma[(l, 1)], ma[(l, -1)]]] = 1; rows.append(r); rhs.append(1)
for u in range(7):
    r = np.zeros(nv + 28); r[[mb[(u, 1)], mb[(u, -1)]]] = 1; rows.append(r); rhs.append(1)
cost = np.zeros(nv + 28)
for (l, u, a, b), k in idx.items():
    if (a, b) in g7.win[(l, u)]:
        cost[k] = -1
res = linprog(cost, A_eq=np.array(rows), b_eq=rhs, bounds=(0, None), method="highs")
print(f"  no-signalling value: formula {ns_formula} ; linear program {-res.fun:.9f} of 28 = {-res.fun / 28:.9f}")
check(ns_formula == F(7, 8) and abs(-res.fun - 24.5) < 1e-8, "no-signalling value 7/8")

# the strategy of Theorem 1(b), scored from the Born rule with explicit 2x2 projectors
tl = [4 * math.pi * l / 7 for l in range(7)]
tu = [4 * math.pi * u / 7 + phi for u in range(7)]
psi, EA, EB = rc.planar_strategy(math.pi / 4, tl, tu)
p = rc.born(psi, EA, EB)
score = g7.win_probability(p) / 28
print(f"  Born-rule score of the explicit strategy: {score:.12f}")
check(abs(score - value) < 1e-13, "the explicit strategy scores 5/8 + L/4")
avg = {d: sum(p[(l, (l + d) % 7)][ab] for l in range(7) for ab in g7.win[(l, (l + d) % 7)]) for d in (0, 2, 4, 5)}
print("  entangled voices win on average: octaves %.4f, thirds %.4f, fifths %.4f, sixths %.4f" % (avg[0], avg[2], avg[4], avg[5]))
check(f"{14 - avg[4] - avg[5]:.1f}" == "4.3" and f"{7 - avg[0]:.2f}" == "0.02", "caption of Fig. 1b: lose 4.3 of the 14 fifths and sixths, 0.02 of the 7 octaves")
mm, mmp, EE = rc.box_from_probabilities(p, 7, 7)
check(max(abs(mm).max(), abs(mmp).max()) < 1e-12, "all answers of that strategy are unbiased")
# upper bound, two ways: the spectral norm (Epping et al.), and an exact weak-duality bound of my own
const, N, nA, nB = g7.affine_form()
check(const == F(35, 2) and not any(nA) and not any(nB), "wins = 35/2 + (1/4) sum N E: no single-voice term")
K = np.array(N, dtype=float) / 4
snorm = np.linalg.norm(K, 2)
check(abs(snorm - L) < 1e-13, f"largest singular value of K = {snorm:.12f} = L")
val, U, V = rc.sdp_bound(rc.level1_matrix(N, nA, nB))
upper = (const + U / 4) / 28
print(f"  exact weak-duality bound (first NPA level, checked in integers): {float(upper):.12f}; reached by explicit vectors: {(float(const) + val / 4) / 28:.12f}")
check(value <= float(upper) < value + 1e-9, "my exact upper bound agrees with the closed form to 1e-9")
vis = (23 / 28 - 5 / 8) / (L / 4)
print(f"  visibility at which the advantage disappears: {vis:.6f}; gain {100 * (value - 23 / 28):.4f} points")
check(f"{vis:.3f}" == "0.887" and f"{100 * (value - 23 / 28):.2f}" == "2.49", "0.887 and 2.49 as printed")

# ------------------------------------------------------------------------------------------------------------
section("3. The odd cycle game inside (C12.5)")
g4 = rc.cyclic_game(7, {0, 2, 4, 5}, {4})
kap4, c04 = rc.profile(7, {0, 2, 4, 5}, {4})
print("  P = {4}: kappa =", [str(x) for x in kap4], " c0 =", c04)


def odd_cycle_satisfied(a, b):
    return sum(a[l] == b[(l + 5) % 7] for l in range(7)) + sum(a[l] != b[(l + 4) % 7] for l in range(7))


id1 = id2 = True
most = 0
for (a, b), wv in table.items():
    s = odd_cycle_satisfied(a, b)
    e7 = sum(a[l] * b[l] for l in range(7))
    id1 &= F(g4.wins_of_plans(a, b), 28) == F(5, 8) + F(s, 14) / 4
    id2 &= F(wv, 28) == F(1, 2) + F(s, 14) / 4 - F(e7, 7) / 8
    most = max(most, s)
check(id1, "P = {4}: Pr[win] = 5/8 + varpi/4 on all 2^14 pairs of plans (exact fractions)")
check(id2, "counterpoint rules: Pr[win] = 1/2 + varpi/4 - e/8 on all 2^14 pairs of plans (exact fractions)")
check(most == 13, "no pair of plans satisfies more than 13 of the 14 odd-cycle questions (1 - 1/2n = 13/14)")
# beyond plans: general no-signalling boxes and quantum strategies
worst1 = worst2 = 0.0
for trial in range(300):
    if trial % 3 == 2:
        psi_, EA_, EB_ = rc.random_quantum_strategy(7, 7, int(rng.integers(2, 4)), rng)
        pp = rc.born(psi_, EA_, EB_)
    else:
        pp = rc.box_probabilities(*rc.random_ns_box(7, 7, rng, extreme=(trial % 3 == 1)))
    varpi = (sum(pp[(l, (l + 5) % 7)][(1, 1)] + pp[(l, (l + 5) % 7)][(-1, -1)] for l in range(7))
             + sum(pp[(l, (l + 4) % 7)][(1, -1)] + pp[(l, (l + 4) % 7)][(-1, 1)] for l in range(7))) / 14
    e_ = sum(sum(a * b * v for (a, b), v in pp[(l, l)].items()) for l in range(7)) / 7
    worst1 = max(worst1, abs(g4.win_probability(pp) / 28 - (5 / 8 + varpi / 4)))
    worst2 = max(worst2, abs(g7.win_probability(pp) / 28 - (1 / 2 + varpi / 4 - e_ / 8)))
check(worst1 < 1e-12 and worst2 < 1e-12, f"both identities on 300 random no-signalling and quantum behaviours (errors {worst1:.1e}, {worst2:.1e})")
check(F(g4.classical_wins()[0], 28) == F(6, 7), "P = {4}: classical value 6/7 = 5/8 + (13/14)/4")
v4 = float(c04) + max(abs(z) for z in rc.fourier(kap4)) / 4
check(abs(mp.mpf(3) / 4 + mp.sin(3 * mp.pi / 7) / 8 - (mp.mpf(5) / 8 + mp.cos(mp.pi / 28) ** 2 / 4)) < mp.mpf(10) ** -45,
      "3/4 + sin(3 pi/7)/8 = 5/8 + cos^2(pi/28)/4 (45 digits)")
print(f"  P = {{4}}: entangled value by Theorem 1(b) {v4:.10f}; 5/8 + cos^2(pi/28)/4 = {5 / 8 + math.cos(math.pi / 28) ** 2 / 4:.10f}")
check(f"{v4:.4f}" == "0.8719", "0.8719 as printed")
c4, N4, nA4, nB4 = g4.affine_form()
val4, U4, _ = rc.sdp_bound(rc.level1_matrix(N4, nA4, nB4))
up4 = float((c4 + U4 / 4) / 28)
check(v4 <= up4 < v4 + 1e-9, f"my exact upper bound for P = {{4}}: {up4:.12f}")
opt_e = {F(sum(a[l] * b[l] for l in range(7)), 7) for a, b in optimal}
opt_s = {odd_cycle_satisfied(a, b) for a, b in optimal}
check(opt_e == {F(-1)} and opt_s == {11}, "the 14 optimal plans: e = -1 and 11 of 14 odd-cycle questions")
# where the entangled optimum sits in the same decomposition
e_q = sum(EE[l, l] for l in range(7)) / 7
varpi_q = (sum((1 + EE[l, (l + 5) % 7]) / 2 for l in range(7)) + sum((1 - EE[l, (l + 4) % 7]) / 2 for l in range(7))) / 14
print(f"  at the entangled optimum: varpi = {varpi_q:.6f} (classical odd-cycle value {13 / 14:.6f}), e = {e_q:.6f}; 1/2 + varpi/4 - e/8 = {1 / 2 + varpi_q / 4 - e_q / 8:.10f}")
for k in (1, 2, 3):
    cyc = (cmath.exp(2j * math.pi * 5 * k / 7) - cmath.exp(2j * math.pi * 4 * k / 7)) / 4
    ang = abs(cmath.phase(cyc / -0.5))
    print(f"  k = {k}: odd-cycle term {abs(cyc):.4f} = sin(pi k/7)/2 = {math.sin(math.pi * k / 7) / 2:.4f}; angle to the octave term {ang / math.pi * 14:.4f} pi/14; |sum| = {abs(cyc - 0.5):.4f}")
    if k == 2:
        check(abs(ang - math.pi / 14) < 1e-12 and f"{abs(cyc - 0.5):.3f}" == "0.885", "k = 2: pi/14 apart, size 0.885")
    if k == 3:
        check(abs(ang - 9 * math.pi / 14) < 1e-12 and f"{abs(cyc - 0.5):.3f}" == "0.525", "k = 3: 9 pi/14 apart, size 0.525")

# ------------------------------------------------------------------------------------------------------------
section("4. The ordering by fifths and the cuts")
order = sorted(range(7), key=lambda l: (4 * math.pi * l / 7) % (2 * math.pi))
print("  directions in order of angle:", " ".join(rc.NAMES[l] for l in order))
check(order == [0, 4, 1, 5, 2, 6, 3], "C G D A E B F")
cuts = {}
for i in range(100000):
    t0 = 2 * math.pi * (i + 0.5) / 100000
    a = tuple(1 if math.cos(t - t0) > 0 else -1 for t in tl)
    b = tuple(1 if math.cos(t - t0) > 0 else -1 for t in tu)
    cuts[(a, b)] = table[(a, b)]
vals = sorted(cuts.values())
check(len(cuts) == 28 and vals == [22] * 14 + [23] * 14, "28 cuts: 14 win 23 and 14 win 22")
check({ab for ab, v in cuts.items() if v == 23} == set(optimal), "the 14 optimal pairs are exactly the cuts that win 23")
arcs = True
for a, b in optimal:
    ring = [a[l] for l in order]
    arcs &= sum(ring[i] != ring[(i + 1) % 7] for i in range(7)) == 2 and ring.count(1) in (3, 4) and b == tuple(-x for x in a)
check(arcs, "each optimal plan: three or four neighbours on the circle go up; the upper voice does the opposite on every degree")
forced = [[math.cos(4 * math.pi * (u - l) / 7 + phi) for u in range(7)] for l in range(7)]
check(max(abs(forced[l][u] - EE[l, u]) for l in range(7) for u in range(7)) < 1e-12, "E(l,u) = cos(4 pi (u-l)/7 + 174.36 deg) for all 49 pairs in the explicit strategy")
print("  forced correlation by number m of fifths between the notes:", [round(math.cos(2 * math.pi * m / 7 + phi), 4) for m in range(7)])

# ------------------------------------------------------------------------------------------------------------
section("5. Table 2 and the census on seven degrees")


def exact_dominant(n, kap4):
    """The dominant frequencies of an integer profile (4 kappa), ties decided exactly in Z[zeta_n]."""
    r = rc.autocorrelation(kap4)
    spec = [sum(kap4[d] * cmath.exp(2j * math.pi * k * d / n) for d in range(n)) for k in range(n)]
    size = [abs(z) for z in spec]
    top = max(range(n), key=lambda k: size[k])
    D = []
    for k in range(n):
        if size[top] - size[k] < 1e-6:
            diff = [x - y for x, y in zip(rc.size2_poly(r, k), rc.size2_poly(r, top))]
            if rc.vanishes_at_root_of_unity(diff, n):
                D.append(k)
    return D, size


def classify(n, C, P):
    g = rc.cyclic_game(n, C, P)
    kap, c0 = rc.profile(n, C, P)
    k4 = [int(4 * x) for x in kap]
    D, size4 = exact_dominant(n, k4)
    cw = g.classical_wins()[0]
    corr = 4 * cw - 4 * c0 * g.V                  # = max over plans of sum_lu (4K)_lu a_l b_u, an integer
    assert corr.denominator == 1
    corr = int(corr)
    top = n * max(size4)                          # the entangled optimum of the same sum
    r = rc.autocorrelation(k4)
    if abs(corr - top) < 1e-6:                    # equal? decide exactly: corr^2 = n^2 |4 kappa^(k)|^2
        poly = [-n * n * x for x in rc.size2_poly(r, D[0])]
        poly[0] += corr * corr
        equal = rc.vanishes_at_root_of_unity(poly, n)
    else:
        equal = False
    assert equal or corr < top
    ent = float(c0) + max(size4) / 4 / len(C)
    return {"classical": F(cw, g.V), "entangled": ent, "advantage": not equal, "D": D, "gain": 0.0 if equal else ent - cw / g.V}


circle = {1: "steps", 6: "steps", 2: "fifths", 5: "fifths", 3: "thirds", 4: "thirds"}
table2 = [("counterpoint rules", 7, {0, 2, 4, 5}, {0, 4}, "23/28", "0.8463", "2.49", "fifths"),
          ("parallel fifths allowed", 7, {0, 2, 4, 5}, {0}, "13/14", "0.9642", "3.56", "steps"),
          ("parallel octaves allowed", 7, {0, 2, 4, 5}, {4}, "6/7", "0.8719", "1.47", "thirds"),
          ("all parallels allowed", 7, {0, 2, 4, 5}, set(), "1", "1", "0", "-"),
          ("no parallels at all", 7, {0, 2, 4, 5}, {0, 2, 4, 5}, "3/4", "3/4", "0", "-"),
          ("fourth added, perfect", 7, {0, 2, 3, 4, 5}, {0, 3, 4}, "4/5", "4/5", "0", "-"),
          ("fourth added, imperfect", 7, {0, 2, 3, 4, 5}, {0, 4}, "4/5", "0.8397", "3.97", "thirds"),
          ("twelve pitch classes", 12, {0, 3, 4, 7, 8, 9}, {0, 7}, "2/3", "2/3", "0", "-")]
for name, nn, CC, PP, cl, en, gain, circ in table2:
    r = classify(nn, CC, PP)
    mine_cl = str(r["classical"])
    if r["advantage"]:
        mine = (mine_cl, f"{r['entangled']:.4f}", f"{100 * r['gain']:.2f}", circle[r["D"][0]])
    else:
        mine = (mine_cl, mine_cl, "0", "-")
    print(f"  {name:26s} classical {mine[0]:6s} entangled {mine[1]:7s} gain {mine[2]:5s} circle {mine[3]:7s} dominant {r['D']}")
    check(mine == (cl, en, gain, circ), f"Table 2, row '{name}' as printed")
r12 = classify(12, {0, 3, 4, 7, 8, 9}, {0, 7})
check(r12["D"] == [0], "twelve pitch classes: frequency 0 alone is dominant")

census = []
for labels in itertools.product((0, 1, 2), repeat=7):
    CC = frozenset(d for d in range(7) if labels[d])
    PP = frozenset(d for d in range(7) if labels[d] == 2)
    if not CC:
        continue
    r = classify(7, CC, PP)
    canon = min((tuple(sorted((d + t) % 7 for d in CC)), tuple(sorted((d + t) % 7 for d in PP))) for t in range(7))
    census.append((CC, PP, r, canon))
adv = [x for x in census if x[2]["advantage"]]
check(len(census) == 2186 and len(adv) == 1274, f"seven degrees: {len(adv)} of {len(census)} labellings have an advantage")
check(all((0 not in x[2]["D"]) == x[2]["advantage"] for x in census), "Proposition 1(iii) on seven degrees: an advantage exactly when 0 is not dominant (ties decided exactly)")
games = {x[3] for x in census}
games_adv = {x[3] for x in adv}
cp = value - 23 / 28
more = {x[3] for x in adv if x[2]["gain"] > cp + 1e-9}
same = {x[3] for x in adv if abs(x[2]["gain"] - cp) <= 1e-9}
lab_more = sum(x[2]["gain"] > cp + 1e-9 for x in adv)
lab_same = sum(abs(x[2]["gain"] - cp) <= 1e-9 for x in adv) - 1
print(f"  different games: {len(games)}, with an advantage {len(games_adv)}, gaining more than the counterpoint system {len(more)}, the same {len(same) - 1} others")
print(f"  labelled systems gaining more: {lab_more}; others gaining the same: {lab_same}")
check((len(games), len(games_adv), len(more)) == (314, 182, 112), "182 of 314 different games; 112 gain more")
uni = [x for x in census if 0 in x[1]]
check((len(uni), sum(x[2]["advantage"] for x in uni)) == (729, 373), "unison perfect: 373 of 729")
by = {"steps": 0, "fifths": 0, "thirds": 0}
several = 0
for x in adv:
    D = x[2]["D"]
    several += len(D) != 2 or (D[0] + D[1]) % 7 != 0
    by[circle[D[0]]] += 1
print("  optimum on the circle of:", by, "; systems with more than one dominant pair:", several)
check((by["steps"], by["fifths"], by["thirds"]) == (329, 434, 511) and several == 0, "329, 434 and 511; every system with an advantage has exactly one dominant pair")
print(f"  share with an advantage on seven degrees: {100 * len(adv) / len(census):.2f}%")

print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
