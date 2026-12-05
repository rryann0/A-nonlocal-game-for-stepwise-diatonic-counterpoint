#!/usr/bin/env python3
"""Check the numbers in paper.tex.

Two kinds of check, kept apart in the output:

  A. recomputed here from the rules, with the standard library only and without importing the package
     (the generic game, its plans, the odd cycle identities, exact C major by hand, the rule variants,
     the census on seven degrees, the referee who asks fifths more often than sixths);
  B. read from the result files in ../results (bounds checked in exact arithmetic, strategies found
     numerically, the searches over pitch ranges), which the experiments and the tests produce.

A check passes only if the number, formatted as the paper prints it, occurs in paper.tex inside the quoted
snippet, so a changed result and a mistyped number both fail.

Rounded decimals are printed in the paper with an approximation sign; the snippets below include it.

Run from anywhere:  python paper/check_numbers.py      (about ten seconds; exit code 0 when everything passes)
"""
import cmath
import csv
import itertools
import json
import math
import pathlib
import sys
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
RES = ROOT / "results"
TEX = " ".join((HERE / "paper.tex").read_text(encoding="utf-8").split())

checks = []          # (passed, part, description, detail)


def need(part, snippet, why):
    """The paper must contain this snippet (white space ignored)."""
    checks.append((" ".join(snippet.split()) in TEX, part, why, snippet))


def same(part, a, b, why, tol=0.0):
    """Two computed numbers must agree."""
    ok = (a == b) if tol == 0.0 else abs(float(a) - float(b)) <= tol
    checks.append((ok, part, why, f"{a} against {b}"))


def true(part, condition, why):
    checks.append((bool(condition), part, why, ""))


def js(name):
    return json.loads((RES / name).read_text(encoding="utf-8"))


def rows(name):
    with open(RES / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def up_at(x, digits):
    """An upper bound, rounded up at the given digit."""
    return math.ceil(x * 10 ** digits - 1e-9) / 10 ** digits


# ----------------------------------------------------------------------------------------------------------
# The family, straight from the rules R1 to R3
# ----------------------------------------------------------------------------------------------------------

def move_wins(n, C, P, d, a, b):
    """R1: the new interval is consonant. R2: a perfect consonance is not repeated. R3: a perfect consonance
    is not entered by similar motion."""
    d2 = (d + b - a) % n
    return d2 in C and not (d in P and d2 == d) and not (d2 in P and a == b)


def profile(n, C, P):
    kap, c0 = {}, F(0)
    for d in C:
        s = 0 if d in P else 1
        i = 1 if (d - 2) % n in C else 0
        o = 1 if (d + 2) % n in C else 0
        kap[d] = F(s, 2) - F(i + o, 4)
        c0 += F(s, 2) + F(i + o, 4)
    return kap, c0 / len(C)


def fourier(n, kap):
    return [sum(float(v) * cmath.exp(2j * math.pi * k * d / n) for d, v in kap.items()) for k in range(n)]


def entangled_value(n, C, P):
    kap, c0 = profile(n, C, P)
    sizes = [abs(z) for z in fourier(n, kap)]
    return float(c0) + max(sizes) / len(C), sizes


def classical_wins_from_rules(n, C, P):
    """Exact: every plan of the lower voice, best reply of the upper voice note by note. Uses the rules only."""
    best, Cs = 0, sorted(C)
    for a in itertools.product((1, -1), repeat=n):
        total = 0
        for u in range(n):
            up = sum(move_wins(n, C, P, d, a[(u - d) % n], 1) for d in Cs)
            down = sum(move_wins(n, C, P, d, a[(u - d) % n], -1) for d in Cs)
            total += max(up, down)
        best = max(best, total)
    return best


def classical_wins_from_profile(n, C, P):
    """The same number from Theorem 1(a), in integers (4 kappa); used for the census, where speed matters."""
    kap, c0 = profile(n, C, P)
    k4 = [int(4 * kap.get(d, 0)) for d in range(n)]
    best = None
    for a in itertools.product((1, -1), repeat=n - 1):
        a = (1,) + a                                              # a and -a give the same sum
        total = sum(abs(sum(k4[(u - l) % n] * a[l] for l in range(n))) for u in range(n))
        best = total if best is None else max(best, total)
    return c0 * n * len(C) + F(best, 4)


# Lemma 1 against the rules, for every system on 3 to 7 degrees
bad = 0
for n in range(3, 8):
    for labels in itertools.product((0, 1, 2), repeat=n):          # 0 absent, 1 imperfect, 2 perfect
        C = {d for d in range(n) if labels[d]}
        P = {d for d in range(n) if labels[d] == 2}
        if not C:
            continue
        kap, _ = profile(n, C, P)
        for d in C:
            s = 0 if d in P else 1
            i = 1 if (d - 2) % n in C else 0
            o = 1 if (d + 2) % n in C else 0
            for a in (1, -1):
                for b in (1, -1):
                    ind = F(s, 2) + F(i + o, 4) + kap[d] * a * b + F(i - o, 4) * (a - b)
                    bad += ind != (1 if move_wins(n, C, P, d, a, b) else 0)
true("A", bad == 0, "Lemma 1: the indicator equals the rules R1 to R3 for every system on 3 to 7 degrees")

# ----------------------------------------------------------------------------------------------------------
# The diatonic game
# ----------------------------------------------------------------------------------------------------------
n, C, P = 7, {0, 2, 4, 5}, {0, 4}
kap, c0 = profile(n, C, P)
true("A", (kap[0], kap[2], kap[4], kap[5]) == (F(-1, 2), F(0), F(-1, 4), F(1, 4)) and c0 == F(5, 8),
     "profile -1/2, 0, -1/4, +1/4 and c0 = 5/8")
need("A", r"the profile is $-\tfrac12$ at the octave, $0$ at the third, $-\tfrac14$ at the fifth and $+\tfrac14$ at "
          r"the sixth, $c_0=\tfrac58$", "the profile as printed")
value, sizes = entangled_value(n, C, P)
L = math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)
same("A", sizes[2], L, "|kappa^(2)| = sqrt(1/8 + cos^4(pi/7))", 1e-14)
same("A", value, 5 / 8 + L / 4, "entangled value = 5/8 + L/4", 1e-14)
need("A", rf"$|\kh(k)|={sizes[0]:.3f},\,{sizes[1]:.3f},\,{sizes[2]:.3f},\,{sizes[3]:.3f}$", "sizes of the Fourier coefficients")
need("A", rf"\tfrac58+\tfrac14L\approx{value:.6f}", "entangled value, six digits")
need("A", rf"\sqrt{{\tfrac18+\cos^4(\pi/7)}}\approx{100 * value:.2f}\%$", "entangled value in the abstract")
need("A", rf"entangled voices win ${100 * value:.2f}\%$", "entangled value in the introduction")

verticals = [(l, (l + d) % n, d) for l in range(n) for d in sorted(C)]
true("A", len(verticals) == 28, "28 verticals")
need("A", "one of the 28 verticals", "28 verticals as printed")


def wins(a, b, Pset=P):
    return sum(move_wins(n, C, Pset, d, a[l], b[u]) for l, u, d in verticals)


plans = list(itertools.product((1, -1), repeat=n))
table = {(a, b): wins(a, b) for a in plans for b in plans}
best = max(table.values())
optimal = [ab for ab, w in table.items() if w == best]
true("A", len(table) == 2 ** 14 and best == 23 and len(optimal) == 14, "2^14 pairs of plans: 23 wins at most, 14 optimal pairs")
true("A", classical_wins_from_rules(n, C, P) == 23 and classical_wins_from_profile(n, C, P) == 23,
     "the two routines for the classical value agree on 23")
need("A", rf"at most 23 of the 28 cases (${100 * 23 / 28:.2f}\%$)", "classical value in the abstract")
need("A", rf"the classical value is $23/28\approx{23 / 28:.6f}$", "classical value")
need("A", rf"at most $28\times{value:.6f}\approx{28 * value:.2f}$, so at most 23", "the integrality argument")
need("A", r"$2^{14}$ pairs of plans confirms 23 and finds exactly 14 optimal pairs", "enumeration")
a_plan = (1, 1, -1, 1, 1, -1, -1)
true("A", (a_plan, tuple(-x for x in a_plan)) in optimal, "the printed plan wins 23")
need("A", "the lower voice moves up, up, down, up, up, down, down on degrees C to B and the upper voice does the "
          "opposite wins 23", "the printed plan")
need("A", rf"The gain over written plans is ${100 * (value - 23 / 28):.2f}$ percentage points", "gain")
vis = (23 / 28 - 5 / 8) / (L / 4)
need("A", rf"an advantage remains above a visibility of about ${vis:.3f}$", "visibility (white noise, measurements kept)")
z = fourier(n, kap)[2]
phi = -cmath.phase(z)
need("A", rf"$4\pi/7\approx{math.degrees(4 * math.pi / 7):.0f}^\circ$ per scale step", "angle per step")
need("A", rf"$-\arg\kh(2)\approx{math.degrees(phi):.1f}^\circ$", "phase of the upper voice")
need("A", rf"voice's turned by ${math.degrees(phi):.0f}^\circ$", "phase in the caption of Figure 1")
need("A", rf"$\cos(2\pi m/7+{math.degrees(phi):.1f}^\circ)$", "forced correlation by fifths")

# the strategy of Theorem 1, scored from the Born rule: P(a, b) = (1 + ab cos(t'_u - t_l)) / 4
tl = [4 * math.pi * l / 7 for l in range(n)]
tu = [4 * math.pi * u / 7 + phi for u in range(n)]


def born(l, u, a, b):
    return (1 + a * b * math.cos(tu[u] - tl[l])) / 4


by_kind = {d: sum(born(l, u, a, b) for l, u, dd in verticals if dd == d for a in (1, -1) for b in (1, -1)
                  if move_wins(n, C, P, d, a, b)) for d in C}
same("A", sum(by_kind.values()) / 28, value, "the explicit strategy scores the closed form", 1e-13)
lost_56 = 14 - by_kind[4] - by_kind[5]
lost_8 = 7 - by_kind[0]
plan_lost_56 = {14 - sum(move_wins(n, C, P, d, a[l], b[u]) for l, u, d in verticals if d in (4, 5)) for a, b in optimal}
true("A", plan_lost_56 == {5}, "every optimal plan loses 5 of the 14 fifths and sixths")
need("A", rf"A best written plan loses 5 of the 14 fifths and sixths; entangled voices lose ${lost_56:.1f}$ of them on "
          rf"average, and ${lost_8:.2f}$ of the 7 octaves", "caption of Figure 1, panel b")

# rule R3 never decides a move in the generic game (nor in exact C major, below)
idle = all(move_wins(n, C, P, d, a, b) == ((d + b - a) % n in C and not (d in P and (d + b - a) % n == d))
           for d in C for a in (1, -1) for b in (1, -1))
true("A", idle, "generic game: dropping R3 changes no winning move")
need("A", "In this game R3 never decides a move", "R3 idle, as printed")

# no-signalling value 7/8: checked against the stored linear-program value (B)
g = js("e09_generic_circle.json")
same("B", g["no_signalling_value"], 7 / 8, "no-signalling value 7/8 (stored linear program)", 1e-9)
need("B", "The no-signalling value is $7/8$", "no-signalling value as printed")
same("B", g["entangled_value_closed_form"], value, "stored closed form", 1e-13)
same("B", g["visibility_needed_for_an_advantage"], vis, "stored visibility", 1e-12)
true("B", g["certified_upper_bound"] - value < 2e-11 and g["certified_upper_bound"] >= value, "certified bound just above the closed form")

# ----------------------------------------------------------------------------------------------------------
# The odd cycle game inside
# ----------------------------------------------------------------------------------------------------------
fifths = [(l, (l + 4) % n) for l in range(n)]
sixths = [(l, (l + 5) % n) for l in range(n)]
ident_octaves_allowed = ident_counterpoint = True
most_satisfied = 0
for (a, b), w in table.items():
    satisfied = sum(a[l] == b[u] for l, u in sixths) + sum(a[l] != b[u] for l, u in fifths)
    omega = F(satisfied, 14)
    e = F(sum(a[l] * b[l] for l in range(n)), n)
    ident_counterpoint &= F(w, 28) == F(1, 2) + omega / 4 - e / 8
    ident_octaves_allowed &= F(wins(a, b, {4}), 28) == F(5, 8) + omega / 4
    most_satisfied = max(most_satisfied, satisfied)
true("A", ident_octaves_allowed, "P = {4}: P(win) = 5/8 + omega/4 on all 2^14 pairs of plans")
true("A", ident_counterpoint, "counterpoint rules: P(win) = 1/2 + omega/4 - e/8 on all 2^14 pairs of plans")
true("A", most_satisfied == 13, "no plan satisfies more than 13 of the 14 odd-cycle questions (classical value 13/14 = 1 - 1/2n)")
opt_e = {F(sum(a[l] * b[l] for l in range(n)), n) for a, b in optimal}
opt_sat = {sum(a[l] == b[u] for l, u in sixths) + sum(a[l] != b[u] for l, u in fifths) for a, b in optimal}
true("A", opt_e == {F(-1)} and opt_sat == {11}, "optimal plans: e = -1 and 11 of 14 odd-cycle questions")
need("A", r"The optimal written plans have $e=-1$ and $\varpi=11/14$", "as printed")
e_opt = math.cos(phi)                                              # forced correlation on an octave
omega_opt = F(1, 2) + (math.cos(4 * math.pi * 5 / 7 + phi) - math.cos(4 * math.pi * 4 / 7 + phi)) / 4
same("A", 0.5 + omega_opt / 4 - e_opt / 8, value, "the entangled optimum satisfies P(win) = 1/2 + omega/4 - e/8", 1e-13)
need("A", rf"the entangled optimum has $e\approx{e_opt:.3f}$ and $\varpi\approx{omega_opt:.3f}$", "e and omega at the entangled optimum")
v_oct, s_oct = entangled_value(7, C, {4})
same("A", v_oct, 5 / 8 + math.cos(math.pi / 28) ** 2 / 4, "parallel octaves allowed: 5/8 + cos^2(pi/28)/4", 1e-14)
true("A", F(classical_wins_from_rules(7, C, {4}), 28) == F(6, 7), "parallel octaves allowed: classical 6/7")
need("A", rf"The values are $6/7$ and $\tfrac58+\tfrac14\cos^2(\pi/28)\approx{v_oct:.4f}$", "values of that game")
true("A", all(sum(move_wins(n, C, {4}, d, a, b) for a in (1, -1) for b in (1, -1)) == w for d, w in ((5, 3), (4, 1))),
     "octave imperfect: a sixth is won by three of the four moves and a fifth by one")
need("A", "a sixth is won by three of the four moves and a fifth by one", "as printed")
o = js("e13_structure.json")["A_odd_cycle"]
same("B", o["odd_cycle_game_on_7"]["entangled"], math.cos(math.pi / 28) ** 2, "stored odd cycle value", 1e-13)

# the two terms of kappa^(k)
for k, printed in ((2, r"at $k=2$ they are $\pi/14$ apart and add (${:.3f}$)"), (3, r"partly cancel (size ${:.3f}$)")):
    cyc = (cmath.exp(2j * math.pi * 5 * k / 7) - cmath.exp(2j * math.pi * 4 * k / 7)) / 4
    same("A", abs(cyc), math.sin(math.pi * k / 7) / 2, f"size of the odd cycle term at k = {k}", 1e-14)
    angle = abs(cmath.phase(cyc / -0.5))
    same("A", angle, math.pi / 14 if k == 2 else 9 * math.pi / 14, f"angle between the two terms at k = {k}", 1e-12)
    need("A", printed.format(abs(cyc - 0.5)), f"size of the sum at k = {k}")
true("A", max(range(1, 4), key=lambda k: math.sin(math.pi * k / 7)) == 3, "the odd cycle term is largest at k = 3")
need("A", r"At $k=3$ the two terms are $9\pi/14$ apart in phase", "angle at k = 3 as printed")

# ----------------------------------------------------------------------------------------------------------
# Cuts of the circle of fifths
# ----------------------------------------------------------------------------------------------------------
order = sorted(range(n), key=lambda l: (4 * math.pi * l / 7) % (2 * math.pi))
true("A", order == [0, 4, 1, 5, 2, 6, 3], "directions in the order C G D A E B F")
true("A", [abs(x) for x in sizes].index(max(sizes)) == 2 and abs(sizes[2] - sizes[5]) < 1e-12, "D = {2, 5}")
cuts = {}
steps = 40000
for i in range(steps):
    t0 = 2 * math.pi * (i + 0.5) / steps
    a = tuple(1 if math.cos(t - t0) > 0 else -1 for t in tl)
    b = tuple(1 if math.cos(t - t0) > 0 else -1 for t in tu)
    cuts[(a, b)] = table[(a, b)]
true("A", len(cuts) == 28 and sorted(cuts.values()) == [22] * 14 + [23] * 14, "28 cuts: 14 win 23 and 14 win 22")
true("A", {ab for ab, w in cuts.items() if w == 23} == set(optimal), "the 14 optimal pairs are exactly the cuts that win 23")
arcs_ok = True
for a, b in optimal:
    ring = [a[l] for l in order]
    changes = sum(ring[i] != ring[(i + 1) % n] for i in range(n))
    arcs_ok &= changes == 2 and ring.count(1) in (3, 4) and b == tuple(-x for x in a)
true("A", arcs_ok, "each optimal plan: an arc of 3 or 4 neighbours goes up, the upper voice does the opposite")
need("A", "gives 28 pairs of plans, of which 14 win 23 verticals and 14 win 22", "cuts as printed")

# ----------------------------------------------------------------------------------------------------------
# Exact C major, by hand
# ----------------------------------------------------------------------------------------------------------
PC = [0, 2, 4, 5, 7, 9, 11]
CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}


def semis(l, u):
    return (PC[u % 7] - PC[l % 7]) % 12


cm_verticals = [(l, u) for l in range(7) for u in range(7) if semis(l, u) in CONS]


def cm_wins(l, u, a, b):
    s0, s1 = semis(l, u), semis(l + a, u + b)
    return s1 in CONS and not (s0 in PERF and s1 == s0) and not (s1 in PERF and a == b)


true("A", len(cm_verticals) == 27 and (6, 3) not in cm_verticals, "27 verticals; B under F is not asked")
cm_table = {(a, b): sum(cm_wins(l, u, a[l], b[u]) for l, u in cm_verticals) for a in plans for b in plans}
true("A", max(cm_table.values()) == 23, "exact C major: classical 23 of 27")
need("A", rf"The classical value is $23/27\approx{23 / 27:.6f}$, by enumeration", "classical value of exact C major")
true("A", all(cm_wins(l, u, a, b) == ((s1 := semis(l + a, u + b)) in CONS and not (semis(l, u) in PERF and s1 == semis(l, u)))
              for l, u in cm_verticals for a in (1, -1) for b in (1, -1)), "exact C major: dropping R3 changes no winning move")
# the only differences from the generic game
diff = [(l, u, a, b) for l, u, d in verticals for a in (1, -1) for b in (1, -1)
        if (l, u) in cm_verticals and cm_wins(l, u, a, b) != move_wins(n, C, P, d, a, b)]
true("A", diff == [(0, 2, -1, 1)], "apart from the vertical removed, only C under E (down, up) changes")
N = [[int(4 * kap.get((u - l) % 7, 0)) for u in range(7)] for l in range(7)]
N[6][3] = 0
N[0][2] = 1
formula = all(4 * w == 68 + sum(N[l][u] * a[l] * b[u] for l in range(7) for u in range(7)) + (a[0] - a[6]) + (b[3] - b[2])
              for (a, b), w in cm_table.items())
true("A", formula, "wins = 17 + (1/4) sum N a b + (a_C - a_B)/4 + (b_F - b_E)/4 on all 2^14 pairs of plans")
generic_total = 28 * value
lost_vertical = born(6, 3, 1, -1)
lost_move = born(0, 2, -1, 1)
t9 = sum(born(l, u, a, b) for l, u in cm_verticals for a in (1, -1) for b in (1, -1) if cm_wins(l, u, a, b)) / 27
same("A", t9, (generic_total - lost_vertical - lost_move) / 27, "Proposition 3(i): the three terms", 1e-13)
need("A", rf"\tfrac{{1}}{{27}}\bigl[{generic_total:.5f}-{lost_vertical:.5f}-{lost_move:.5f}\bigr]\approx{t9:.6f}>\tfrac{{23}}{{27}}",
     "Proposition 3(i) as printed")
true("A", round((round(generic_total, 5) - round(lost_vertical, 5) - round(lost_move, 5)) / 27, 6) == round(t9, 6),
     "the printed terms give the printed value")
c = js("e09_cmajor.json")
same("B", c["inherited_strategy_value"], t9, "stored value of the unchanged strategy", 1e-13)

s = js("e13_structure.json")["C_exact_c_major"]
need("B", rf"wins at most ${up_at(s['unbiased_upper_bound'], 7):.7f}$, in any dimension", "bound for unbiased strategies")
true("B", F(s["unbiased_upper_bound_exact"]) <= F(8651671, 10 ** 7), "the exact fraction is below the printed bound")
me = s["maximally_entangled_qubit_pair"]
true("B", me["patterns_of_fixed_answers"] == 2 ** 14 and me["largest_bound_with_a_fixed_answer"] < me["bound_with_no_answer_fixed"]
     and abs(me["bound_with_no_answer_fixed"] - s["unbiased_upper_bound"]) < 1e-15,
     "maximally entangled qubit pair: all 2^14 patterns bounded, none above the unbiased bound")
e14 = js("e14_third_review.json")
d14 = e14["D_exact_c_major"]
lo9, hi9 = d14["unbiased_strategy_exact_score_of_a_rational_neighbour"], d14["unbiased_upper_bound_ten_digits"]
true("B", lo9 <= hi9 and f"{lo9:.9f}" == f"{hi9:.9f}" and F(d14["unbiased_upper_bound_ten_digits_exact"]) <= F(s["unbiased_upper_bound_exact"]),
     "unbiased strategies: exact score and exact bound agree to nine digits")
need("B", rf"reaches ${lo9:.9f}$, to nine digits the most that unbiased answers allow", "explicit unbiased strategy")
true("B", abs(lo9 - s["unbiased_explicit_strategy_maximally_entangled_pair"]) < 1e-9, "the exact score is that of the stored unbiased strategy")
need("B", rf"The best strategy we found wins ${c['planar_strategy_value']:.7f}$", "best strategy known")
p_big, p_small = sorted(c["schmidt_probabilities"], reverse=True)
need("B", rf"(Schmidt probabilities ${p_big:.3f}$ and ${p_small:.3f}$)", "Schmidt probabilities")
means = s["best_strategy_mean_answers"]
down_on_b = (1 - means["lower"]["B"]) / 2
up_on_f = (1 + means["upper"]["F"]) / 2
true("B", round(100 * down_on_b) == 52 and round(100 * up_on_f) == 52, "lower voice down on B and upper voice up on F 52% of the time")
need("B", r"its lower voice goes down on B, and its upper voice up on F, $52\%$ of the time", "bias as printed")
up_l, up_u = d14["probability_of_going_up_lower_voice"], d14["probability_of_going_up_upper_voice"]
true("B", all(abs(v - 0.5) > 1e-3 for v in list(up_l.values()) + list(up_u.values()))
     and max(up_l, key=lambda k: abs(up_l[k] - 0.5)) == "D" and max(up_u, key=lambda k: abs(up_u[k] - 0.5)) == "D"
     and abs(up_l["D"] + up_u["D"] - 1) < 1e-9, "best strategy: biased on every note, most on D, the two voices in opposite directions")
true("B", abs(up_l["B"] - (1 + means["lower"]["B"]) / 2) < 1e-6 and abs(up_u["F"] - up_on_f) < 1e-6, "E13 and E14 agree on the biases")
need("B", rf"most on D (${100 * up_l['D']:.1f}\%$ up for the lower voice, down for the upper)", "largest bias as printed")
need("B", rf"no quantum strategy exceeds ${up_at(c['certified_upper_bound'], 7):.7f}$. Of the", "certified bound for exact C major")
ns = d14["no_signalling_wins_at_most"]
true("B", ns["exact C major"] == "24/27" and ns["E3-E4 / C4-C5 under a twelfth"] == "25/31" and 24 / 27 > c["certified_upper_bound"],
     "no-signalling behaviours can win more than the quantum bounds (hence 'no quantum strategy')")
true("B", c["certified_upper_bound"] >= c["planar_strategy_value"], "bound above strategy")
gains = s["gain_in_percentage_points"]
g1 = 100 * (t9 - 23 / 27)
g2 = 100 * (s["unbiased_explicit_strategy_maximally_entangled_pair"] - t9)
g3 = 100 * (c["planar_strategy_value"] - s["unbiased_explicit_strategy_maximally_entangled_pair"])
need("B", rf"Of the ${g1 + g2 + g3:.2f}$ points gained over written plans, ${g1:.2f}$ come with the generic strategy unchanged, "
          rf"${g2:.2f}$ from re-tuning the angles and ${g3:.2f}$ from the bias", "where the gain comes from")
same("B", gains["generic strategy unchanged"], g1, "stored first part of the gain", 1e-9)
need("B", rf"(${100 * 23 / 27:.2f}\%$ against ${100 * c['planar_strategy_value']:.2f}\%$)", "exact C major in the abstract")
need("B", rf"the first two survive down to visibilities of about ${vis:.3f}$ and ${c['visibility_needed_for_an_advantage']:.3f}$",
     "visibilities for the generic game and exact C major, section 6")

# ----------------------------------------------------------------------------------------------------------
# Variants of the rules (Table 2) and the census
# ----------------------------------------------------------------------------------------------------------
circle = {1: "steps", 2: "fifths", 3: "thirds"}
table2 = [
    ("counterpoint rules", 7, {0, 2, 4, 5}, {0, 4}),
    ("parallel fifths allowed", 7, {0, 2, 4, 5}, {0}),
    ("parallel octaves allowed", 7, {0, 2, 4, 5}, {4}),
    ("all parallels allowed", 7, {0, 2, 4, 5}, set()),
    ("no parallels at all", 7, {0, 2, 4, 5}, {0, 2, 4, 5}),
    ("fourth added, perfect", 7, {0, 2, 3, 4, 5}, {0, 3, 4}),
    ("fourth added, imperfect", 7, {0, 2, 3, 4, 5}, {0, 4}),
    ("twelve pitch classes", 12, {0, 3, 4, 7, 8, 9}, {0, 7}),
]
stored = {(int(r["degrees"]), r["consonant"], r["perfect"]): r for r in rows("e12_variants.csv")}
variant_gain = {}
for name, nn, CC, PP in table2:
    cl = F(classical_wins_from_rules(nn, CC, PP), nn * len(CC))
    ent, sz = entangled_value(nn, CC, PP)
    gain = 100 * (ent - float(cl))
    variant_gain[name] = gain
    frac = "1" if cl == 1 else f"{cl.numerator}/{cl.denominator}"
    if gain > 1e-7:
        k = max(range(1, nn // 2 + 1), key=lambda j: sz[j])
        line = rf"{name} & ${frac}$ & ${ent:.4f}$ & ${gain:.2f}$ & {circle[k]}\\"
    else:
        true("A", abs(ent - float(cl)) < 1e-12 and abs(sz[0] - max(sz)) < 1e-12, f"{name}: no advantage, frequency 0 dominant")
        line = rf"{name} & ${frac}$ & ${frac}$ & $0$ & --\\"
    need("A", line, f"Table 2, row '{name}'")
    r = stored[(nn, " ".join(map(str, sorted(CC))), " ".join(map(str, sorted(PP))))]
    true("B", r["classical"] in (frac, frac + "/1") and abs(float(r["entangled"]) - ent) < 1e-6, f"stored row agrees: {name}")
need("A", rf"raises the gain from ${variant_gain['parallel octaves allowed']:.2f}$ to ${variant_gain['counterpoint rules']:.2f}$ points",
     "gain with and without the ban on parallel octaves")
need("A", r"the counterpoint system has none: $\kh(0)$ is dominant", "twelve pitch classes as printed")

total = sum(3 ** m - 1 for m in range(3, 13))
same("A", total, 797138, "number of labelled systems on 3 to 12 degrees")
need("A", r"Among all $797{,}138$ ways of labelling", "census size as printed")
chk = js("e12_checks.json")
true("B", chk["systems_classified"] == total and chk["criterion_contradicted_in"] == 0, "stored census: every system classified, criteria never contradicted")

census = []
for labels in itertools.product((0, 1, 2), repeat=7):
    CC = frozenset(d for d in range(7) if labels[d])
    PP = frozenset(d for d in range(7) if labels[d] == 2)
    if not CC:
        continue
    ent, sz = entangled_value(7, CC, PP)
    cl = float(classical_wins_from_profile(7, CC, PP)) / (7 * len(CC))
    canon = min((tuple(sorted((d + t) % 7 for d in CC)), tuple(sorted((d + t) % 7 for d in PP))) for t in range(7))
    census.append((CC, PP, ent - cl, sz, canon))
adv = [x for x in census if x[2] > 1e-9]
true("A", len(census) == 2186 and len(adv) == 1274, "seven degrees: 1274 of 2186 labelled systems have an advantage")
true("A", all((0 not in {k for k in range(7) if abs(sz[k] - max(sz)) < 1e-9}) == (gain > 1e-9) for _, _, gain, sz, _ in census),
     "seven degrees: an advantage exactly when frequency 0 is not dominant (Proposition 1(iii))")
games = {x[4] for x in census}
games_adv = {x[4] for x in adv}
cp_gain = value - 23 / 28
games_more = {x[4] for x in adv if x[2] > cp_gain + 1e-9}
need("A", rf"${len(adv)}$ of the ${len(census)}$ labellings have an advantage (Fig.~\ref{{fig:family}}d). Counting labellings that "
          rf"differ by a rotation of the interval labels (a renaming of the upper voice's notes) as one game, these are "
          rf"${len(games_adv)}$ of ${len(games)}$ games, and ${len(games_more)}$ of them gain more than the counterpoint system",
     "census on seven degrees")
true("A", (len(games), len(games_adv), len(games_more)) == (314, 182, 112), "314 games, 182 with an advantage, 112 gain more")
unison = [x for x in census if 0 in x[1]]
need("A", rf"Among the ${len(unison)}$ labellings whose unison is perfect, ${sum(x[2] > 1e-9 for x in unison)}$ have one",
     "systems whose unison is perfect")
by_circle, several = {1: 0, 2: 0, 3: 0}, 0
for _, _, gain, sz, _ in adv:
    dom = [k for k in (1, 2, 3) if abs(sz[k] - max(sz)) < 1e-9]
    several += len(dom) != 1
    by_circle[dom[0]] += 1
true("A", several == 0, "seven degrees: every system with an advantage has one dominant pair of frequencies")
need("A", rf"among the 1274 labellings with an advantage {by_circle[1]}, {by_circle[2]} and {by_circle[3]} have their optimum on each",
     "the three circles")
true("B", chk["seven_degrees"]["different_games_with_a_larger_gain"] == len(games_more)
     and chk["seven_degrees"]["different_games"] == len(games), "stored census on seven degrees agrees")
family = rows("e12_family_by_size.csv")
ce = e14["I_census"]
true("B", ce["systems"] == total and ce["with_an_advantage"] == sum(int(r["with an advantage"]) for r in family)
     and ce["proposition_1_as_printed_decides"] + ce["is_silent_on"] == total
     and set(ce["degrees_divisible_by_4"]) == {"4", "8", "12"} and ce["degrees_divisible_by_4"]["4"]["the printed proposition is silent on"] == 0
     and sum(ce["left_open_by_all_criteria_of_the_supplement"].values()) == sum(int(r["not decided by these criteria"]) for r in family),
     "census: E14 and the table of E12 agree; the printed proposition is silent only on 8 and 12 degrees")
tex_int = lambda v: f"{v:,}".replace(",", "{,}")                   # 421489 -> 421{,}489, as the paper writes it
need("B", rf"${tex_int(ce['with_an_advantage'])}$ have an advantage, by exact classical values", "systems with an advantage")
need("B", rf"as printed decides ${tex_int(ce['proposition_1_as_printed_decides'])}$ and is silent on ${tex_int(ce['is_silent_on'])}$, all on 8 "
          rf"or 12 degrees; the criteria of the supplement leave ${tex_int(sum(ce['left_open_by_all_criteria_of_the_supplement'].values()))}$ open",
     "what the printed proposition decides")
share = {int(r["degrees"]): float(r["share with an advantage (%)"]) for r in family}
true("B", round(share[7]) == 58 and sorted(share) == list(range(3, 13)), "Figure 2d: 3 to 12 degrees, 58% at seven")

forced = js("e12_diatonic.json")["forced_correlations_check"][0]
true("B", forced["value within this of the optimum"] == 0.001, "first row of the illustration is 0.001 short")
f14 = e14["F_forced_correlations"]["within_0.001_of_the_optimum"]
dev = {r["upper note above the lower"]: r for r in f14["by_interval"]}
key14 = "largest deviation within 0.001 of the optimum (solver value)"
asked_worst = max((r for r in dev.values() if r["asked by the referee"] == "yes"), key=lambda r: r[key14])
all_worst = max(dev.values(), key=lambda r: r[key14])
true("B", asked_worst["upper note above the lower"] == "fifth" and all_worst["asked by the referee"] == "no"
     and abs(all_worst[key14] - forced["largest deviation of a correlation from the forced value"]) < 5e-3,
     "largest deviations: on a fifth among the intervals asked, on an unasked pair overall (E12 and E14 agree)")
need("B", rf"a strategy within $0.001$ of the optimum can be off the forced value by ${asked_worst[key14]:.2f}$ in the correlation on a fifth, "
          rf"and by ${all_worst[key14]:.2f}$ on a pair that is never asked, while the whole gain is ${cp_gain:.3f}$",
     "how weak the statement is away from the optimum")
qf = e14["F_forced_correlations"]
true("B", qf["systems_added_by_C12_3_prime"] == 43364 and all(v["on an axis (no advantage, C12.2 (iv))"] + v["off the axes (an advantage; correlations forced by C12.3')"]
     == v["systems whose only dominant pair is the quarter frequency"] for v in qf["quarter_frequency"].values())
     and qf["examples_at_the_quarter_frequency"]["largest gain of the census (8 degrees)"]["largest_distance_from_the_forced_values_at_the_optimum"] < 1e-3,
     "the quarter frequency: counts, and forced correlations in the example with an advantage")
need("B", r"also holds for $k=n/4$ when there is an advantage", "the extension of Proposition 2, as printed")

# ----------------------------------------------------------------------------------------------------------
# Pitch ranges (stored results of E9 and E10)
# ----------------------------------------------------------------------------------------------------------
ao = js("e09_adjacent_octaves.json")
true("B", ao["classical_by_independent_brute_force"] == "26/35" and ao["largest_distance_between_the_voices_semitones"] == 24,
     "declared placement: 26/35, voices up to two octaves apart")
gain_declared = 100 * (ao["entangled_value_explicit_two_qubit_strategy"] - 26 / 35)
need("B", rf"the classical value is $26/35\approx{26 / 35:.4f}$ and an explicit two-qubit strategy wins "
          rf"${ao['entangled_value_explicit_two_qubit_strategy']:.4f}$, a gain of ${gain_declared:.2f}$ points", "declared placement without a limit")
q14 = e14["C_exactness"]["quoted_ranged_games"]["declared placement C3-C4 / C4-C5, no limit"]
true("B", q14["classical"] == "26/35" and abs(q14["exact_gain_percentage_points"] - gain_declared) < 1e-4, "declared placement: the gain is confirmed by an exact score")
by_limit = {int(r["semitones"]): r for r in rows("e10_adjacent_octaves_by_limit.csv")}
twelfth = by_limit[19]
true("B", float(twelfth["no-signalling wins (exact upper bound)"]) == float(twelfth["classical wins"]) and twelfth["entangled advantage"].startswith("none"),
     "declared placement under a twelfth: no-signalling value = classical value")
first_yes = min(sx for sx, r in by_limit.items() if r["entangled advantage"].startswith("yes"))
true("B", first_yes == 21 and all(r["entangled advantage"].startswith("yes") == (sx >= 21) for sx, r in by_limit.items()),
     "declared placement: an advantage exactly from 21 semitones")
need("B", "The advantage appears only when the limit is 21 semitones or more", "21 semitones as printed")
es = js("e10_summary.json")
tw, twc, twg = es["by_limit"]["perfect twelfth"], es["mirror_classes_by_limit"]["perfect twelfth"], es["different_games_at_most_by_limit"]["perfect twelfth"]
true("B", es["placements"] == 210 and all(v["classes"] == 120 for v in es["mirror_classes_by_limit"].values()), "210 placements, 120 mirror classes per limit")
b14 = e14["B_different_games"]["perfect twelfth"]
true("B", b14["different games at most (ordered signature)"] == twg["signatures"] and b14["mirror classes"] == 120
     and b14["verdicts of the shared signatures"] == ["no"], "E10 and E14 agree on the number of signatures; every coinciding game is an exact 'no'")
need("B", rf"searched 210 placements of two ranges under no limit, a twelfth and a tenth. Inverting the keyboard about D exchanges the voices "
          rf"and gives the same game, which leaves 120 mirror classes; some of these coincide as well, and under a twelfth the placements "
          rf"hold at most {twg['signatures']} different games", "the search as printed")
true("B", twc["yes"] == twg["with an advantage"] == b14["signatures with an advantage"]
     == b14["pairs (verticals, classical wins) among the signatures with an advantage"],
     "under a twelfth the games with an advantage are pairwise different (different numbers of verticals or classical values)")
need("B", rf"Under a twelfth an advantage was found in {tw['yes']} placements ({twg['with an advantage']} different games); {tw['no']} provably have none, "
          rf"and for the other {tw['below 1e-6']} any advantage is below $10^{{-6}}$", "verdicts under a twelfth")
true("B", tw["undecided"] == 0 and tw["yes"] + tw["no"] + tw["below 1e-6"] == 210, "the verdicts under a twelfth add up to 210")
bt = js("e10_best_under_twelfth.json")
true("B", bt["classical_by_independent_brute_force"] == "24/31" and bt["lower_voice"][0] == "E3" and bt["lower_voice"][-1] == "E4"
     and bt["upper_voice"][0] == "C4" and bt["upper_voice"][-1] == "C5", "best placement: E3-E4 under C4-C5, 24/31")
lead = bt["largest_gain_of_the_210_placements_under_a_twelfth"]
need("B", rf"$24/31\approx{24 / 31:.4f}$ against ${bt['entangled_value_explicit_strategy']:.4f}$ "
          rf"(${lead['leader_gain_percentage_points']:.2f}$ points; no quantum strategy exceeds ${up_at(bt['certified_upper_bound'], 7):.7f}$)",
     "best placement under a twelfth")
true("B", lead["proved"] and lead["largest_upper_bound_on_a_rival_gain_percentage_points"] < lead["leader_gain_percentage_points"]
     and lead["settled_by"]["not settled"] == 0 and F(lead["leader_gain_exact_lower_bound"]) > F(lead["largest_upper_bound_on_a_rival_gain_exact"]),
     "proved largest of the search under a twelfth, by a comparison of exact fractions")
also = es["positives_also_positive_without_a_limit"]["perfect twelfth"]
search = rows("e10_placement_search.csv")
key = lambda r: (r["notes per voice"], r["lower voice"], r["upper voice"])
no_limit = {key(r): r for r in search if r["limit"] == "none"}
pos12 = [r for r in search if r["limit"] == "perfect twelfth" and r["advantage"] == "yes"]
none_without = sum(no_limit[key(r)]["advantage"] == "no" for r in pos12)
true("B", len(pos12) == 12 and also == 5 and none_without == 7, "of the 12 placements, 7 have an exact 'no' without a limit")
need("B", "Seven of the 12 placements provably have no advantage without a limit", "as printed")
others = sorted(float(r["gain (percentage points)"]) for r in pos12)[:-1]
true("B", len(others) == 11 and abs(max(float(r["gain (percentage points)"]) for r in pos12) - 100 * (bt["entangled_value_explicit_strategy"] - 24 / 31)) < 1e-3,
     "the leader has the largest stored gain of the 12")
need("B", rf"the other eleven gain ${others[0]:.2f}$ to ${others[-1]:.2f}$ points", "gains of the other placements under a twelfth")
need("B", rf"{tw['no']} of 210 placements of two ranges under the textbook limit", "abstract: placements without an advantage")
gaps = (c["gap_between_certified_upper_bound_and_planar_strategy"], ao["gap_between_certified_upper_bound_and_strategy"],
        bt["gap_between_certified_upper_bound_and_strategy"])
true("B", all(0 <= x < 1e-6 for x in gaps), "Figure 1c: the three strategies without a closed form are within 1e-6 of an exact upper bound")
need("B", r"within $10^{-6}$ of an exact upper bound in the others", "caption of Figure 1, panel c")
need("B", rf"${100 * (value - 23 / 28):.2f}$ points in the generic game, ${g1 + g2 + g3:.2f}$ in exact C major and "
          rf"${lead['leader_gain_percentage_points']:.2f}$ in the best placement of the search under a twelfth; the placement declared in "
          rf"advance gains ${gain_declared:.2f}$ points without a limit and nothing under a twelfth", "section 6: the size of the advantage, game by game")
need("B", "the 210 placements searched under a limit of a twelfth", "caption of Figure 1, panel c")

# ----------------------------------------------------------------------------------------------------------
# The survey of 30 games, and repeated notes
# ----------------------------------------------------------------------------------------------------------
survey = [("ranged", r["pitch space"], r) for r in rows("e09_declared_family.csv")] + [("circle", r["scale"], r) for r in rows("e09_circle_family.csv")]


def verdict(r):
    if r["advantage"] == "True":
        return "yes"
    return "undecided" if r["decided by"].startswith("undecided") else "no"


counts = {v: sum(verdict(r) == v for _, _, r in survey) for v in ("yes", "no", "undecided")}
need("B", rf"In a survey of {len(survey)} games built from the same rules, {counts['yes']} have an advantage, {counts['no']} provably "
          rf"have none and {counts['undecided']} are undecided", "the survey")
need("B", rf"Most variants have none: {counts['no']} of the {len(survey)} games surveyed", "abstract: the survey")
undecided = sorted((name, r["rules"]) for _, name, r in survey if verdict(r) == "undecided")
true("B", undecided == [("chromatic", "stepwise, repeats allowed"), ("shared two octaves C3-C5", "strict (both voices must move)")],
     "the two undecided games")
need("B", "2 are undecided: the range C3--C5 shared by both voices when they must move and may leap, and the chromatic scale with repeated notes",
     "the two undecided games, as printed")
prog = e14["C_exactness"]["classical_value_from_an_integer_program"]
true("B", e14["C_exactness"]["search_recount_differences"] == 0 and e14["C_exactness"]["survey_recount_differences"] == 0
     and all(r["game"].startswith("shared two octaves C3-C5") and r["verdict reported"] in ("no", "undecided") for r in prog)
     and sum(r["verdict reported"] == "no" for r in prog) == 1 and all(r["the plan found wins"] == r["verticals"] for r in prog if r["verdict reported"] == "no"),
     "integer recounts agree everywhere; the integer program is used only for the shared range C3-C5 with leaps (one perfect plan, the rest undecided)")
need("B", "An integer program is used only for the shared range C3--C5 with leaps", "methods, as printed")
six = d14["the_six_games_of_the_survey_with_an_advantage"]
true("B", len(six) == 6 and all(v["exact_score_of_a_rational_strategy"] > F(v["classical"]) for v in six.values()),
     "each of the six games with an advantage has an exact score above an integer count")
yes = sorted((name, r["rules"]) for _, name, r in survey if verdict(r) == "yes")
true("B", yes == sorted([("diatonic, generic intervals", "stepwise"), ("diatonic, generic intervals", "stepwise, repeats allowed"),
                         ("major (every diatonic mode)", "stepwise"), ("major (every diatonic mode)", "stepwise, repeats allowed"),
                         ("separate octaves C3-C4 / C4-C5", "stepwise (both move by step)"),
                         ("separate octaves C3-C4 / C4-C5", "stepwise, repeats allowed")]),
     "the six: generic, exact C major and the ranged game, each with and without repeated notes")
leaps = [r for kind, _, r in survey if kind == "ranged" and r["rules"].startswith("base")]
true("B", len(leaps) == 3 and all(r["decided by"] == "perfect classical plan" for r in leaps), "leaps and repeats: a perfect written plan in all three ranges")
for scale in ("melodic minor", "harmonic minor", "harmonic major", "pentatonic", "whole tone", "octatonic"):
    rs = [r for kind, name, r in survey if name == scale]
    true("B", len(rs) == 2 and all(verdict(r) == "no" for r in rs), f"{scale}: no advantage, with and without repeats")
chrom = [r for kind, name, r in survey if name == "chromatic" and r["rules"] == "stepwise"]
true("B", len(chrom) == 1 and verdict(chrom[0]) == "no", "chromatic scale with semitone steps: no advantage")
rep = js("e13_structure.json")["D_repeated_notes"]
true("B", abs(rep["classical"] - 23 / 28) < 1e-15 and 0 <= rep["width_of_the_bracket"] < 4e-8
     and abs(rep["entangled_lower_bound_same_strategy"] - value) < 1e-13, "repeated notes: classical unchanged, entangled within 4e-8")
need("B", r"changes the entangled value by less than $4\times10^{-8}$, if at all", "repeated notes as printed")

# ----------------------------------------------------------------------------------------------------------
# A referee who asks fifths more often than sixths (recomputed here, in fractions)
# ----------------------------------------------------------------------------------------------------------
weight = {0: F(1, 4), 2: F(1, 4), 4: F(7, 20), 5: F(3, 20)}
best_unbalanced = max(sum(max(sum(weight[d] * move_wins(n, C, P, d, a[(u - d) % n], b) for d in C) for b in (1, -1)) for u in range(n)) / n
                      for a in plans)
true("A", best_unbalanced == F(17, 20), "fifths 35%, sixths 15%: written plans win 17/20")
ins = {d: int((d - 2) % n in C) for d in C}
outs = {d: int((d + 2) % n in C) for d in C}
c0_w = sum(weight[d] * (F(0 if d in P else 1, 2) + F(ins[d] + outs[d], 4)) for d in C)
B_w = sum(weight[d] * (ins[d] - outs[d]) for d in C)
# 560 (P(win) - c0) = sum_l sum_d 80 w_d kappa_d E(l, l + d) + 20 B (sum_l <a_l> - sum_u <b_u>) = <W, G> for the Gram matrix G of
# the state and the 14 observables; if Diag(y) - W is positive semidefinite and y >= 0 then <W, G> <= sum(y)
W = [[F(0)] * 15 for _ in range(15)]
for l in range(n):
    for d in C:
        i, j = 1 + l, 8 + (l + d) % n
        W[i][j] += 40 * weight[d] * kap[d]
        W[j][i] += 40 * weight[d] * kap[d]
    W[0][1 + l] = W[1 + l][0] = 10 * B_w
    W[0][8 + l] = W[8 + l][0] = -10 * B_w
y = [28] + [9] * 14


def psd(M):
    """Exact test for a symmetric matrix of fractions: symmetric elimination; a zero pivot needs a zero row."""
    M = [row[:] for row in M]
    for k in range(len(M)):
        if M[k][k] < 0 or (M[k][k] == 0 and any(M[k][j] != 0 for j in range(k + 1, len(M)))):
            return False
        if M[k][k] > 0:
            for i in range(k + 1, len(M)):
                f = M[i][k] / M[k][k]
                for j in range(k + 1, len(M)):
                    M[i][j] -= f * M[k][j]
    return True


slack = [[(y[i] if i == j else 0) - W[i][j] for j in range(15)] for i in range(15)]
true("A", psd(slack) and c0_w + F(sum(y), 560) == F(17, 20) and not psd([[-v for v in row] for row in slack]),
     "the same referee: an exactly checked first-level bound gives 17/20 for every quantum strategy")
need("A", r"if fifths are asked $35\%$ and sixths $15\%$ of the time (octaves and thirds $25\%$ each), written plans win $17/20$ and no "
          r"quantum strategy wins more", "the unbalanced referee, as printed")
ur = js("e14_third_review.json")["E_unbalanced_referee"]
true("B", ur["best_written_plan"] == "17/20" and ur["upper_bound_for_every_quantum_strategy"] == "17/20" and ur["multipliers_exactly_feasible"],
     "stored result for the unbalanced referee")

# ----------------------------------------------------------------------------------------------------------
# Tests, references
# ----------------------------------------------------------------------------------------------------------
tests = sum(p.read_text(encoding="utf-8").count("\ndef test_") for p in (ROOT / "tests").glob("test_*.py"))
need("B", rf"every result table and {tests} tests", "number of tests")

# bibliographic details as returned by Crossref on 4 and 5 December 2026 (volume, first page or article number, year)
crossref = {
    "10.1007/s00500-015-1835-x": r"Soft Comput.\ \textbf{21}, 1467 (2017)",
    "10.1109/CCC.2004.1313847": r"Proc.\ 19th IEEE Conf.\ on Computational Complexity, 236 (2004)",
    "10.1140/epjs/s11734-026-02577-4": r"Eur.\ Phys.\ J.\ Spec.\ Top.\ \textbf{235}, 10117 (2026)",
    "10.1103/PhysRevLett.111.240404": r"Phys.\ Rev.\ Lett.\ \textbf{111}, 240404 (2013)",
    "10.1007/BF00417500": r"Lett.\ Math.\ Phys.\ \textbf{4}, 93 (1980)",
    "10.1007/BF01663472": r"J.\ Soviet Math.\ \textbf{36}, 557 (1987)",
    "10.1088/1751-8113/47/42/424015": r"J.\ Phys.\ A \textbf{47}, 424015 (2014)",
    "10.1016/0003-4916(90)90339-P": r"Ann.\ Phys.\ \textbf{202}, 22 (1990)",
    "10.1103/PhysRevA.73.022110": r"Phys.\ Rev.\ A \textbf{73}, 022110 (2006)",
    "10.1103/PhysRevLett.113.240401": r"Phys.\ Rev.\ Lett.\ \textbf{113}, 240401 (2014)",
    "10.2307/843615": r"J.\ Music Theory \textbf{29}, 249 (1985)",
    "10.1088/1367-2630/18/3/035013": r"New J.\ Phys.\ \textbf{18}, 035013 (2016)",
    "10.1063/1.3652924": r"J.\ Math.\ Phys.\ \textbf{52}, 102202 (2011)",
    "10.1140/epjs/s11734-026-02609-z": r"Eur.\ Phys.\ J.\ Spec.\ Top.\ \textbf{235}, 10127 (2026)",
    "10.1103/PhysRevLett.134.070201": r"Phys.\ Rev.\ Lett.\ \textbf{134}, 070201 (2025)",
    "10.1103/PhysRevLett.108.100402": r"Phys.\ Rev.\ Lett.\ \textbf{108}, 100402 (2012)",
    "10.1007/978-3-319-11236-7": r"Springer (2015)",
    "10.1103/PhysRevLett.98.010401": r"Phys.\ Rev.\ Lett.\ \textbf{98}, 010401 (2007)",
    "10.1088/1367-2630/10/7/073013": r"New J.\ Phys.\ \textbf{10}, 073013 (2008)",
    "10.1088/1367-2630/14/1/013011": r"New J.\ Phys.\ \textbf{14}, 013011 (2012)",
    "10.2307/842856": r"J.\ Music Theory \textbf{3}, 298 (1959)",
    "10.1353/pnm.2006.0010": r"Perspect.\ New Music \textbf{44}(2), 114 (2006)",
    "10.1007/978-3-319-20603-5_22": r"LNCS 9110, 207 (2015)",
    "10.1080/17459737.2020.1777592": r"J.\ Math.\ Music \textbf{15}, 235 (2021)",
    "10.1007/978-3-031-13909-3": r"Springer (2022)",
    "10.1007/978-3-319-45581-5": r"Springer (2016)",
}
for doi, ref in crossref.items():
    ok = (rf"\jref{{{doi}}}{{{ref}}}" in TEX) or (rf"\jref{{{doi}}}{{in \emph{{Mathematics and Computation in Music}}, {ref}}}" in TEX)
    checks.append((ok, "B", f"reference {doi}", ref))
# Ostrev: the general characterisation is the arXiv preprint (the journal article of the same DOI family has another title)
need("B", r"The structure of optimal and nearly-optimal quantum strategies for non-local XOR games, "
          r"\href{https://arxiv.org/abs/1506.00607}{arXiv:1506.00607} (2015)", "Ostrev cited by the preprint's own title")
cited = set()
for chunk in TEX.split(r"\cite{")[1:]:
    cited.update(k.strip() for k in chunk.split("}")[0].split(","))
listed = {chunk.split("}")[0] for chunk in TEX.split(r"\bibitem{")[1:]}
true("B", cited == listed, f"every reference is cited and every citation is listed ({len(listed)} entries)")

# ----------------------------------------------------------------------------------------------------------
failed = [c for c in checks if not c[0]]
for part in ("A", "B"):
    some = [c for c in checks if c[1] == part]
    print(f"part {part}: {sum(c[0] for c in some)} of {len(some)} checks passed "
          + ("(recomputed here from the rules)" if part == "A" else "(against the result files)"))
for ok, part, why, detail in failed:
    print(f"FAILED [{part}] {why}\n        {detail}")
print("all %d checks passed" % len(checks) if not failed else "%d of %d checks FAILED" % (len(failed), len(checks)))
sys.exit(1 if failed else 0)
