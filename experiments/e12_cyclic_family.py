"""E12. Every stepwise game on a cyclic scale, in closed form: which consonance systems give entangled voices an advantage?

The diatonic game of E9 Part C is one member of a family: n scale degrees in a circle, a set C of consonant interval
classes, a subset P of perfect ones (qharmony/cyclic.py). PROOFS.md T12 solves the whole family: no term of the success
probability depends on one voice alone, so the entangled value is c0 + max_k |kappa^(k)| / |C|, a Fourier coefficient
of the rule's interval profile, reached with one maximally entangled qubit pair.

Part A  the closed form against direct computation: every system on 3 to 6 degrees and random ones on 7 to 10, with the
        game rebuilt from the rule text; exactly checked upper bounds on a sample
Part B  all systems on 3 to 12 degrees (797,138 games): exact classical value, entangled value, and whether the
        spectral criteria of the corollaries predict the advantage
Part C  named variants of the counterpoint rules on seven degrees and on twelve pitch classes
Part D  the diatonic optimum: frequency 2 orders the degrees by fifths; the optimal written plans are cuts of that
        circle (and which cuts are optimal); a semidefinite illustration that the optimal correlations are forced
Part E  the quarter-frequency case of C12.2 and two pairs of systems with the same Fourier sizes and different answers

Added after the first independent review; checked by the second (review2/), whose points are taken up here:
relabelled games are counted once, the rank counts ties, the three possible circles on seven degrees are counted,
all cuts are scored, and Part E is new.

Writes results/e12_checks.json, e12_family_by_size.csv, e12_seven_degrees.csv, e12_variants.csv, e12_diatonic.json,
e12_quarter_frequency.json
"""

import json
import pathlib
import sys
import time
import warnings
from fractions import Fraction

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")   # solver accuracy warnings; the bounds of Part A are checked in exact arithmetic
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

from qharmony import cyclic as cy  # noqa: E402
from qharmony import rulegame as rg  # noqa: E402

pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200, "display.max_colwidth", 70, "display.float_format", lambda x: f"{x:.4f}")
t0 = time.time()

# ------------------------------------------------------------------------------------------ Part A
Z, X, I2 = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(2)
BELL = np.array([1.0, 0.0, 0.0, 1.0]) / np.sqrt(2)


def born_value(g, lower, upper):
    """Success probability of the pair (|00> + |11>)/sqrt(2) measured with cos(t) Z + sin(t) X at the given angles
    (+1 = up), from explicit projectors and the game's own table of winning moves."""
    def projector(t, sign):
        return (I2 + sign * (np.cos(t) * Z + np.sin(t) * X)) / 2

    value = 0.0
    for l in range(g.nx):
        for u in range(g.ny):
            if g.pi[l, u] == 0:
                continue
            for a, sa in enumerate((1, -1)):
                for b, sb in enumerate((1, -1)):
                    if g.win[l, u, a, b] > 0:
                        value += g.pi[l, u] * float(BELL @ np.kron(projector(lower[l], sa), projector(upper[u], sb)) @ BELL)
    return value


def check(n, C, P):
    """Rebuild the game from the rule text and compare it with the closed form. Returns the four discrepancies."""
    g = cy.game(n, C, P)
    kappa, c0 = cy.coefficients(n, C, P)
    const, M, mA, mB = rg.xor_form(g)
    V = n * len(C)
    circulant = np.array([[float(kappa[(u - l) % n]) / V for u in range(n)] for l in range(n)])
    k, lower, upper = cy.strategy_angles(n, C, P)
    achieved = born_value(g, lower, upper)
    return (max(float(np.abs(mA).max()), float(np.abs(mB).max())),                       # single-voice coefficients
            max(float(np.abs(M - circulant).max()), abs(const - float(c0))),             # correlation matrix and constant
            abs(achieved - cy.entangled_value(n, C, P)),                                 # explicit strategy reaches the closed form
            abs(rg.classical_value(g)[0] - float(cy.classical_value(n, C, P))))          # classical value


worst = np.zeros(4)
n_checked = 0
for n in range(3, 7):
    for cmask in range(1, 2 ** n):
        C = cy.members(n, cmask)
        for psub in range(2 ** len(C)):
            P = [C[j] for j in range(len(C)) if psub >> j & 1]
            worst = np.maximum(worst, check(n, C, P))
            n_checked += 1
rng = np.random.default_rng(12)
n_random = 0
sample = []
while n_random < 200:
    n = int(rng.integers(7, 11))
    C = [d for d in range(n) if rng.random() < 0.55]
    if not C:
        continue
    P = [d for d in C if rng.random() < 0.45]
    worst = np.maximum(worst, check(n, C, P))
    n_random += 1
    if cy.entangled_value(n, C, P) - float(cy.classical_value(n, C, P)) > 1e-6 and len(sample) < 30:
        sample.append((n, C, P))
# upper bounds that do not use Tsirelson's theorem: the exactly checked bound of PROOFS.md P10
slack = []
for n, C, P in sample:
    cert = rg.certified_upper_bound(cy.game(n, C, P), "1")
    slack.append(float(cert["upper_exact"]) - cy.entangled_value(n, C, P))
checks = {
    "systems_checked_exhaustively_n_3_to_6": n_checked, "random_systems_checked_n_7_to_10": n_random,
    "largest_single_voice_coefficient": float(worst[0]), "largest_error_of_the_circulant_form": float(worst[1]),
    "largest_gap_between_explicit_strategy_and_closed_form": float(worst[2]), "largest_error_of_the_classical_value": float(worst[3]),
    "systems_with_an_exactly_checked_upper_bound": len(sample),
    "certified_upper_bound_minus_closed_form_min": float(min(slack)), "certified_upper_bound_minus_closed_form_max": float(max(slack)),
}
print("== Part A: the closed form against direct computation ==")
print(json.dumps(checks, indent=2), f"[{time.time() - t0:.0f} s]", flush=True)

# ------------------------------------------------------------------------------------------ Part B
def dominant_all(r):
    return r["spectrum"] >= r["spectrum"].max(axis=1)[:, None] - 1e-9


rows, seven, R = [], None, {}
single_pair = [0, 0]          # systems under the hypothesis of C12.3 (one dominant pair {k, n - k}, 2k of period >= 3); of these without an advantage
for n in range(3, 13):
    r = cy.classify(n)
    R[n] = r
    adv = r["gain"] > 1e-9
    v = cy.verdict_table(r)
    by_notes, by_notes_and_direction = cy.relabelling_classes(r), cy.relabelling_classes(r, inversion=True)
    dominant = r["spectrum"] >= r["spectrum"].max(axis=1)[:, None] - 1e-9
    first = dominant.argmax(axis=1)
    hypothesis = (dominant.sum(axis=1) == 2) & (first != 0) & (np.array([n // int(np.gcd(n, 2 * int(x))) for x in first]) >= 3)
    single_pair[0] += int(hypothesis.sum())
    single_pair[1] += int((hypothesis & ~adv).sum())
    i = int(np.argmax(r["gain"]))
    said_none = np.char.startswith(v.astype(str), "none")
    rows.append({
        "degrees": n, "systems": len(adv), "with an advantage": int(adv.sum()), "share with an advantage (%)": 100 * adv.mean(),
        "largest gain (percentage points)": 100 * r["gain"][i], "reached by C": " ".join(map(str, cy.members(n, r["C"][i]))),
        "and P": " ".join(map(str, cy.members(n, r["P"][i]))),
        "criterion says none": int(said_none.sum()), "of these with an advantage": int((said_none & adv).sum()),
        "criterion says advantage": int((v == "advantage").sum()), "of these without one": int(((v == "advantage") & ~adv).sum()),
        "not decided by these criteria": int((v == "not decided by these criteria").sum()),
        "of these with an advantage ": int(((v == "not decided by these criteria") & adv).sum()),
        "different games (notes relabelled)": int(by_notes.max() + 1), "of these with an advantage  ": int(len(np.unique(by_notes[adv]))),
        "different games (also read downwards)": int(by_notes_and_direction.max() + 1), "of these with an advantage   ": int(len(np.unique(by_notes_and_direction[adv]))),
        "smallest positive gain (percentage points)": 100 * r["gain"][adv].min() if adv.any() else np.nan,
    })
    if n == 7:
        std_index = int(np.flatnonzero((r["C"] == sum(1 << d for d in cy.DIATONIC[1])) & (r["P"] == sum(1 << d for d in cy.DIATONIC[2])))[0])
        g_std = r["gain"][std_index]
        class_gain = {}
        for c_, g_ in zip(by_notes, r["gain"]):
            class_gain[c_] = g_
        seven_facts = {
            "labelled_systems_with_a_larger_gain": int((r["gain"] > g_std + 1e-12).sum()),
            "labelled_systems_with_the_same_gain_itself_included": int((np.abs(r["gain"] - g_std) < 1e-12).sum()),
            "different_games": int(by_notes.max() + 1), "different_games_with_an_advantage": int(len(np.unique(by_notes[adv]))),
            "different_games_with_a_larger_gain": int(sum(g_ > g_std + 1e-12 for g_ in class_gain.values())),
            "different_games_with_the_same_gain_itself_included": int(sum(abs(g_ - g_std) < 1e-12 for g_ in class_gain.values())),
            "advantage_systems_by_dominant_frequency": {"1 (order of scale steps)": int((adv & dominant_all(r)[:, 1]).sum()),
                                                        "2 (order of fifths)": int((adv & dominant_all(r)[:, 2]).sum()),
                                                        "3 (order of thirds)": int((adv & dominant_all(r)[:, 3]).sum()),
                                                        "more than one pair": int((adv & (dominant_all(r).sum(axis=1) > 2)).sum())},
        }
        seven = pd.DataFrame({
            "consonant": [" ".join(map(str, cy.members(7, m))) for m in r["C"]], "perfect": [" ".join(map(str, cy.members(7, m))) for m in r["P"]],
            "verticals": 7 * r["size"], "classical wins": [str(Fraction(int(a), 4)) for a in r["classical_num"]], "classical": r["classical"],
            "entangled": r["entangled"], "gain (percentage points)": 100 * r["gain"],
            "dominant frequencies": [" ".join(str(k) for k in np.flatnonzero(s >= s.max() - 1e-9)) for s in r["spectrum"]], "criterion": v})
    print(f"  [{time.time() - t0:5.0f} s] {n} degrees: {len(adv)} systems, {int(adv.sum())} with an advantage", flush=True)
family = pd.DataFrame(rows)
family.to_csv(OUT / "e12_family_by_size.csv", index=False, float_format="%.6f")
seven.to_csv(OUT / "e12_seven_degrees.csv", index=False, float_format="%.6f")
print("\n== Part B: every consonance system on 3 to 12 degrees ==")
print(family.to_string(index=False))
criterion_failures = int(family["of these with an advantage"].sum() + family["of these without one"].sum())
print(f"systems in all: {int(family.systems.sum())}; cases in which a criterion of the corollaries is contradicted: {criterion_failures}")
print(f"systems with one dominant pair of frequencies whose double has period 3 or more (hypothesis of C12.3): {single_pair[0]}; without an advantage: {single_pair[1]}")
std = seven[(seven.consonant == "0 2 4 5") & (seven.perfect == "0 4")].iloc[0]
rank = int((seven["gain (percentage points)"] > std["gain (percentage points)"] + 1e-9).sum()) + 1
print(f"the counterpoint system on seven degrees: gain {std['gain (percentage points)']:.4f} points; {json.dumps(seven_facts)}")

# ------------------------------------------------------------------------------------------ Part C
VARIANTS = [
    (7, "counterpoint rules: thirds and sixths imperfect, octave and fifth perfect", (0, 2, 4, 5), (0, 4)),
    (7, "parallel fifths allowed (only the octave perfect)", (0, 2, 4, 5), (0,)),
    (7, "parallel octaves allowed (only the fifth perfect)", (0, 2, 4, 5), (4,)),
    (7, "all parallels allowed (no perfect consonance)", (0, 2, 4, 5), ()),
    (7, "no parallels at all (every consonance perfect)", (0, 2, 4, 5), (0, 2, 4, 5)),
    (7, "fourth also consonant, and perfect", (0, 2, 3, 4, 5), (0, 3, 4)),
    (7, "fourth also consonant, imperfect", (0, 2, 3, 4, 5), (0, 4)),
    (7, "no octaves or unisons: thirds, fifths, sixths", (2, 4, 5), (4,)),
    (7, "thirds and sixths only", (2, 5), ()),
    (12, "twelve pitch classes, semitone steps: counterpoint rules", (0, 3, 4, 7, 8, 9), (0, 7)),
    (12, "twelve pitch classes: fourth also consonant, and perfect", (0, 3, 4, 5, 7, 8, 9), (0, 5, 7)),
    (12, "twelve pitch classes: only the octave perfect", (0, 3, 4, 7, 8, 9), (0,)),
]
rows = []
for n, name, C, P in VARIANTS:
    kappa, c0 = cy.coefficients(n, C, P)
    cl = cy.classical_value(n, C, P)
    q = cy.entangled_value(n, C, P)
    spec = cy.spectrum(n, C, P)
    rows.append({"degrees": n, "rules": name, "consonant": " ".join(map(str, C)), "perfect": " ".join(map(str, P)), "verticals": n * len(C),
                 "classical": f"{cl.numerator}/{cl.denominator}", "classical value": float(cl), "entangled": q, "gain (percentage points)": 100 * (q - float(cl)),
                 "|kappa^(0)|": float(spec[0]), "largest |kappa^(k)|": float(spec.max()), "at k": " ".join(map(str, cy.dominant_frequencies(n, C, P))),
                 "criterion": cy.verdict(n, C, P), "kappa": " ".join(str(x) for x in kappa)})
variants = pd.DataFrame(rows)
variants.to_csv(OUT / "e12_variants.csv", index=False, float_format="%.6f")
print("\n== Part C: variants of the rules ==")
print(variants.drop(columns=["kappa", "consonant", "perfect"]).to_string(index=False))

# ------------------------------------------------------------------------------------------ Part D
n, C, P = cy.DIATONIC
NAMES = ["C", "D", "E", "F", "G", "A", "B"]
k, lower, upper = cy.strategy_angles(n, C, P)
phase = upper[0] - lower[0]
by_angle = sorted(range(7), key=lambda j: lower[j] % (2 * np.pi))
fifths = [(4 * m) % 7 for m in range(7)]                       # C G D A E B F: each a fifth (four scale steps) above the last
plans = cy.optimal_plans(n, C, P)
grid = np.linspace(0, 2 * np.pi, 7200, endpoint=False)


def cut(a, b):
    """A direction t0 with a_l = sign cos(t_l - t0) and b_u = sign cos(t_u - t0) for every degree, or None."""
    for t in grid:
        if all(np.sign(np.cos(lower[j] - t)) == a[j] for j in range(7)) and all(np.sign(np.cos(upper[j] - t)) == b[j] for j in range(7)):
            return float(t)
    return None


def changes(v):
    s = [v[j] for j in fifths]
    return sum(s[i] != s[(i + 1) % 7] for i in range(7))


listed = []
for a, b in plans:
    listed.append({"lower voice, in the order C G D A E B F": "".join("+" if a[j] > 0 else "-" for j in fifths),
                   "upper voice": "".join("+" if b[j] > 0 else "-" for j in fifths),
                   "sign changes around the circle (lower, upper)": [changes(a), changes(b)], "degrees going up (lower, upper)": [sum(x > 0 for x in a), sum(x > 0 for x in b)],
                   "upper is the opposite of lower": all(b[j] == -a[j] for j in range(7)), "cut direction (degrees)": None if cut(a, b) is None else round(np.degrees(cut(a, b)), 2)})
kap4 = np.array([int(4 * x) for x in cy.coefficients(n, C, P)[0]])
c0_4 = int(4 * cy.coefficients(n, C, P)[1] * len(C))                             # 4 |C| c0, an integer


def plan_wins(a, b):
    """Verticals won by a pair of written plans (exact integers)."""
    return (n * c0_4 + sum(int(kap4[(u - l) % n]) * a[l] * b[u] for l in range(n) for u in range(n))) // 4


cuts = {}
for t in np.linspace(0, 2 * np.pi, 72001)[:-1]:
    ca, cb = np.cos(np.array(lower) - t), np.cos(np.array(upper) - t)
    if min(np.abs(ca).min(), np.abs(cb).min()) < 1e-9:
        continue
    a_, b_ = tuple(int(x) for x in np.sign(ca)), tuple(int(x) for x in np.sign(cb))
    cuts[a_, b_] = plan_wins(a_, b_)
cut_wins = {}
for w_ in cuts.values():
    cut_wins[w_] = cut_wins.get(w_, 0) + 1
best_plan_wins = plan_wins(*plans[0])
diatonic = {
    "cuts_of_the_entangled_strategy_by_one_direction": len(cuts), "verticals_won_by_those_cuts": {str(k_): v_ for k_, v_ in sorted(cut_wins.items(), reverse=True)},
    "optimal_plans_that_are_cuts": int(sum((tuple(a), tuple(b)) in cuts for a, b in plans)), "verticals_won_by_an_optimal_plan": int(best_plan_wins),
    "fourier_sizes_k_0_to_3": [float(x) for x in cy.spectrum(n, C, P)[:4]],
    "dominant_frequency": int(k), "angle_per_scale_step_degrees": float(np.degrees(2 * np.pi * k / 7)),
    "angle_per_fifth_degrees": float(np.degrees((2 * np.pi * k * 4 / 7) % (2 * np.pi))),
    "degrees_in_order_of_measurement_angle": [NAMES[j] for j in by_angle],
    "that_order_is_the_circle_of_fifths": by_angle == fifths,
    "upper_voice_turned_by_degrees": float(np.degrees(phase % (2 * np.pi))),
    "optimal_written_plans": len(plans),
    "all_are_two_arcs_on_the_circle_of_fifths": all(p["sign changes around the circle (lower, upper)"] == [2, 2] for p in listed),
    "all_have_the_upper_voice_opposite_to_the_lower": all(p["upper is the opposite of lower"] for p in listed),
    "all_are_cuts_of_the_entangled_strategy_by_one_direction": all(p["cut direction (degrees)"] is not None for p in listed),
    "arc_sizes": sorted({tuple(sorted(p["degrees going up (lower, upper)"])) for p in listed}),
    "plans": listed,
    "gap_to_the_second_largest_fourier_coefficient": float(np.sort(cy.spectrum(n, C, P))[-1] - np.sort(cy.spectrum(n, C, P))[-3]),
}

# Are the optimal correlations forced (C12.3)? A route that does not use the proof: over ALL Gram matrices of 14 unit
# vectors (which contain every entangled strategy) whose game value is within `slack` of the optimum, push each of the
# 49 correlations E(l, u) up and down as far as it will go. If the correlations are forced, the range must close as the
# slack goes to zero. A failed solve can only hide part of a range, so failures are counted.
import cvxpy as cvx  # noqa: E402

kap = np.array([float(x) for x in cy.coefficients(n, C, P)[0]])
Kmat = np.array([[kap[(u - l) % n] for u in range(n)] for l in range(n)])
gamma = np.angle((kap * np.exp(2j * np.pi * k * np.arange(n) / n)).sum())
forced = np.array([[np.cos(2 * np.pi * k * (u - l) / n - gamma) for u in range(n)] for l in range(n)])
Gram = cvx.Variable((2 * n, 2 * n), PSD=True)
slack_par, sign_par, pick = cvx.Parameter(nonneg=True), cvx.Parameter(), cvx.Parameter((n, n))
program = cvx.Problem(cvx.Maximize(sign_par * cvx.sum(cvx.multiply(pick, Gram[:n, n:]))),
                      [cvx.diag(Gram) == 1, cvx.sum(cvx.multiply(Kmat, Gram[:n, n:])) >= n * cy.spectrum(n, C, P).max() - slack_par])
closing = []
for slack in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7):
    slack_par.value = slack * n * len(C)                       # from win probability to the units of the correlation sum
    widest, failed = 0.0, 0
    for l in range(n):
        for u in range(n):
            one = np.zeros((n, n))
            one[l, u] = 1.0
            pick.value = one
            for direction in (1.0, -1.0):
                sign_par.value = direction
                try:
                    program.solve(solver="CLARABEL")
                    if program.status not in ("optimal", "optimal_inaccurate"):
                        raise ValueError(program.status)
                    widest = max(widest, abs(float(Gram.value[l, n + u]) - forced[l, u]))
                except Exception:
                    failed += 1
    closing.append({"value within this of the optimum": slack, "largest deviation of a correlation from the forced value": widest,
                    "deviation / sqrt(slack)": widest / np.sqrt(slack), "solves that failed (of 98)": failed})
diatonic["forced_correlations_check"] = closing
(OUT / "e12_diatonic.json").write_text(json.dumps(diatonic, indent=2))
print("\n== Part D: the diatonic optimum ==")
print(json.dumps({k_: v_ for k_, v_ in diatonic.items() if k_ not in ("plans", "forced_correlations_check")}, indent=2))
print(pd.DataFrame(closing).to_string(index=False))
print(pd.DataFrame(listed).to_string(index=False))

# ------------------------------------------------------------------------------------------ Part E
# C12.2 (iv): when n/4 and 3n/4 are the only dominant frequencies, a written plan is optimal exactly when kappa^(n/4)
# is real or purely imaginary. Checked on every such system for n = 8 and 12 against the exact classical values.
quarter = {}
for n_ in (8, 12):
    r = R[n_]
    dom = dominant_all(r)
    only = dom[:, n_ // 4] & dom[:, 3 * n_ // 4] & (dom.sum(axis=1) == 2)
    re = r["kappa4"][:, 0::4].sum(axis=1) - r["kappa4"][:, 2::4].sum(axis=1)
    im = r["kappa4"][:, 1::4].sum(axis=1) - r["kappa4"][:, 3::4].sum(axis=1)
    on_axis = (re == 0) | (im == 0)
    adv = r["gain"] > 1e-9
    quarter[str(n_)] = {"systems_with_only_n/4_and_3n/4_dominant": int(only.sum()), "of_these_on_an_axis": int((only & on_axis).sum()),
                        "on_an_axis_with_an_advantage": int((only & on_axis & adv).sum()), "off_the_axes": int((only & ~on_axis).sum()),
                        "off_the_axes_without_an_advantage": int((only & ~on_axis & ~adv).sum())}


def witness(n_, sign):
    """A system of the second review (Astra): three copies of the word perfect, imperfect, perfect, perfect, imperfect,
    imperfect on an otherwise empty circle, starting at 3 + sign * s for s = 1, n/3, 2n/3."""
    word = np.zeros(n_, dtype=int)
    for shift in (1, n_ // 3, 2 * n_ // 3):
        for i_, label in enumerate((2, 1, 2, 2, 1, 1)):
            word[(3 + i_ + sign * shift) % n_] = label
    return [int(d) for d in np.flatnonzero(word > 0)], [int(d) for d in np.flatnonzero(word == 2)]


pairs = []
for n_ in (36, 48):
    info = []
    for sign in (1, -1):
        C_, P_ = witness(n_, sign)
        k4 = np.array([int(4 * x) for x in cy.coefficients(n_, C_, P_)[0]])
        info.append({"C": C_, "P": P_, "autocorrelation_of_4_kappa": [int(k4 @ np.roll(k4, j)) for j in range(n_)],
                     "dominant_frequencies": cy.dominant_frequencies(n_, C_, P_), "4_kappa^(n/4)": list(cy.quarter_coefficient(n_, C_, P_)),
                     "largest_size": float(cy.spectrum(n_, C_, P_).max()), "verdict": cy.verdict(n_, C_, P_)})
    pairs.append({"degrees": n_, "same_autocorrelation_hence_same_Fourier_sizes_at_every_frequency": info[0]["autocorrelation_of_4_kappa"] == info[1]["autocorrelation_of_4_kappa"],
                  "first": {k_: v_ for k_, v_ in info[0].items() if k_ != "autocorrelation_of_4_kappa"},
                  "second": {k_: v_ for k_, v_ in info[1].items() if k_ != "autocorrelation_of_4_kappa"}})
quarter["same_sizes_different_answers"] = pairs
(OUT / "e12_quarter_frequency.json").write_text(json.dumps(quarter, indent=2))
print("\n== Part E: the quarter frequency ==")
print(json.dumps({k_: v_ for k_, v_ in quarter.items() if k_ != "same_sizes_different_answers"}, indent=2))
for pr in pairs:
    print(f"n = {pr['degrees']}: same Fourier sizes: {pr['same_autocorrelation_hence_same_Fourier_sizes_at_every_frequency']}; "
          f"first {pr['first']['4_kappa^(n/4)']} -> {pr['first']['verdict']}; second {pr['second']['4_kappa^(n/4)']} -> {pr['second']['verdict']}")

checks.update({"seven_degrees": seven_facts,
               "systems_classified": int(family.systems.sum()), "criterion_contradicted_in": criterion_failures,
               "systems_under_the_hypothesis_of_C12_3": single_pair[0], "of_these_without_an_advantage": single_pair[1],
               "counterpoint_system_rank_among_seven_degree_systems_with_an_advantage": rank,
               "seven_degree_systems_with_an_advantage": int((seven["gain (percentage points)"] > 1e-7).sum())})
(OUT / "e12_checks.json").write_text(json.dumps(checks, indent=2))
print(f"\n[{time.time() - t0:.0f} s]")
