"""E13. What the game is made of. Added after the second review; recomputed by both third reviewers (review3/), whose
corrections to the wording are included below. The numbers are unchanged; E14 holds the checks made in answer to them.

A. The odd cycle game inside the counterpoint game. With parallel octaves allowed (the octave counted as imperfect),
   the expected score of the diatonic stepwise game is an affine function of the score in the odd cycle game on seven
   vertices (Cleve, Hoyer, Toner and Watrous 2004): P(win) = 5/8 + omega/4. An identity between expected scores, not
   between the games. The ban on parallel octaves adds one more term, and that term moves the optimum from the circle
   of thirds to the circle of fifths. Checked exactly on all 2^14 pairs of written plans (both sides are affine, and
   the plans span the behaviours without signalling affinely).
B. Scope of the family theorem (PROOFS.md section 8). (1) T12(b) and the criteria hold for any real profile, not only
   for those that come from rules: random profiles against brute force. (2) A referee who weights the interval classes
   keeps the closed form exactly when the weights are balanced; for the counterpoint system that means fifths and
   sixths equally likely.
C. Exact C major. The single-voice terms no longer cancel: the game pays the lower voice for leaning up on C and down
   on B, and the upper voice for leaning up on F and down on E. Strategies with unbiased answers cannot collect that:
   their best score is bracketed by an explicit maximally entangled strategy and an upper bound checked in exact
   arithmetic, and it lies below the best strategy known. The same for every strategy in which the voices measure a
   maximally entangled qubit pair, whichever notes get fixed answers (16,384 choices of notes, each bounded in exact
   arithmetic with the fixed answers optimised).
D. Repeated notes in the generic game: the entangled value with 'stay' also allowed, by an exactly checked bound.
E. Exact algebra and two facts about the census: L^2 = 1/8 + cos^4(pi/7); the share of systems with an advantage
   among those whose unison is perfect; the largest gain of the census is the CHSH ratio.

Writes results/e13_structure.json, results/e13_cmajor_unbiased_strategy.json, results/e13_perfect_unison.csv
"""

import itertools
import json
import math
import pathlib
import sys
import time
import warnings
from fractions import Fraction

import cvxpy as cvx
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"

from qharmony import cyclic as cy  # noqa: E402
from qharmony import rulegame as rg  # noqa: E402

warnings.filterwarnings("ignore", message="Solution may be inaccurate")
t0 = time.time()
out = {}
n, C = 7, (0, 2, 4, 5)

# ------------------------------------------------------------------ A. the odd cycle game inside the game
print("== A. The odd cycle game inside the counterpoint game ==")
systems = {"counterpoint rules": (0, 4), "parallel octaves allowed": (4,), "parallel fifths allowed": (0,)}
partA = {}
for name, P in systems.items():
    kap, c0 = cy.coefficients(n, C, P)
    partA[name] = {"kappa": [str(x) for x in kap], "c0": str(c0), "classical": str(cy.classical_value(n, C, P)),
                   "entangled": float(cy.entangled_value(n, C, P)), "dominant_frequencies": [int(k) for k in cy.dominant_frequencies(n, C, P)]}
    print(f"  {name}: kappa = {partA[name]['kappa']}, c0 = {c0}, classical {partA[name]['classical']}, entangled {partA[name]['entangled']:.10f}, dominant {partA[name]['dominant_frequencies']}")
odd_classical = Fraction(5, 8) + Fraction(13, 14) / 4            # the odd cycle game on 7 vertices: 1 - 1/14 and cos^2(pi/28)
odd_quantum = 5 / 8 + math.cos(math.pi / 28) ** 2 / 4
assert cy.classical_value(n, C, (4,)) == odd_classical == Fraction(6, 7)
assert abs(float(cy.entangled_value(n, C, (4,))) - odd_quantum) < 1e-12

# the identities, on every pair of written plans; they are linear in the behaviour, and written plans span the
# behaviours without signalling, so they hold for all of those
win = {name: cy.game(n, C, P).win for name, P in systems.items()}          # each game rebuilt from the rule text
checked = 0
worst = 0
for a in itertools.product((1, -1), repeat=n):
    for b in itertools.product((1, -1), repeat=n):
        satisfied = sum(a[l] == b[(l + 5) % n] for l in range(n)) + sum(a[l] != b[(l + 4) % n] for l in range(n))   # odd cycle game
        octaves = sum(a[l] * b[l] for l in range(n))
        wins = {name: int(sum(w[l, (l + d) % n, (1 - a[l]) // 2, (1 - b[(l + d) % n]) // 2] for l in range(n) for d in C)) for name, w in win.items()}
        assert 2 * wins["parallel octaves allowed"] == 35 + satisfied                 # 28 P = 28 (5/8 + omega/4), omega = satisfied/14
        assert 2 * wins["counterpoint rules"] == 28 + satisfied - octaves             # 28 P = 28 (1/2 + omega/4 - Ebar/8)
        assert satisfied % 2 == 1                                                      # an odd cycle: never all 14
        worst = max(worst, satisfied)
        checked += 1
print(f"  identities checked on {checked} pairs of written plans; the odd cycle game is satisfied on at most {worst} of 14 questions")
w = np.exp(2j * np.pi / n)
terms = {}
for k in (1, 2, 3):
    octave, cycle = -0.5, (w ** (5 * k) - w ** (4 * k)) / 4
    terms[k] = {"size_of_the_odd_cycle_term": float(abs(cycle)), "angle_between_the_two_terms_degrees": float(abs(np.degrees(np.angle(cycle / octave)))),
                "size_of_the_sum": float(abs(octave + cycle))}
    assert abs(abs(cycle) - 0.5 * math.sin(math.pi * k / n)) < 1e-12
assert abs(terms[2]["angle_between_the_two_terms_degrees"] - 180 / 14) < 1e-9 and abs(terms[3]["angle_between_the_two_terms_degrees"] - 9 * 180 / 14) < 1e-9
print("  octave term -1/2 against the odd cycle term, by frequency:", {k: {a: round(b, 4) for a, b in v.items()} for k, v in terms.items()})
partA.update({"odd_cycle_game_on_7": {"classical": "13/14", "entangled": math.cos(math.pi / 28) ** 2},
              "parallel_octaves_allowed_equals_5_8_plus_omega_over_4": True,
              "counterpoint_equals_1_2_plus_omega_over_4_minus_octave_correlation_over_8": True,
              "pairs_of_written_plans_checked": checked, "largest_number_of_odd_cycle_questions_satisfied": worst,
              "octave_term_against_odd_cycle_term_by_frequency": terms,
              "gain_percentage_points": {name: 100 * (partA[name]["entangled"] - float(Fraction(partA[name]["classical"]))) for name in systems}})
out["A_odd_cycle"] = partA

# ------------------------------------------------------------------ B. scope: any real profile; other referees
print("\n== B. Any real profile, and other referees ==")


def classical_bias(kappa):
    """max over sign vectors of a^T K b, K[l, u] = kappa[u - l]: every plan of one voice, best reply of the other"""
    m = len(kappa)
    K = np.array([[kappa[(u - l) % m] for u in range(m)] for l in range(m)], dtype=float)
    signs = np.array(list(itertools.product((1.0, -1.0), repeat=m)))
    return float(np.abs(signs @ K).sum(axis=1).max())


def shortcut(kappa, tol=1e-9):
    """C12.1 (i), (ii), C12.2 (i) to (iv) and C12.3 for an arbitrary real profile: 'none', 'advantage' or 'open'."""
    m = len(kappa)
    spec = np.array([sum(kappa[d] * np.exp(2j * np.pi * k * d / m) for d in range(m)) for k in range(m)])
    size = np.abs(spec)
    D = {k for k in range(m) if size[k] >= size.max() - tol}
    if 0 in D or (m % 2 == 0 and m // 2 in D):
        return "none"
    if m % 2 == 1 or m % 4 == 2:
        return "advantage"
    q = m // 4
    if D == {q, 3 * q}:
        return "none" if min(abs(spec[q].real), abs(spec[q].imag)) < tol else "advantage"
    if m % 8 == 4 and not (D & {0, q, 2 * q, 3 * q}):
        return "advantage"
    if len(D) == 2 and m // math.gcd(m, 2 * min(D)) >= 3:
        return "advantage"
    return "open"


rng = np.random.default_rng(7)
tally, contradictions = {}, 0
for m in range(3, 13):
    for trial in range(300 if m <= 10 else 120):
        kind = trial % 3
        if kind == 0:
            kappa = rng.integers(-2, 3, size=m).astype(float)                                   # small integers: many exact ties
        elif kind == 1:
            kappa = (rng.integers(-1, 2, size=m) * rng.integers(0, 2, size=m)).astype(float)    # sparse signs
        else:
            kappa = rng.normal(size=m)                                                          # generic
        if not np.any(kappa):
            continue
        quantum = m * max(abs(sum(kappa[d] * np.exp(2j * np.pi * k * d / m) for d in range(m))) for k in range(m))
        classical = classical_bias(kappa)
        assert classical <= quantum + 1e-9
        advantage = quantum - classical > 1e-7
        v = shortcut(kappa)
        tally[(m, v, bool(advantage))] = tally.get((m, v, bool(advantage)), 0) + 1
        contradictions += (v == "none" and advantage) or (v == "advantage" and not advantage)
profiles = sum(tally.values())
print(f"  {profiles} random real profiles on 3 to 12 points: criteria contradicted in {contradictions}")
assert contradictions == 0

# a referee who weights the interval classes: pi[d] for d in C, lower degree uniform
generic = rg.circle_game(generic=True)
kap, c0 = cy.coefficients(n, C, (0, 4))
kap = np.array([float(x) for x in kap])
flags = {0: (0, 1, 1), 2: (1, 1, 1), 4: (0, 1, 0), 5: (1, 0, 1)}          # d: (s_d, i_d, o_d) for the counterpoint system


def correlation_value(M):
    """max sum M[l, u] x_l . y_u over unit vectors: the largest correlation part of any entangled strategy"""
    G = cvx.Variable((2 * n, 2 * n), PSD=True)
    prob = cvx.Problem(cvx.Maximize(cvx.sum(cvx.multiply(M, G[:n, n:]))), [cvx.diag(G) == 1])
    prob.solve(solver="CLARABEL")
    return float(prob.value)


referees = {"uniform": {0: 1 / 4, 2: 1 / 4, 4: 1 / 4, 5: 1 / 4},
            "fifths and sixths only": {0: 0.0, 2: 0.0, 4: 1 / 2, 5: 1 / 2},
            "octaves three times as often": {0: 1 / 2, 2: 1 / 6, 4: 1 / 6, 5: 1 / 6},
            "no thirds, octaves rare": {0: 0.1, 2: 0.0, 4: 0.45, 5: 0.45},
            "more fifths than sixths (not balanced)": {0: 1 / 4, 2: 1 / 4, 4: 0.35, 5: 0.15}}
partB = {}
for name, pi in referees.items():
    P = np.zeros((n, n))
    for l in range(n):
        for d in C:
            P[l, (l + d) % n] = pi[d] / n
    g = rg.Game(P, generic.win, dict(generic.labels))
    const, M, mA, mB = rg.xor_form(g)
    balance = sum(pi[d] * (flags[d][1] - flags[d][2]) for d in C)                 # B = sum_d pi_d (i_d - o_d) = pi_fifth - pi_sixth
    c0_pi = sum(pi[d] * (flags[d][0] / 2 + (flags[d][1] + flags[d][2]) / 4) for d in C)
    assert abs(const - c0_pi) < 1e-12
    assert np.allclose(mA, balance / (4 * n)) and np.allclose(mB, -balance / (4 * n))      # the single-voice term (B/4)(m - m')
    formula = c0_pi + max(abs(sum(pi[d] * kap[d] * w ** (k * d) for d in C)) for k in range(n))
    row = {"weights": {str(d): pi[d] for d in C}, "balance_B": balance, "c0": c0_pi, "closed_form_if_balanced": formula}
    if abs(balance) < 1e-12:
        sdp = const + correlation_value(M)
        assert abs(sdp - formula) < 2e-6, (name, sdp, formula)
        signs = np.array(list(itertools.product((1.0, -1.0), repeat=n)))
        classical = const + float(np.abs(signs @ M).sum(axis=1).max())           # every plan of the lower voice, best reply of the upper
        row.update({"semidefinite_value": sdp, "classical": classical})
    partB[name] = row
    print(f"  {name}: B = {balance:+.3f}, c0 = {c0_pi:.4f}, closed form {formula:.6f}" + (f", semidefinite program {row['semidefinite_value']:.6f}, classical {row['classical']:.6f}" if "classical" in row else " (does not apply: a single-voice term remains)"))
assert abs(partB["fifths and sixths only"]["closed_form_if_balanced"] - (1 / 4 + math.cos(math.pi / 28) ** 2 / 2)) < 1e-12     # the odd cycle game itself
assert abs(partB["fifths and sixths only"]["classical"] - 5 / 7) < 1e-12
out["B_scope"] = {"random_real_profiles": profiles, "criteria_contradicted": contradictions,
                  "by_size_verdict_advantage": {f"{m} {v} {'advantage' if a else 'none'}": c for (m, v, a), c in sorted(tally.items())},
                  "referees": partB}

# ------------------------------------------------------------------ C. exact C major
print("\n== C. Exact C major: what biased answers are worth ==")
cmajor = rg.circle_game(generic=False)
V = cmajor.labels["verticals"]
const, M, mA, mB = rg.xor_form(cmajor)
N = np.rint(4 * V * M).astype(int)                       # wins = 17 + (1/4) sum N[l,u] a_l b_u + (1/4)(nA . a + nB . b)
nA, nB = np.rint(4 * V * mA).astype(int), np.rint(4 * V * mB).astype(int)
assert np.allclose(N, 4 * V * M) and np.allclose(nA, 4 * V * mA) and np.allclose(nB, 4 * V * mB) and abs(const * V - 17) < 1e-9
assert nA.tolist() == [1, 0, 0, 0, 0, 0, -1] and nB.tolist() == [0, 0, -1, 1, 0, 0, 0]
Ngen = np.rint(4 * 28 * rg.xor_form(generic)[1]).astype(int)
changed = [(int(l), int(u), int(Ngen[l, u]), int(N[l, u])) for l in range(n) for u in range(n) if Ngen[l, u] != N[l, u]]
assert changed == [(0, 2, 0, 1), (6, 3, -1, 0)]
names = "C D E F G A B".split()
print("  single-voice terms (x 1/4): lower voice", {names[i]: int(v) for i, v in enumerate(nA) if v}, "upper voice", {names[i]: int(v) for i, v in enumerate(nB) if v})
print("  correlation coefficients that differ from the generic game (lower, upper, generic, C major):", [(names[l], names[u], a, b) for l, u, a, b in changed])


certified_correlation_bound = rg.correlation_bound_exact      # exact weak-duality bound on the correlation part (PROOFS.md T9')

U, sdp_value, Gram = certified_correlation_bound(N)
unbiased_upper = (Fraction(17) + U / 4) / V
vals, vecs = np.linalg.eigh(Gram)
plane = vecs[:, -2:] * np.sqrt(vals[-2:])
angles = np.arctan2(plane[:, 1], plane[:, 0])
unbiased_strategy = rg.planar_value(cmajor, math.pi / 4, list(angles[:n]), list(angles[n:]))      # an explicit maximally entangled pair
c9 = json.loads((OUT / "e09_cmajor.json").read_text())
best, classical9, inherited = c9["planar_strategy_value"], c9["classical_value"], c9["inherited_strategy_value"]
assert unbiased_strategy <= float(unbiased_upper) < best
print(f"  unbiased answers: an explicit maximally entangled qubit pair wins {unbiased_strategy:.10f}; no strategy with unbiased answers wins more than {float(unbiased_upper):.10f} (exact check)")
print(f"  best strategy known {best:.10f}: biased answers add at least {best - float(unbiased_upper):.7f}")
(OUT / "e13_cmajor_unbiased_strategy.json").write_text(json.dumps({
    "game": "exact C major, stepwise, 27 verticals", "state": "(|00> + |11>)/sqrt(2)", "value": unbiased_strategy,
    "angles_lower_voice": [float(x) for x in angles[:n]], "angles_upper_voice": [float(x) for x in angles[n:]],
    "note": "the voice on scale degree i (C = 0) measures cos(t_i) Z + sin(t_i) X; +1 means one step up. Every answer is unbiased."}, indent=1))

# the best strategy known: where does it lean?
st = json.loads((ROOT / "qharmony" / "data" / "cmajor_planar_strategy.json").read_text())
lean = math.cos(2 * st["state_angle"])
mean_lower = [lean * math.cos(t) for t in st["angles_A"]]
mean_upper = [lean * math.cos(t) for t in st["angles_B"]]
assert abs(rg.planar_value(cmajor, st["state_angle"], st["angles_A"], st["angles_B"]) - best) < 1e-6
from_bias = (sum(nA[i] * mean_lower[i] for i in range(n)) + sum(nB[i] * mean_upper[i] for i in range(n))) / (4 * V)
print("  the best strategy known leans: lower voice", {names[i]: round(v, 4) for i, v in enumerate(mean_lower)}, "upper voice", {names[i]: round(v, 4) for i, v in enumerate(mean_upper)})
print(f"  of its score, {from_bias:.6f} comes from the single-voice terms")
assert mean_lower[6] < -0.03 and mean_upper[3] > 0.03          # B leans down, F leans up: the notes of the missing fifth

# every strategy on a maximally entangled qubit pair: each measurement is trivial (a fixed answer) or unbiased.
# For each of the 2^7 x 2^7 patterns of fixed answers: fixed against fixed is a written plan on those notes (exact
# enumeration), unbiased against unbiased is a correlation problem (exact bound), and fixed against unbiased is zero.
tc = time.time()
subsets = [tuple(i for i in range(n) if (m >> i) & 1) for m in range(2 ** n)]
block = {}
largest_with_a_fixed_answer, pattern_of_largest, margins = Fraction(0), None, 0
for SA in subsets:
    FA = [i for i in range(n) if i not in SA]
    signs_A = list(itertools.product((1, -1), repeat=len(SA)))
    for SB in subsets:
        FB = [i for i in range(n) if i not in SB]
        if (SA, SB) == ((), ()):
            continue
        key = (tuple(FA), tuple(FB))
        if key not in block:
            block[key] = certified_correlation_bound(N[np.ix_(FA, FB)])[0]
        fixed = 0
        if SA or SB:
            Nb = N[np.ix_(list(SA), list(SB))] if SA and SB else np.zeros((len(SA), len(SB)), dtype=int)
            fixed = max(int(np.abs(np.array(e) @ Nb + nB[list(SB)]).sum() + (nA[list(SA)] @ np.array(e) if SA else 0)) if SB
                        else int(nA[list(SA)] @ np.array(e)) for e in signs_A)
        bound = (Fraction(17) + (block[key] + fixed) / 4) / V
        if bound > largest_with_a_fixed_answer:
            largest_with_a_fixed_answer, pattern_of_largest = bound, (SA, SB)
print(f"  maximally entangled qubit pair with some answers fixed: {len(subsets) ** 2 - 1} patterns, none above {float(largest_with_a_fixed_answer):.8f} "
      f"(lower {[names[i] for i in pattern_of_largest[0]]}, upper {[names[i] for i in pattern_of_largest[1]]} fixed) [{time.time() - tc:.0f} s]")
assert largest_with_a_fixed_answer < unbiased_upper
all_fixed = (Fraction(17) + Fraction(max(int(np.abs(np.array(e) @ N + nB).sum() + nA @ np.array(e)) for e in itertools.product((1, -1), repeat=n)), 4)) / V
assert all_fixed == Fraction(23, 27)
out["C_exact_c_major"] = {
    "wins_equal": "17 + (1/4) sum N[l,u] a_l b_u + (a_C - a_B)/4 + (b_F - b_E)/4, with a, b = +1 for a step up",
    "single_voice_coefficients_times_4": {"lower": {names[i]: int(v) for i, v in enumerate(nA)}, "upper": {names[i]: int(v) for i, v in enumerate(nB)}},
    "correlation_coefficients_changed_from_the_generic_game": [{"lower": names[l], "upper": names[u], "generic": a, "c_major": b} for l, u, a, b in changed],
    "classical": classical9, "generic_strategy_unchanged_T9": inherited,
    "unbiased_explicit_strategy_maximally_entangled_pair": unbiased_strategy,
    "unbiased_upper_bound_exact": str(unbiased_upper), "unbiased_upper_bound": float(unbiased_upper),
    "best_strategy_known": best, "certified_upper_bound_all_strategies": c9["certified_upper_bound"],
    "gain_in_percentage_points": {"generic strategy unchanged": 100 * (inherited - classical9), "re-tuned angles, unbiased": 100 * (unbiased_strategy - inherited),
                                  "biased answers": 100 * (best - unbiased_strategy), "total": 100 * (best - classical9)},
    "best_strategy_mean_answers": {"lower": {names[i]: v for i, v in enumerate(mean_lower)}, "upper": {names[i]: v for i, v in enumerate(mean_upper)}},
    "best_strategy_score_from_single_voice_terms": from_bias,
    "maximally_entangled_qubit_pair": {"patterns_of_fixed_answers": len(subsets) ** 2, "bound_with_no_answer_fixed": float(unbiased_upper),
                                       "largest_bound_with_a_fixed_answer": float(largest_with_a_fixed_answer),
                                       "reached_by_fixing": {"lower": [names[i] for i in pattern_of_largest[0]], "upper": [names[i] for i in pattern_of_largest[1]]},
                                       "all_answers_fixed": str(all_fixed), "every_bound_checked_in_exact_arithmetic": True}}

# ------------------------------------------------------------------ D. repeated notes
print("\n== D. Repeated notes in the generic game ==")
rep = rg.circle_game(generic=True, repeats=True)
rep_classical = rg.classical_value(rep)[0]
rep_cert = rg.certified_upper_bound(rep, "1")                 # level 1 is enough here; level 1+AB needs more memory than this machine has
closed = float(cy.entangled_value(n, C, (0, 4)))
rep_upper = float(rep_cert["upper_exact"])
assert abs(rep_classical - 23 / 28) < 1e-12 and closed <= rep_upper < closed + 1e-6
print(f"  with 'stay' also allowed: classical {rep_classical:.6f} (23/28), entangled value between {closed:.10f} (the same strategy) and {rep_upper:.10f} (exactly checked bound)")
out["D_repeated_notes"] = {"classical": rep_classical, "entangled_lower_bound_same_strategy": closed, "entangled_upper_bound_exact_check": rep_upper,
                           "width_of_the_bracket": rep_upper - closed, "level": "1"}

# ------------------------------------------------------------------ E. exact algebra and the census
print("\n== E. Exact form of the value; two facts about the census ==")
F = Fraction


def red(p):                      # polynomials in c = 2 cos(2 pi/7), lowest degree first, modulo c^3 = -c^2 + 2c + 1
    p = list(p)
    while len(p) > 3:
        top = p.pop()
        d = len(p) - 3
        p[d] += top
        p[d + 1] += 2 * top
        p[d + 2] -= top
    return p + [F(0)] * (3 - len(p))


def mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return red(r)


def add(*ps):
    return red([sum((p[i] if i < len(p) else F(0)) for p in ps) for i in range(max(map(len, ps)))])


c = [F(0), F(1), F(0)]
two_cos = {1: c, 2: add(mul(c, c), [F(-2)]), 3: add(mul(mul(c, c), c), [F(0), F(-3)])}          # 2 cos(2 pi j/7)
assert add(two_cos[1], two_cos[2], two_cos[3]) == [F(-1), F(0), F(0)]
L2 = add([F(1, 4)], [x / 8 for x in two_cos[1]], [-x / 8 for x in two_cos[3]], [F(1, 8)], [-x / 16 for x in two_cos[2]])   # |1/2 + (w - w^3)/4|^2
y = [16 * x for x in L2]
assert y == [F(6), F(4), F(1)]                                                                    # 16 L^2 = c^2 + 4c + 6
assert add(mul(mul(y, y), y), [-19 * x for x in mul(y, y)], [90 * x for x in y], [F(-113)]) == [F(0)] * 3
cos4 = [x / 16 for x in mul(add(c, [F(2)]), add(c, [F(2)]))]                                      # cos^4(pi/7) = ((2 + c)/4)^2
assert add(L2, [F(-1, 8)], [-x for x in cos4]) == [F(0)] * 3
L = math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)
assert abs(5 / 8 + L / 4 - closed) < 1e-14
print(f"  L^2 = 1/8 + cos^4(pi/7) exactly; 16 L^2 is a root of y^3 - 19 y^2 + 90 y - 113; value 5/8 + L/4 = {5 / 8 + L / 4:.12f}")

rows = []
for m in range(3, 13):
    r = cy.classify(m)
    adv = np.asarray(r["gain"]) > 1e-9
    perfect_unison = (np.asarray(r["P"]) & 1) == 1
    rows.append({"degrees": m, "systems": len(adv), "with an advantage": int(adv.sum()),
                 "systems whose unison is perfect": int(perfect_unison.sum()), "of these with an advantage": int((perfect_unison & adv).sum()),
                 "share (%)": 100 * float((perfect_unison & adv).sum()) / int(perfect_unison.sum())})
pu = pd.DataFrame(rows)
pu.to_csv(OUT / "e13_perfect_unison.csv", index=False)
seven = pu[pu.degrees == 7].iloc[0]
assert (int(seven["systems whose unison is perfect"]), int(seven["of these with an advantage"])) == (729, 373)
print(pu.to_string(index=False))
champion = {}
for m in (8, 12):
    Cc, Pc = (0, 1, 2, 4, 5), (2,)
    cl, en = cy.classical_value(m, Cc, Pc), float(cy.entangled_value(m, Cc, Pc))
    assert cl == Fraction(4, 5) and abs(en - (3 / 5 + math.sqrt(2) / 5)) < 1e-12 and cy.quarter_coefficient(m, Cc, Pc) == (4, 4)
    champion[m] = {"C": Cc, "P": Pc, "classical": str(cl), "entangled": en, "gain": en - float(cl), "four_times_quarter_coefficient": cy.quarter_coefficient(m, Cc, Pc)}
print(f"  largest gain of the census: (sqrt 2 - 1)/5 = {(math.sqrt(2) - 1) / 5:.6f}, at 8 and 12 degrees, C = {{0,1,2,4,5}}, P = {{2}}: classical 4/5, entangled 3/5 + sqrt(2)/5")
out["E_exact_form_and_census"] = {"L_squared": "1/8 + cos^4(pi/7)", "cubic_for_16_L_squared": "y^3 - 19 y^2 + 90 y - 113", "L": L, "value": 5 / 8 + L / 4,
                                  "perfect_unison_seven_degrees": {"systems": 729, "with_an_advantage": 373},
                                  "largest_gain_of_the_census": {"value": (math.sqrt(2) - 1) / 5, "systems": {str(k): v for k, v in champion.items()}}}

(OUT / "e13_structure.json").write_text(json.dumps(out, indent=1))
print(f"\n[{time.time() - t0:.0f} s]")
