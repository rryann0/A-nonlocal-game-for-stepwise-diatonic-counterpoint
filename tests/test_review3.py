"""Checks added in answer to the third review (review3/, REVIEW3_RESPONSE.md; experiment E14).

Exact counts of written plans, exact scores of explicit strategies, when two placements of ranges are the same game,
the rule that never decides, a referee who asks fifths more often than sixths, and the threshold of the remark after
P11 at its boundary. Nothing here was run on a quantum computer.
"""

import csv
import itertools
import json
import math
import pathlib
import sys
import warnings
from fractions import Fraction

import numpy as np
import pytest

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qharmony import counterpoint as cp
from qharmony import rulegame as rg
from qharmony import states

STEP = rg.RULE_VARIANTS["stepwise (both move by step)"]
SCALE = [m for m in range(36, 110) if m % 12 in cp.MAJOR]       # white keys
FIRST, AXIS = SCALE.index(48), SCALE.index(62)                   # C3; the D about which the keyboard is inverted
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
CAPS = (None, 19, 16)                                            # no limit, a perfect twelfth, a major tenth


def name(m):
    return f"{NOTE[m % 12]}{m // 12 - 1}"


def placement(size, start, offset):
    """Two ranges of `size` white keys: the lower from `start` steps above C3, the upper `offset` steps above that."""
    return SCALE[FIRST + start: FIRST + start + size], SCALE[FIRST + start + offset: FIRST + start + offset + size]


def mirror(size, start, offset):
    """The placement obtained by inverting the keyboard about D4 and exchanging the voices."""
    return size, (2 * (AXIS - FIRST) - start - offset - size + 1) % 7, offset


def ranged(size, start, offset, cap=None):
    return rg.private_note_game(*placement(size, start, offset), STEP, max_span=cap)


def cyclic_wins(n, C, P, d, a, b, similar_motion_rule=True):
    """The rules of the draft for one move on a circle of n interval classes: a, b = +1 or -1 for the two voices."""
    d2 = (d + b - a) % n
    return d2 in C and not (d in P and d2 == d) and not (similar_motion_rule and d2 in P and a == b)


# ----------------------------------------------------------------------------------------------- exact counts

def test_integer_count_of_written_plans():
    """classical_wins_exact counts in integers and agrees with the package's general routine; the plans it returns
    score that count when they are scored again from the table."""
    for g, wins, verticals in ((rg.circle_game(generic=True), 23, 28),
                               (rg.circle_game(rg.MAJOR_SCALE), 23, 27),
                               (ranged(8, 0, 7), 26, 35),               # C3-C4 under C4-C5, the placement declared in advance
                               (ranged(8, 2, 5, 19), 24, 31)):          # E3-E4 under C4-C5 with the limit of a twelfth
        count, V, f, h = rg.classical_wins_exact(g)
        assert (count, V) == (wins, verticals)
        assert abs(rg.classical_value(g)[0] - count / V) < 1e-12
        assert sum(int(g.win[x, y, f[x], h[y]]) for x in range(g.nx) for y in range(g.ny) if g.pi[x, y] > 0) == count


def test_integer_count_does_not_fall_back_on_a_solver():
    """With more plans than it may enumerate the routine raises; it never returns a solver's answer as a count."""
    with pytest.raises(ValueError):
        rg.classical_wins_exact(rg.circle_game(generic=True), max_enumeration=10)


# ----------------------------------------------------------------------------------------------- exact scores

def test_exact_score_of_the_generic_strategy():
    """A strategy with rational entries next to that of T7 scores, in exact fractions, more than 23/28 and no more
    than the closed form; the difference is the small shift that makes its positivity provable."""
    g = rg.circle_game(generic=True)
    exact = rg.exact_strategy_value(g, rg.fourier_strategy(g))
    closed = 5 / 8 + math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4) / 4
    assert isinstance(exact, Fraction) and exact > Fraction(23, 28)
    assert 0 <= closed - float(exact) < 1e-7
    finer = rg.exact_strategy_value(g, rg.fourier_strategy(g), shrink_digits=11)
    assert exact <= finer and 0 <= closed - float(finer) < 1e-10


def test_exact_score_refuses_operators_that_are_not_a_measurement():
    """If the operators of a question are not positive the function raises; it does not return a number."""
    g = rg.circle_game(generic=True)
    s = rg.fourier_strategy(g)
    first = s["E"][0][0]
    s["E"][0] = [1.5 * first, np.eye(2) - 1.5 * first]           # sums to the identity, but the second has a negative eigenvalue
    with pytest.raises(ValueError):
        rg.exact_strategy_value(g, s)


def test_exact_score_of_a_stored_strategy_and_its_file(tmp_path):
    """The stored strategy of the declared placement: read from its file, written again, read again; the exact score
    is the same fraction, it beats 26/35, and it agrees with the stored value to the size of the shift."""
    g = ranged(8, 0, 7)
    s = rg.strategy_from_file(g, ROOT / "results" / "e09_adjacent_octaves_strategy.json", name=name)
    exact = rg.exact_strategy_value(g, s)
    assert exact > Fraction(26, 35) and 0 <= s["value"] - float(exact) < 1e-7
    rg.export_strategy(g, s, tmp_path / "again.json", s["value"], 26 / 35, name=name)
    again = rg.strategy_from_file(g, tmp_path / "again.json", name=name)
    assert rg.exact_strategy_value(g, again) == exact


# ----------------------------------------------------------------------------------------------- the same game

def test_mirror_image_is_the_same_game():
    """Inverting the keyboard about D and exchanging the voices gives a placement with the same signature."""
    for size, start, offset in ((8, 0, 7), (8, 2, 5), (10, 3, 4), (10, 6, 11), (8, 5, 0)):
        for cap in CAPS:
            a, b = ranged(size, start, offset, cap), ranged(*mirror(size, start, offset), cap)
            if a.labels["verticals"]:
                assert min(rg.ordered_signature(a)) == min(rg.ordered_signature(b))


def test_placements_that_differ_in_unasked_notes_are_one_game():
    """Both third reviews: mirror classes can coincide. A range of 10 notes can ask exactly the verticals of a range of
    8 (first review's example), and both voices in C3-C4 play the same table as both voices in D3-D4 (second
    review's). A placement with an advantage is not the same game as one without."""
    canon = lambda g: min(rg.ordered_signature(g))
    assert canon(ranged(8, 0, 2)) == canon(ranged(10, 0, 0))                    # C3-C4 under E3-E4; both voices C3-E4
    assert mirror(8, 0, 2) == (8, 0, 2) and mirror(10, 0, 0) == (10, 0, 0)     # two different mirror classes
    for cap in CAPS:
        assert canon(ranged(8, 0, 0, cap)) == canon(ranged(8, 1, 0, cap))
    assert canon(ranged(8, 0, 7, 19)) != canon(ranged(8, 2, 5, 19))


def test_counts_of_games_agree_between_e10_and_e14():
    """The stored results: 120 mirror classes per limit; at most 115, 107 and 83 different games; the two reviewers'
    own counts reproduced; under a twelfth the 7 games with an advantage are pairwise different."""
    e10 = json.loads((ROOT / "results" / "e10_summary.json").read_text())
    e14 = json.loads((ROOT / "results" / "e14_third_review.json").read_text())["B_different_games"]
    first = next(k for k in e14["none"] if k.startswith("first reviewer"))
    second = next(k for k in e14["none"] if k.startswith("second reviewer"))
    limits = ("none", "perfect twelfth", "major tenth")
    assert [e10["mirror_classes_by_limit"][k]["classes"] for k in limits] == [120, 120, 120]
    assert [e10["different_games_at_most_by_limit"][k]["signatures"] for k in limits] == [115, 107, 83]
    assert [e14[k]["different games at most (ordered signature)"] for k in limits] == [115, 107, 83]
    assert [e14[k][first] for k in limits] == [116, 108, 99] and [e14[k][second] for k in limits] == [119, 119, 95]
    assert all(e14[k]["verdicts of the shared signatures"] == ["no"] for k in limits)
    twelfth = e14["perfect twelfth"]
    assert twelfth["signatures with an advantage"] == twelfth["pairs (verticals, classical wins) among the signatures with an advantage"] == 7


# ----------------------------------------------------------------------------------------------- the idle rule

def test_rule_on_similar_motion_never_decides_when_both_voices_step():
    """Stepping the same way keeps the generic interval, so similar motion into a perfect consonance repeats it and
    is forbidden already. Every system on 3 to 6 degrees, and the package's tables for the generic game and for exact
    C major rebuilt without that rule."""
    for n in range(3, 7):
        for labels in itertools.product((0, 1, 2), repeat=n):
            C = {d for d in range(n) if labels[d]}
            P = {d for d in range(n) if labels[d] == 2}
            assert all(cyclic_wins(n, C, P, d, a, b) == cyclic_wins(n, C, P, d, a, b, similar_motion_rule=False)
                       for d in C for a in (1, -1) for b in (1, -1))
    cons, perf = {0, 3, 4, 7, 8, 9}, {0, 7}
    for generic in (True, False):
        g = rg.circle_game(rg.MAJOR_SCALE, generic=generic)

        def interval(lo, up):
            return rg.GENERIC_SEVEN.get((up - lo) % 7, 1) if generic else (rg.MAJOR_SCALE[up % 7] - rg.MAJOR_SCALE[lo % 7]) % 12

        for lo in range(7):
            for up in range(7):
                if interval(lo, up) in cons:
                    for ia, a in enumerate((1, -1)):
                        for ib, b in enumerate((1, -1)):
                            before, after = interval(lo, up), interval(lo + a, up + b)
                            without_it = after in cons and not (before in perf and after == before)
                            assert bool(g.win[lo, up, ia, ib]) == without_it


# ----------------------------------------------------------------------------------------------- another referee

def test_a_referee_who_asks_fifths_more_often_than_sixths_leaves_no_advantage():
    """Octave, third, fifth, sixth asked with probabilities 5, 5, 7, 3 twentieths (the third review's example):
    written plans win 17/20, and an exactly checked first-level bound gives 17/20 for every quantum strategy."""
    n, C, P = 7, (0, 2, 4, 5), {0, 4}
    weight = {0: Fraction(1, 4), 2: Fraction(1, 4), 4: Fraction(7, 20), 5: Fraction(3, 20)}
    best = max(sum(max(sum(weight[d] * cyclic_wins(n, set(C), P, d, a[(u - d) % n], b) for d in C) for b in (1, -1)) for u in range(n)) / n
               for a in itertools.product((1, -1), repeat=n))
    assert best == Fraction(17, 20)
    kappa = {0: Fraction(-1, 2), 2: Fraction(0), 4: Fraction(-1, 4), 5: Fraction(1, 4)}
    inward = {d: int((d - 2) % n in C) for d in C}
    outward = {d: int((d + 2) % n in C) for d in C}
    for d in C:                                                  # Lemma 1, from the rules
        for a in (1, -1):
            for b in (1, -1):
                lemma = Fraction(0 if d in P else 1, 2) + Fraction(inward[d] + outward[d], 4) + kappa[d] * a * b + Fraction((inward[d] - outward[d]) * (a - b), 4)
                assert lemma == int(cyclic_wins(n, set(C), P, d, a, b))
    c0 = sum(weight[d] * (Fraction(0 if d in P else 1, 2) + Fraction(inward[d] + outward[d], 4)) for d in C)
    B = sum(weight[d] * (inward[d] - outward[d]) for d in C)
    assert (c0, B) == (Fraction(23, 40), Fraction(1, 5))
    # 560 (P(win) - c0) = sum_l sum_d 80 w_d kappa_d E(l, l + d) + 20 B (sum <a_l> - sum <b_u>)
    W = [[Fraction(0)] * 15 for _ in range(15)]
    for lo in range(n):
        for d in C:
            i, j = 1 + lo, 8 + (lo + d) % n
            W[i][j] += 40 * weight[d] * kappa[d]
            W[j][i] += 40 * weight[d] * kappa[d]
        W[0][1 + lo] = W[1 + lo][0] = 10 * B
        W[0][8 + lo] = W[8 + lo][0] = -10 * B
    y = [28] + [9] * 14
    assert rg.unit_gram_bound_holds(W, y) and c0 + Fraction(sum(y), 560) == best
    assert not rg.unit_gram_bound_holds(W, [0] * 15) and not rg.unit_gram_bound_holds(W, [28] + [9] * 13 + [-1])


def test_exact_test_for_positive_semidefinite_matrices():
    """Singular matrices are accepted, as an optimal dual solution is one; indefinite ones are not."""
    psd = rg._positive_semidefinite_exact
    assert psd([[1, 1], [1, 1]]) and psd([[0, 0], [0, 3]]) and psd([[Fraction(2), Fraction(-1)], [Fraction(-1), Fraction(1, 2)]])
    assert not psd([[1, 2], [2, 1]]) and not psd([[0, 1], [1, 0]]) and not psd([[1, 0], [0, -1]])
    assert not psd([[2, -1], [-1, Fraction(49, 100)]])


# ----------------------------------------------------------------------------------------------- the threshold

def test_threshold_of_the_remark_after_p11_at_its_boundary():
    """The smallest count c above n x bound with n D(c/n || bound) >= ln(1/alpha): decided exactly for fractions.
    The four thresholds of the tables are unchanged; the cases the third review named behave as the definition says."""
    alpha = Fraction(1, 40)
    for n, bound, expected in ((16384, Fraction(3, 4), 12438), (36864, Fraction(8, 9), 32931), (114688, Fraction(23, 28), 94560), (110592, Fraction(23, 27), 94529)):
        assert states.elementary_threshold(n, bound, alpha) == expected == states.elementary_threshold(n, float(bound))
    assert states.elementary_threshold(1, alpha, alpha) == 1          # equality holds exactly: 1 x ln(1/bound) = ln(1/alpha)
    assert states.elementary_threshold(1, 0.025, 0.025) == 2          # floating point keeps a margin: one count more, the safe side
    assert states.elementary_threshold(1, Fraction(9, 10), alpha) == 2  # no count qualifies: n + 1
    with pytest.raises(ValueError):
        states.elementary_threshold(10, Fraction(1), alpha)

    def exponent(n, c, bound):
        a = c / n
        return n * ((a * math.log(a / bound) if a else 0.0) + ((1 - a) * math.log((1 - a) / (1 - bound)) if a < 1 else 0.0))

    assert exponent(100, 0, 0.5) > math.log(40)                       # the inequality alone holds at c = 0, where P(wins >= 0) = 1
    assert states.elementary_threshold(100, Fraction(1, 2), alpha) == 64
    for n in (5, 17, 40, 100):
        for bound in (Fraction(1, 2), Fraction(3, 4), Fraction(23, 28)):
            c = states.elementary_threshold(n, bound, alpha)
            assert c > n * bound
            if c <= n:
                assert exponent(n, c, float(bound)) >= math.log(40) - 1e-9
            if c - 1 > n * bound:
                assert exponent(n, c - 1, float(bound)) < math.log(40) + 1e-9


# ----------------------------------------------------------------------------------------------- names

def test_no_table_of_simulated_values_is_called_measured():
    """The tables of the device-snapshot simulations (E7) say 'simulated'. Nothing was run on a quantum computer."""
    for file in ("e07_snapshot_claims.csv", "e07_snapshot_statistics.csv"):
        with open(ROOT / "results" / file, newline="", encoding="utf-8") as fh:
            header = next(csv.reader(fh))
        assert "simulated" in header and "measured" not in header
