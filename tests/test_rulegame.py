"""Checks of the counterpoint games: every value is recomputed by a route that shares as little code as possible."""

import itertools
import pathlib
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from qharmony import counterpoint as cp
from qharmony import games
from qharmony import rulegame as rg
from qharmony import suite


def brute_force_classical(game):
    """Classical value over ALL answers of voice A (no pruning), with voice B's best reply question by question."""
    best = -1.0
    table = [[game.pi[x][:, None] * game.win[x, :, a, :] for a in range(game.na)] for x in range(game.nx)]
    for f in itertools.product(range(game.na), repeat=game.nx):
        S = sum(table[x][f[x]] for x in range(game.nx))
        best = max(best, float(S.max(axis=1).sum()))
    return best


def chsh_game():
    win = np.zeros((2, 2, 2, 2))
    for x, y, a, b in itertools.product((0, 1), repeat=4):
        win[x, y, a, b] = float((a ^ b) == (x & y))
    return rg.Game(np.full((2, 2), 0.25), win)


def magic_square_game():
    rows = [t for t in itertools.product((1, -1), repeat=3) if np.prod(t) == 1]
    cols = {1: rows, -1: [t for t in itertools.product((1, -1), repeat=3) if np.prod(t) == -1]}
    win = np.zeros((3, 3, 4, 4))
    for r in range(3):
        for c in range(3):
            for ia, A in enumerate(rows):
                for ib, B in enumerate(cols[games.COL_PARITY[c]]):
                    win[r, c, ia, ib] = float(A[c] == B[r])
    return rg.Game(np.full((3, 3), 1 / 9), win)


def test_the_bound_code_reproduces_the_textbook_games():
    g = chsh_game()
    assert abs(rg.classical_value(g)[0] - 0.75) < 1e-12
    assert abs(rg.no_signalling_value(g) - 1.0) < 1e-9
    assert abs(rg.npa_level_one(g)["bound"] - games.TSIRELSON) < 1e-6
    assert abs(rg.npa_upper_bound(g, "1+AB")["bound"] - games.TSIRELSON) < 1e-6
    s = rg.seesaw_lower_bound(g, d=2, restarts=8, seed=1)
    assert abs(rg.check_strategy(g, s) - games.TSIRELSON) < 1e-7
    m = magic_square_game()
    assert abs(rg.classical_value(m)[0] - 8 / 9) < 1e-12
    assert abs(rg.npa_level_one(m)["bound"] - 1.0) < 1e-6


def test_dropping_dominated_answers_and_the_integer_program_do_not_change_classical_values():
    lower, upper = rg.PITCH_SPACES["shared octave C4-C5"]
    for variant in ("strict (both voices must move)", "stepwise (both move by step)", "base (repeats allowed, steps and leaps)"):
        g = rg.private_note_game(lower, upper, rg.RULE_VARIANTS[variant])
        fast = rg.classical_value(g)[0]
        assert abs(fast - brute_force_classical(g)) < 1e-12
        ax, by = rg._useful_answers(g)
        assert abs(rg._classical_value_milp(g, ax, by)[0] - fast) < 1e-9


def test_with_repeats_and_leaps_a_written_plan_obeys_every_rule():
    """Base rules: classical value 1. The plan is re-checked with the independent rule checker."""
    for space, (lower, upper) in rg.PITCH_SPACES.items():
        g = rg.private_note_game(lower, upper, rg.RULE_VARIANTS["base (repeats allowed, steps and leaps)"])
        value, f, h, _ = rg.classical_value(g)
        assert abs(value - 1) < 1e-12
        xs, ys, la, lb = g.labels["x"], g.labels["y"], g.labels["a"], g.labels["b"]
        n = 0
        for i, l in enumerate(xs):
            for j, u in enumerate(ys):
                if g.pi[i, j] > 0:
                    assert not cp.violations([l, la[f[i]]], [u, lb[h[j]]])
                    n += 1
        assert n == g.labels["verticals"]


def test_diatonic_game_with_generic_intervals_is_a_circulant_xor_game_with_a_closed_form():
    g = rg.circle_game(generic=True)
    assert g.labels["verticals"] == 28 and not g.labels["dead_ends"]
    const, M, mA, mB = rg.xor_form(g)
    assert np.abs(mA).max() < 1e-15 and np.abs(mB).max() < 1e-15
    # classical value 23/28: by enumeration here, by the pruned search, and because it is an integer below the quantum bound
    kind = {0: {(-1, 1), (1, -1)}, 2: {(1, 1), (-1, -1), (1, -1), (-1, 1)}, 4: {(1, -1)}, 5: {(1, 1), (-1, -1), (-1, 1)}}
    best = 0
    for a in itertools.product((1, -1), repeat=7):
        best = max(best, sum(max(sum(1 for d, w in kind.items() if (a[(u - d) % 7], b) in w) for b in (1, -1)) for u in range(7)))
    assert best == 23
    assert abs(rg.classical_value(g)[0] - 23 / 28) < 1e-12
    value, k, eig = rg.circulant_xor_quantum_value(g)
    w = np.exp(2j * np.pi / 7)
    assert k in (2, 5)
    assert abs(value - (17.5 + 7 * abs(0.5 + (w - w**3) / 4)) / 28) < 1e-12
    assert int(np.floor(value * 28 + 1e-9)) == 23                      # no classical plan can win 24 verticals
    assert abs(rg.check_strategy(g, rg.fourier_strategy(g)) - value) < 1e-12
    assert abs(rg.npa_level_one(g)["bound"] - value) < 2e-6            # the solver's relaxation value agrees with the closed form
    cert = rg.certified_upper_bound(g, "1")                            # and the exactly checked bound closes the gap from above
    assert value <= float(cert["upper_exact"]) + 1e-15 and cert["upper"] - value < 1e-8
    assert abs(rg.no_signalling_value(g) - 24.5 / 28) < 1e-9


def test_c_major_game_value_is_pinned_between_a_strategy_and_an_exactly_checked_bound():
    g = rg.circle_game()
    assert g.labels["verticals"] == 27
    assert abs(rg.classical_value(g)[0] - 23 / 27) < 1e-12
    assert abs(brute_force_classical(g) - 23 / 27) < 1e-12
    _, strategy, bound = suite.step_game("cmajor")
    value = rg.check_strategy(g, strategy)
    assert value > 23 / 27 + 0.013
    assert abs(rg.npa_upper_bound(g, "1+AB")["bound"] - value) < 1e-6      # a solver value: close, and it may be on either side
    cert = rg.certified_upper_bound(g, "1+AB")
    assert value <= cert["upper"] and cert["upper"] - value < 5e-7         # the entangled value is known to better than 1e-6
    assert abs(rg.planar_value(g, strategy["state_angle"], strategy["angles_A"], strategy["angles_B"]) - value) < 1e-12


def test_the_strategy_of_the_generic_game_already_beats_every_plan_in_c_major():
    """PROOFS.md T9: same Bell pair, same angles; C major differs in one vertical (B under F) and one move (from C under E)."""
    generic, cmajor = rg.circle_game(generic=True), rg.circle_game()
    lost_questions = {(x, y) for x in range(7) for y in range(7) if generic.pi[x, y] > 0 and cmajor.pi[x, y] == 0}
    assert lost_questions == {(6, 3)}
    changed = {(x, y, a, b) for x in range(7) for y in range(7) for a in range(2) for b in range(2)
               if cmajor.pi[x, y] > 0 and cmajor.win[x, y, a, b] != generic.win[x, y, a, b]}
    assert changed == {(0, 2, 1, 0)}                                       # C under E, lower voice down, upper voice up
    f = rg.fourier_strategy(generic)
    value = rg.check_strategy(cmajor, f)
    phase = f["phase"]
    closed = (28 * rg.circulant_xor_quantum_value(generic)[0] - (1 - np.cos(4 * np.pi * 4 / 7 + phase)) / 4 - (1 - np.cos(4 * np.pi * 2 / 7 + phase)) / 4) / 27
    assert abs(value - closed) < 1e-12 and abs(value - 0.8614175812) < 1e-9
    assert value > 23 / 27 + 0.009
    assert abs(f["state_angle"] - np.pi / 4) < 1e-12                        # maximally entangled: partial entanglement is not needed
    vis, on_noise = rg.white_noise_visibility(cmajor, f, 23 / 27)
    assert abs(vis - 0.958731) < 1e-6 and abs(on_noise - 17 / 27) < 1e-12


def test_exactly_checked_upper_bounds_on_games_with_known_values():
    assert rg._positive_definite_exact([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
    assert not rg._positive_definite_exact([[1, 1], [1, 1]])                # singular
    assert not rg._positive_definite_exact([[1, 2], [2, 1]])                # indefinite
    g = chsh_game()
    for level in ("1", "1+AB"):
        c = rg.certified_upper_bound(g, level)
        assert float(c["upper_exact"]) >= games.TSIRELSON - 1e-15 and c["upper"] - games.TSIRELSON < 1e-7
    m = magic_square_game()
    c = rg.certified_upper_bound(m, "1")
    assert c["upper_exact"] >= 1 and c["upper"] - 1 < 1e-6                   # the value is exactly 1: a wrong certificate could fall below it
    # a deliberately poor dual solution (rounded to 12 bits) must only weaken the bound, never break it
    tight, loose = rg.certified_upper_bound(g, "1"), rg.certified_upper_bound(g, "1", bits=12)
    assert games.TSIRELSON <= float(tight["upper_exact"]) < float(loose["upper_exact"]) <= 1


def test_adjacent_octave_stepwise_game_has_a_small_entangled_advantage_without_a_spacing_limit():
    lower, upper = rg.PITCH_SPACES["separate octaves C3-C4 / C4-C5"]
    g = rg.private_note_game(lower, upper, rg.RULE_VARIANTS["stepwise (both move by step)"])
    assert abs(rg.classical_value(g)[0] - 26 / 35) < 1e-12
    assert abs(brute_force_classical(g) - 26 / 35) < 1e-12
    s = rg.seesaw_lower_bound(g, d=2, restarts=30, iters=300, seed=3)
    value = rg.check_strategy(g, s)
    assert value > 26 / 35 + 0.003
    cert = rg.certified_upper_bound(g, "1+AB")
    assert value <= cert["upper"] and cert["upper"] - value < 2e-6


def test_a_spacing_limit_removes_that_advantage_but_not_every_ranged_advantage():
    """The review's finding, and what a search over placements then found (experiments/e10)."""
    step = rg.RULE_VARIANTS["stepwise (both move by step)"]
    lower, upper = rg.PITCH_SPACES["separate octaves C3-C4 / C4-C5"]
    for cap, verticals, wins in ((12, 21, 14), (16, 27, 22), (19, 31, 24)):
        g = rg.private_note_game(lower, upper, step, max_span=cap)
        assert g.labels["verticals"] == verticals
        assert abs(rg.classical_value(g)[0] - wins / verticals) < 1e-12
        assert abs(rg.no_signalling_value(g) - wins / verticals) < 1e-9     # no advantage in any no-signalling theory
        assert all(u - l <= cap for l in g.labels["x"] for u in g.labels["y"] if g.pi[g.labels["x"].index(l), g.labels["y"].index(u)] > 0)
    assert rg.private_note_game(lower, upper, step, max_span=24).labels["verticals"] == 35 == rg.private_note_game(lower, upper, step).labels["verticals"]
    # lower voice E3-E4, upper voice C4-C5, at most a perfect twelfth apart
    low, high = cp.diatonic(52, 64), cp.diatonic(60, 72)
    g = rg.private_note_game(low, high, step, max_span=19)
    assert g.labels["verticals"] == 31 and len(g.labels["dead_ends"]) == 2
    assert abs(rg.classical_value(g)[0] - 24 / 31) < 1e-12 and abs(brute_force_classical(g) - 24 / 31) < 1e-12
    s = rg.seesaw_lower_bound(g, d=2, restarts=30, iters=300, seed=42)
    value = rg.check_strategy(g, s)
    assert value > 24 / 31 + 0.018
    cert = rg.certified_upper_bound(g, "1+AB")
    assert value <= cert["upper"] and cert["upper"] - value < 2e-6


def test_no_advantage_where_even_no_signalling_voices_gain_nothing():
    lower, upper = rg.PITCH_SPACES["shared octave C4-C5"]
    for variant in ("strict (both voices must move)", "stepwise (both move by step)", "stepwise, repeats allowed"):
        g = rg.private_note_game(lower, upper, rg.RULE_VARIANTS[variant])
        assert abs(rg.no_signalling_value(g) - rg.classical_value(g)[0]) < 1e-9


def test_chromatic_stepwise_game_has_no_advantage_in_closed_form():
    """Also a circulant XOR game, but its dominant Fourier mode is k = 0, a real pattern that a written plan can follow."""
    g = rg.circle_game(tuple(range(12)))
    value, k, eig = rg.circulant_xor_quantum_value(g)
    assert k == 0
    assert abs(value - rg.classical_value(g)[0]) < 1e-12 and abs(value - 48 / 72) < 1e-12


def test_game_circuits_reproduce_the_strategy_values():
    items = suite.build_suite(["step"])
    assert len(items) == 55
    summary, _ = suite.summarize(items, {it.name: suite.ideal_distribution(it) for it in items})
    g = rg.circle_game(generic=True)
    assert abs(summary["step_generic_win"] - rg.circulant_xor_quantum_value(g)[0]) < 1e-9
    game, strategy, _ = suite.step_game("cmajor")
    assert abs(summary["step_cmajor_win"] - rg.check_strategy(game, strategy)) < 1e-9
    # the 28 circuits of the generic game, judged by the rules of C major
    assert abs(summary["step_cmajor_inherited_win"] - rg.check_strategy(game, rg.fourier_strategy(g))) < 1e-9
    assert summary["step_cmajor_inherited_win"] > 23 / 27 + 0.009


def test_exact_no_signalling_bound_agrees_with_the_linear_program_and_never_falls_below_it():
    from fractions import Fraction

    step = rg.RULE_VARIANTS["stepwise (both move by step)"]
    lower, upper = rg.PITCH_SPACES["separate octaves C3-C4 / C4-C5"]
    games = [rg.circle_game(generic=True), rg.circle_game(), rg.circle_game((0, 2, 3, 5, 7, 8, 11), repeats=True)]
    games += [rg.private_note_game(lower, upper, step, max_span=cap) for cap in (None, 21, 19, 16, 12)]
    for g, expected in zip(games, (Fraction(49, 2), 24, 28, Fraction(53, 2), Fraction(51, 2), 24, 22, 14)):
        V = g.labels["verticals"]
        exact = rg.no_signalling_wins_upper_exact(g)
        assert isinstance(exact, Fraction) and exact == expected
        assert exact >= rg.no_signalling_value(g) * V - 1e-7


def test_integer_routines_refuse_a_game_whose_weights_are_only_nearly_uniform():
    """Second review (Astra): shifting 1e-7 of probability from the fifths to the thirds passed a tolerance, and the
    bound returned for the uniform game lay BELOW what the generic strategy scores on the perturbed game."""
    g = rg.circle_game(generic=True)
    pi = g.pi.copy()
    for x in range(7):
        pi[x, (x + 2) % 7] += 1e-7
        pi[x, (x + 4) % 7] -= 1e-7
    shifted = rg.Game(pi, g.win, g.labels)
    assert np.allclose(pi[pi > 0], pi[pi > 0][0])                      # what the old check accepted
    P, ax, by = rg.behaviour(g, rg.fourier_strategy(g))
    score = sum(pi[x, y] * g.win[x, y, int(a), int(b)] * P[x, y][ia, ib] for (x, y) in P if pi[x, y] > 0
                for ia, a in enumerate(ax[x]) for ib, b in enumerate(by[y]))
    assert score > float(rg.certified_upper_bound(g, "1")["upper_exact"]) + 3e-7
    for routine in (lambda: rg.certified_upper_bound(shifted, "1"), lambda: rg.no_signalling_wins_upper_exact(shifted)):
        try:
            routine()
            raise AssertionError("a non-uniform game was accepted")
        except ValueError:
            pass


def test_a_numerical_relaxation_value_is_not_a_verdict_and_the_chromatic_game_is_decided_in_closed_form():
    res = rg.analyse(rg.circle_game(tuple(range(12))))
    assert res["advantage"] is False and res["decided by"].startswith("closed form")
    res = rg.analyse(rg.circle_game((0, 2, 3, 5, 7, 9, 11)))               # melodic minor by semitones: classical = no-signalling
    assert res["advantage"] is False and res["decided by"] == "no-signalling value = classical value (exact)"


def test_mirror_image_placements_are_the_same_game():
    """Inversion about D exchanges the voices: C3-E4 under B3-D5 and D3-F4 under C4-E5 (second review, Fable)."""
    step = rg.RULE_VARIANTS["stepwise (both move by step)"]
    white = [m for m in range(36, 100) if m % 12 in cp.MAJOR]
    one = rg.private_note_game(white[white.index(48):][:10], white[white.index(59):][:10], step, max_span=16)
    two = rg.private_note_game(white[white.index(50):][:10], white[white.index(60):][:10], step, max_span=16)
    assert one.labels["verticals"] == two.labels["verticals"] == 38
    assert rg.classical_value(one)[0] == rg.classical_value(two)[0]
    assert rg.no_signalling_wins_upper_exact(one) == rg.no_signalling_wins_upper_exact(two)
    shift = two.labels["a"][0] + one.labels["b"][-1]
    for (lo, up) in [(x, y) for i, x in enumerate(one.labels["x"]) for j, y in enumerate(one.labels["y"]) if one.pi[i, j] > 0]:
        i, j = one.labels["x"].index(lo), one.labels["y"].index(up)
        i2, j2 = two.labels["x"].index(shift - up), two.labels["y"].index(shift - lo)
        assert two.pi[i2, j2] > 0
        for a, lo2 in enumerate(one.labels["a"]):
            for b, up2 in enumerate(one.labels["b"]):
                assert one.win[i, j, a, b] == two.win[i2, j2, list(two.labels["a"]).index(shift - up2), list(two.labels["b"]).index(shift - lo2)]


def test_similar_motion_rule_is_not_redundant_in_melodic_minor_by_semitones():
    """Second review (Astra): E flat under B, a minor sixth, down a step to D under A, a perfect fifth. The rule against
    similar motion into a perfect consonance forbids it; the rule against repeating a perfect consonance does not."""
    g = rg.circle_game((0, 2, 3, 5, 7, 9, 11))
    down = 1                                                 # answers: 0 = one step up, 1 = one step down
    assert g.pi[2, 6] > 0 and g.win[2, 6, down, down] == 0
    assert g.win[2, 6, 0, down] == 1 or g.win[2, 6, down, 0] == 1 or g.win[2, 6, 0, 0] == 1     # the vertical is not a dead end

