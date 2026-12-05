"""Checks of the cyclic family (PROOFS.md section 8): the closed form against games rebuilt from the rule text."""

import itertools
import pathlib
import sys
import warnings
from fractions import Fraction

import numpy as np
import pytest

warnings.filterwarnings("ignore")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from qharmony import cyclic as cy
from qharmony import rulegame as rg

Z, X, I2 = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(2)
BELL = np.array([1.0, 0.0, 0.0, 1.0]) / np.sqrt(2)


def brute_force_game(n, C, P):
    """The win table straight from rules R1 to R3, written without the module's helpers."""
    win = {}
    for l in range(n):
        for d in C:
            for a in (+1, -1):
                for b in (+1, -1):
                    after = (d + b - a) % n
                    ok = after in C and not (d in P and after == d) and not (after in P and a == b)
                    win[l, (l + d) % n, a, b] = ok
    return win


def brute_force_classical(n, C, P):
    """Every pair of written plans, counted in integers."""
    win = brute_force_game(n, C, P)
    best = 0
    for a in itertools.product((+1, -1), repeat=n):
        for b in itertools.product((+1, -1), repeat=n):
            best = max(best, sum(win[l, (l + d) % n, a[l], b[(l + d) % n]] for l in range(n) for d in C))
    return Fraction(best, n * len(C))


def born_value(n, C, P, lower, upper):
    """Success probability of the Bell pair measured at the given angles, from explicit projectors."""
    win = brute_force_game(n, C, P)

    def projector(t, sign):
        return (I2 + sign * (np.cos(t) * Z + np.sin(t) * X)) / 2

    total = 0.0
    for (l, u, a, b), ok in win.items():
        if ok:
            total += float(BELL @ np.kron(projector(lower[l], a), projector(upper[u], b)) @ BELL)
    return total / (n * len(C))


def random_systems(count, sizes, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < count:
        n = int(rng.choice(sizes))
        C = [d for d in range(n) if rng.random() < 0.55]
        if C:
            out.append((n, C, [d for d in C if rng.random() < 0.45]))
    return out


def test_the_diatonic_and_chromatic_games_of_the_package_are_members_of_the_family():
    for (n, C, P), other in ((cy.DIATONIC, rg.circle_game(generic=True)), (cy.CHROMATIC, rg.circle_game(tuple(range(12))))):
        g = cy.game(n, C, P)
        assert np.array_equal(g.pi > 0, other.pi > 0)
        assert np.allclose(g.pi, other.pi) and np.array_equal(g.win, other.win)


def test_win_table_of_the_module_is_the_rule_text():
    for n, C, P in random_systems(40, (3, 4, 5, 6, 7, 8, 9), seed=1):
        g, win = cy.game(n, C, P), brute_force_game(n, C, P)
        for (l, u, a, b), ok in win.items():
            assert g.win[l, u, 0 if a > 0 else 1, 0 if b > 0 else 1] == ok
        assert int((g.pi > 0).sum()) == n * len(C)


def test_diatonic_profile_constant_and_values():
    n, C, P = cy.DIATONIC
    kappa, c0 = cy.coefficients(n, C, P)
    assert kappa == [Fraction(-1, 2), 0, 0, 0, Fraction(-1, 4), Fraction(1, 4), 0] and c0 == Fraction(5, 8)
    assert cy.classical_value(n, C, P) == Fraction(23, 28) == brute_force_classical(n, C, P)
    w = np.exp(2j * np.pi / 7)
    assert abs(cy.entangled_value(n, C, P) - (35 / 2 + 7 * abs(0.5 + (w - w ** 3) / 4)) / 28) < 1e-14
    assert cy.dominant_frequencies(n, C, P) == [2, 5]
    direct = [abs(sum(float(kappa[d]) * w ** (k * d) for d in range(7))) for k in range(7)]      # no FFT
    assert np.allclose(cy.spectrum(n, C, P), direct, atol=1e-13)
    assert np.allclose(direct[:4], [0.5, 0.357004, 0.885398, 0.525470], atol=1e-6)


def test_single_voice_terms_cancel_and_the_correlation_matrix_is_the_circulant_of_the_profile():
    for n, C, P in random_systems(60, (3, 4, 5, 6, 7, 8, 9, 10), seed=2):
        const, M, mA, mB = rg.xor_form(cy.game(n, C, P))
        kappa, c0 = cy.coefficients(n, C, P)
        circulant = np.array([[float(kappa[(u - l) % n]) for u in range(n)] for l in range(n)]) / (n * len(set(C)))
        assert np.abs(mA).max() < 1e-12 and np.abs(mB).max() < 1e-12
        assert np.abs(M - circulant).max() < 1e-12 and abs(const - float(c0)) < 1e-12


def test_classical_value_is_the_brute_force_over_all_pairs_of_plans():
    for n, C, P in random_systems(25, (3, 4, 5, 6), seed=3) + [cy.DIATONIC, (7, (0, 2, 3, 4, 5), (0, 4)), (7, (2, 4, 5), (4,))]:
        assert cy.classical_value(n, C, P) == brute_force_classical(n, C, P)


def test_explicit_strategy_reaches_the_closed_form_and_the_level_one_relaxation_does_not_exceed_it():
    for n, C, P in random_systems(12, (5, 6, 7, 8, 9), seed=4) + [cy.DIATONIC]:
        k, lower, upper = cy.strategy_angles(n, C, P)
        assert abs(born_value(n, set(C), set(P), lower, upper) - cy.entangled_value(n, C, P)) < 1e-12
    for n, C, P in [cy.DIATONIC, (5, (0, 1, 2, 3), (0, 3)), (8, (0, 1, 2, 4, 5), (2,))]:
        relaxation = rg.npa_level_one(cy.game(n, C, P))
        value = relaxation["bound"] if isinstance(relaxation, dict) else relaxation[0] if isinstance(relaxation, tuple) else relaxation
        assert abs(float(value) - cy.entangled_value(n, C, P)) < 2e-6


def test_exactly_checked_upper_bound_meets_the_closed_form():
    for n, C, P in [cy.DIATONIC, (7, (0, 2, 4, 5), (0,)), (9, (0, 1, 3, 4, 6), (0, 4))]:
        cert = rg.certified_upper_bound(cy.game(n, C, P), "1")
        assert 0 <= float(cert["upper_exact"]) - cy.entangled_value(n, C, P) < 1e-7


def test_criteria_of_the_corollaries_on_every_system_up_to_eight_degrees():
    expected = {3: (26, 6), 4: (80, 0), 5: (242, 105), 6: (728, 216), 7: (2186, 1274), 8: (6560, 2016)}
    for n, (systems, with_advantage) in expected.items():
        r = cy.classify(n)
        adv = r["gain"] > 1e-9
        assert (len(adv), int(adv.sum())) == (systems, with_advantage)
        for j in range(len(adv)):
            v = cy.verdict(n, cy.members(n, r["C"][j]), cy.members(n, r["P"][j]))
            assert not (v.startswith("none") and adv[j]) and not (v == "advantage" and not adv[j])
            if n % 2 == 1 or n % 4 == 2:
                assert v != "not decided by these criteria"                 # C12.2 (i) and (ii) are two-sided


def test_classify_agrees_with_the_scalar_functions():
    r = cy.classify(7)
    rng = np.random.default_rng(5)
    for j in rng.choice(len(r["C"]), 60, replace=False):
        C, P = cy.members(7, r["C"][j]), cy.members(7, r["P"][j])
        assert Fraction(int(r["classical_num"][j]), int(r["den"][j])) == cy.classical_value(7, C, P)
        assert abs(r["entangled"][j] - cy.entangled_value(7, C, P)) < 1e-12


def test_an_advantage_needs_a_perfect_and_an_imperfect_consonance():
    for n in (5, 7, 8):
        r = cy.classify(n)
        adv = r["gain"] > 1e-9
        assert not adv[r["P"] == 0].any() and not adv[r["P"] == r["C"]].any()
        assert ((r["kappa4"][adv] > 0).any(axis=1) & (r["kappa4"][adv] < 0).any(axis=1)).all()


def test_diatonic_directions_are_the_circle_of_fifths_and_the_optimal_plans_are_its_cuts():
    n, C, P = cy.DIATONIC
    k, lower, upper = cy.strategy_angles(n, C, P)
    fifths = [(4 * m) % 7 for m in range(7)]
    assert sorted(range(7), key=lambda j: lower[j] % (2 * np.pi)) == fifths
    assert abs(np.degrees((upper[0] - lower[0]) % (2 * np.pi)) - 174.3618) < 1e-3
    plans = cy.optimal_plans(n, C, P)
    assert len(plans) == 14
    for a, b in plans:
        assert all(b[j] == -a[j] for j in range(7))
        ring = [a[j] for j in fifths]
        assert sum(ring[i] != ring[(i + 1) % 7] for i in range(7)) == 2 and abs(sum(a)) == 1
        assert any(all(np.sign(np.cos(lower[j] - t)) == a[j] and np.sign(np.cos(upper[j] - t)) == b[j] for j in range(7))
                   for t in np.linspace(0, 2 * np.pi, 720, endpoint=False))


def test_forced_correlations_of_the_diatonic_optimum():
    """C12.3 on the explicit strategy: E(l, u) = cos(2 pi k (u - l)/n - arg kappa^(k)), and the second-largest
    Fourier coefficient is well below the largest, so the top singular space is the plane of one pair of modes."""
    n, C, P = cy.DIATONIC
    k, lower, upper = cy.strategy_angles(n, C, P)
    kappa, _ = cy.coefficients(n, C, P)
    g = np.angle(sum(float(kappa[d]) * np.exp(2j * np.pi * k * d / n) for d in range(n)))
    for l in range(n):
        for u in range(n):
            A = np.cos(lower[l]) * Z + np.sin(lower[l]) * X
            B = np.cos(upper[u]) * Z + np.sin(upper[u]) * X
            assert abs(float(BELL @ np.kron(A, B) @ BELL) - np.cos(2 * np.pi * k * (u - l) / n - g)) < 1e-12
    spec = np.sort(cy.spectrum(n, C, P))
    assert spec[-1] - spec[-3] > 0.35


def test_correlations_of_near_optimal_gram_matrices_close_in_on_the_forced_values():
    """C12.3 by a route that does not use its proof: among all Gram matrices of 14 unit vectors with a game value
    within a slack of the optimum, no correlation strays far from the forced value, and less so for a smaller slack."""
    import cvxpy as cvx

    n, C, P = cy.DIATONIC
    kap = np.array([float(x) for x in cy.coefficients(n, C, P)[0]])
    K = np.array([[kap[(u - l) % n] for u in range(n)] for l in range(n)])
    k = cy.dominant_frequencies(n, C, P)[0]
    g = np.angle((kap * np.exp(2j * np.pi * k * np.arange(n) / n)).sum())
    G = cvx.Variable((2 * n, 2 * n), PSD=True)
    slack, sign = cvx.Parameter(nonneg=True), cvx.Parameter()
    widest, solved = {}, 0
    for l, u in ((0, 0), (0, 1), (3, 5)):                       # (0, 1) and (3, 5) are never asked by the referee
        forced = np.cos(2 * np.pi * k * (u - l) / n - g)
        problem = cvx.Problem(cvx.Maximize(sign * G[l, n + u]),
                              [cvx.diag(G) == 1, cvx.sum(cvx.multiply(K, G[:n, n:])) >= n * cy.spectrum(n, C, P).max() - slack])
        for s in (28e-3, 28e-5):                                 # 1e-3 and 1e-5 in win probability
            slack.value = s
            for direction in (1.0, -1.0):
                sign.value = direction
                try:
                    problem.solve(solver="CLARABEL")
                except cvx.error.SolverError:                    # a failed solve can only hide part of a range
                    continue
                if problem.status in ("optimal", "optimal_inaccurate"):
                    solved += 1
                    widest[s] = max(widest.get(s, 0.0), abs(float(G.value[l, n + u]) - forced))
    assert solved >= 10
    assert widest[28e-3] < 0.6 and widest[28e-5] < 0.06 and widest[28e-5] < widest[28e-3] / 5


def test_a_less_entangled_qubit_pair_falls_short_with_any_planar_measurements():
    """Illustration of the two-qubit part of C12.3, not a proof: with cos(s)|00> + sin(s)|11> and the optimal angles
    re-optimised by alternating maximisation over directions in the Z-X plane, the value stays below the optimum."""
    n, C, P = cy.DIATONIC
    kappa, c0 = cy.coefficients(n, C, P)
    K = np.array([[float(kappa[(u - l) % n]) for u in range(n)] for l in range(n)])
    best = cy.entangled_value(n, C, P)
    rng = np.random.default_rng(6)
    for s in (0.5 * np.pi / 4, 0.8 * np.pi / 4):
        t = np.sin(2 * s)                                   # <Z Z> = 1, <X X> = sin 2s, <Z X> = <X Z> = 0
        top = -1.0
        for _ in range(20):
            ua = rng.uniform(0, 2 * np.pi, n)
            for _ in range(200):
                va = np.stack([np.cos(ua), t * np.sin(ua)], axis=1)
                wb = va.T @ K                               # best upper directions for these lower directions
                ub = np.arctan2(wb[1], wb[0])
                vb = np.stack([np.cos(ub), t * np.sin(ub)], axis=1)
                wa = K @ vb
                ua = np.arctan2(wa[:, 1], wa[:, 0])
            value = sum(K[l, u] * (np.cos(ua[l]) * np.cos(ub[u]) + t * np.sin(ua[l]) * np.sin(ub[u])) for l in range(n) for u in range(n))
            top = max(top, float(c0) + value / (n * len(C)))
        assert top < best - 1e-4


def test_degenerate_inputs_are_refused():
    with pytest.raises(ValueError):
        cy.coefficients(7, (), ())
    with pytest.raises(ValueError):
        cy.coefficients(7, (0, 2), (4,))
    with pytest.raises(ValueError):
        cy.coefficients(2, (0,), ())


def test_criteria_on_all_systems_of_twelve_degrees_including_the_case_n_equal_4_mod_8():
    """C12.2 (iii) is empty for n = 4, so it is checked here, where it covers 213,972 systems (second review)."""
    r = cy.classify(12)
    adv = r["gain"] > 1e-9
    v = cy.verdict_table(r)
    spec = r["spectrum"]
    dom = spec >= spec.max(axis=1)[:, None] - 1e-9
    none_of_period_1_2_4 = ~dom[:, [0, 3, 6, 9]].any(axis=1)
    assert int(none_of_period_1_2_4.sum()) == 213972 and adv[none_of_period_1_2_4].all()        # C12.2 (iii)
    said_none = np.char.startswith(v.astype(str), "none")
    assert not (said_none & adv).any() and not ((v == "advantage") & ~adv).any()
    only_quarter = dom[:, 3] & dom[:, 9] & (dom.sum(axis=1) == 2)                                # C12.2 (iv)
    assert only_quarter.sum() > 1000 and (v[only_quarter] != "not decided by these criteria").all()
    assert (said_none & only_quarter).any() and ((v == "advantage") & only_quarter).any()
    rng = np.random.default_rng(7)
    for j in rng.choice(len(v), 300, replace=False):                                            # the table is the scalar function
        assert v[j] == cy.verdict(12, cy.members(12, r["C"][j]), cy.members(12, r["P"][j]))


def test_quarter_frequency_criterion_on_eight_degrees_against_all_pairs_of_plans():
    r = cy.classify(8)
    v = cy.verdict_table(r)
    spec = r["spectrum"]
    dom = spec >= spec.max(axis=1)[:, None] - 1e-9
    only_quarter = np.flatnonzero(dom[:, 2] & dom[:, 6] & (dom.sum(axis=1) == 2))
    rng = np.random.default_rng(8)
    for j in rng.choice(only_quarter, 12, replace=False):
        C, P = cy.members(8, r["C"][j]), cy.members(8, r["P"][j])
        equal = brute_force_classical(8, set(C), set(P)) == Fraction(int(r["classical_num"][j]), int(r["den"][j])) and r["gain"][j] < 1e-9
        re, im = cy.quarter_coefficient(8, C, P)
        assert equal == (re == 0 or im == 0) and (v[j] == "advantage") == (not equal)


def test_two_systems_with_the_same_fourier_sizes_and_different_answers():
    """The construction of the second review (Astra) on 36 degrees: equal autocorrelations, so equal sizes of every
    Fourier coefficient; only n/4 and 3n/4 dominant; kappa^(n/4) on an axis in one system and off the axes in the other."""
    n, found = 36, []
    for sign in (1, -1):
        word = np.zeros(n, dtype=int)
        for shift in (1, n // 3, 2 * n // 3):
            for i, label in enumerate((2, 1, 2, 2, 1, 1)):
                word[(3 + i + sign * shift) % n] = label
        C, P = [int(d) for d in np.flatnonzero(word)], [int(d) for d in np.flatnonzero(word == 2)]
        k4 = np.array([int(4 * x) for x in cy.coefficients(n, C, P)[0]])
        found.append(([int(k4 @ np.roll(k4, j)) for j in range(n)], cy.dominant_frequencies(n, C, P), cy.quarter_coefficient(n, C, P), cy.verdict(n, C, P)))
    assert found[0][0] == found[1][0] and found[0][1] == found[1][1] == [9, 27]
    assert found[0][2][0] ** 2 + found[0][2][1] ** 2 == found[1][2][0] ** 2 + found[1][2][1] ** 2 == 100
    assert {found[0][3], found[1][3]} == {"none: frequency n/4 dominant, on an axis", "advantage"}


def test_relabelled_games_are_counted_once_on_seven_degrees():
    r = cy.classify(7)
    adv = r["gain"] > 1e-9
    for inversion, classes, with_advantage in ((False, 314, 182), (True, 197, 101)):
        c = cy.relabelling_classes(r, inversion=inversion)
        assert c.max() + 1 == classes and len(np.unique(c[adv])) == with_advantage
        for k in np.unique(c):                               # a relabelling changes neither value
            assert np.ptp(r["gain"][c == k]) < 1e-12 and len(set(zip(r["classical_num"][c == k], r["den"][c == k]))) == 1
    std = int(np.flatnonzero((r["C"] == 0b0110101) & (r["P"] == 0b0010001))[0])
    assert int((r["gain"] > r["gain"][std] + 1e-12).sum()) == 784 and int((np.abs(r["gain"] - r["gain"][std]) < 1e-12).sum()) == 28
    spec = r["spectrum"]
    dom = spec >= spec.max(axis=1)[:, None] - 1e-9
    assert [int((adv & dom[:, k]).sum()) for k in (1, 2, 3)] == [329, 434, 511]


def test_not_every_cut_of_the_entangled_strategy_is_an_optimal_plan():
    n, C, P = cy.DIATONIC
    k, lower, upper = cy.strategy_angles(n, C, P)
    win = brute_force_game(n, set(C), set(P))
    cuts = {}
    for t in np.linspace(0, 2 * np.pi, 7201)[:-1] + 1e-4:
        a = tuple(int(x) for x in np.sign(np.cos(np.array(lower) - t)))
        b = tuple(int(x) for x in np.sign(np.cos(np.array(upper) - t)))
        cuts[a, b] = sum(win[l, (l + d) % n, a[l], b[(l + d) % n]] for l in range(n) for d in C)
    assert len(cuts) == 28 and sorted(cuts.values()) == [22] * 14 + [23] * 14


def test_profiles_that_vanish_or_never_lose():
    assert cy.entangled_value(3, (0,), (0,)) == 0 == cy.classical_value(3, (0,), (0,))          # no move wins; kappa = 0
    assert cy.strategy_angles(3, (0,), (0,))[0] == 0                                           # any angles do; none is undefined
    assert cy.entangled_value(5, range(5), ()) == 1 == cy.classical_value(5, range(5), ())     # every move wins
    assert cy.verdict(3, (0,), (0,)).startswith("none") and cy.verdict(5, range(5), ()).startswith("none")

