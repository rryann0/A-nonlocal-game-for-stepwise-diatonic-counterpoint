"""Checks of what the game is made of (PROOFS.md T9', C12.5 and the two remarks on scope in section 8; experiment E13).

Added after the second review. Both third reviewers recomputed these statements with code of their own (review3/).
"""

import itertools
import math
import pathlib
import sys
import warnings
from fractions import Fraction

import cvxpy as cvx
import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from qharmony import cyclic as cy
from qharmony import rulegame as rg

N7, C = 7, (0, 2, 4, 5)
SIGNS7 = list(itertools.product((1, -1), repeat=N7))


def wins(win, a, b):
    """Number of verticals won by the written plans a, b (+1 = up) in a game table win[l, u, answer, answer]."""
    return int(sum(win[l, (l + d) % N7, (1 - a[l]) // 2, (1 - b[(l + d) % N7]) // 2] for l in range(N7) for d in C))


def odd_cycle_satisfied(a, b):
    """Questions of the odd cycle game on 7 vertices that the answers satisfy: a sixth is 'the same vertex' (agree),
    a fifth is 'two neighbours' (differ)."""
    return sum(a[l] == b[(l + 5) % N7] for l in range(N7)) + sum(a[l] != b[(l + 4) % N7] for l in range(N7))


def test_parallel_octaves_allowed_is_the_odd_cycle_game():
    """C12.5. With only the fifth perfect, P(win) = 5/8 + omega/4 with omega the success probability in the odd cycle
    game on seven vertices: checked on every pair of written plans (they span the behaviours without signalling), and
    the two values are the known ones, 13/14 and cos^2(pi/28)."""
    assert cy.classical_value(N7, C, (4,)) == Fraction(5, 8) + Fraction(13, 14) / 4 == Fraction(6, 7)
    assert abs(cy.entangled_value(N7, C, (4,)) - (5 / 8 + math.cos(math.pi / 28) ** 2 / 4)) < 1e-12
    win = cy.game(N7, C, (4,)).win
    best = 0
    for a in SIGNS7:
        for b in SIGNS7:
            s = odd_cycle_satisfied(a, b)
            assert 2 * wins(win, a, b) == 35 + s and s % 2 == 1
            best = max(best, s)
    assert best == 13                                            # an odd cycle cannot be two-coloured


def test_the_counterpoint_game_is_the_odd_cycle_game_plus_an_octave_term():
    """C12.5. With the counterpoint rules P(win) = 1/2 + omega/4 - e/8, e the average correlation on an octave. The
    optimal written plans answer oppositely on every octave and satisfy only 11 of the 14 odd-cycle questions. At
    frequency 2 the octave term and the odd cycle term are pi/14 apart, at frequency 3 they are 9 pi/14 apart."""
    win = cy.game(N7, C, (0, 4)).win
    optimal = 0
    for a in SIGNS7:
        for b in SIGNS7:
            s, e = odd_cycle_satisfied(a, b), sum(a[l] * b[l] for l in range(N7))
            assert 2 * wins(win, a, b) == 28 + s - e
        b = tuple(-x for x in a)                                 # the optimal plans have this form (E12 Part D)
        if wins(win, a, b) == 23:
            optimal += 1
            assert odd_cycle_satisfied(a, b) == 11
    assert optimal == 14
    w = np.exp(2j * np.pi / N7)
    for k, angle, size in ((2, math.pi / 14, 0.885398), (3, 9 * math.pi / 14, 0.525470)):
        cycle = (w ** (5 * k) - w ** (4 * k)) / 4
        assert abs(abs(cycle) - math.sin(math.pi * k / N7) / 2) < 1e-12
        assert abs(abs(np.angle(cycle / -0.5)) - angle) < 1e-12 and abs(abs(-0.5 + cycle) - size) < 1e-6


def _shortcut(kappa, tol=1e-9):
    """C12.1 (i), (ii), C12.2 (i) to (iv) and C12.3 read off an arbitrary real profile."""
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


def test_the_criteria_hold_for_arbitrary_real_profiles():
    """Scope of section 8: the value formula and the criteria use only that the profile is real. Random profiles that
    come from no rule set (small integers with many ties, sparse signs, Gaussian), every sign plan enumerated."""
    rng = np.random.default_rng(3)
    seen = set()
    for m in range(3, 11):
        signs = np.array(list(itertools.product((1.0, -1.0), repeat=m)))
        for trial in range(90):
            kappa = (rng.integers(-2, 3, size=m).astype(float), (rng.integers(-1, 2, size=m) * rng.integers(0, 2, size=m)).astype(float),
                     rng.normal(size=m))[trial % 3]
            if not np.any(kappa):
                continue
            K = np.array([[kappa[(u - l) % m] for u in range(m)] for l in range(m)])
            quantum = m * max(abs(sum(kappa[d] * np.exp(2j * np.pi * k * d / m) for d in range(m))) for k in range(m))
            assert abs(quantum - m * np.linalg.norm(K, 2)) < 1e-9                    # the spectral norm of a circulant matrix
            classical = np.abs(signs @ K).sum(axis=1).max()
            advantage = quantum - classical > 1e-7
            verdict = _shortcut(kappa)
            assert classical <= quantum + 1e-9
            assert not (verdict == "none" and advantage) and not (verdict == "advantage" and not advantage), (m, kappa)
            seen.add((verdict, bool(advantage)))
    assert ("none", False) in seen and ("advantage", True) in seen


def _weighted_generic_game(pi):
    generic = rg.circle_game(generic=True)
    P = np.zeros((N7, N7))
    for l in range(N7):
        for d in C:
            P[l, (l + d) % N7] = pi[d] / N7
    return rg.Game(P, generic.win, dict(generic.labels))


def test_a_balanced_referee_keeps_the_closed_form():
    """A referee who weights the interval classes. The single-voice term is (B/4)(m - m') with B = pi_fifth - pi_sixth
    for the counterpoint system; when B = 0 the entangled value is c0(pi) + max_k |sum_d pi_d kappa_d w^(kd)|. With
    fifths and sixths only the game is the odd cycle game itself."""
    kappa = np.array([float(x) for x in cy.coefficients(N7, C, (0, 4))[0]])
    w = np.exp(2j * np.pi / N7)
    for pi, expected in (({0: 0.0, 2: 0.0, 4: 0.5, 5: 0.5}, 1 / 4 + math.cos(math.pi / 28) ** 2 / 2),
                         ({0: 0.5, 2: 1 / 6, 4: 1 / 6, 5: 1 / 6}, None),
                         ({0: 0.25, 2: 0.25, 4: 0.35, 5: 0.15}, None)):
        g = _weighted_generic_game(pi)
        const, M, mA, mB = rg.xor_form(g)
        B = pi[4] - pi[5]
        assert np.allclose(mA, B / (4 * N7)) and np.allclose(mB, -B / (4 * N7))
        c0 = pi[0] * 0.5 + pi[2] * 1.0 + pi[4] * 0.25 + pi[5] * 0.75
        assert abs(const - c0) < 1e-12
        if abs(B) > 1e-12:
            continue
        formula = c0 + max(abs(sum(pi[d] * kappa[d] * w ** (k * d) for d in C)) for k in range(N7))
        G = cvx.Variable((2 * N7, 2 * N7), PSD=True)
        prob = cvx.Problem(cvx.Maximize(cvx.sum(cvx.multiply(M, G[:N7, N7:]))), [cvx.diag(G) == 1])
        prob.solve(solver="CLARABEL")
        assert abs(const + prob.value - formula) < 2e-6
        if expected is not None:
            assert abs(formula - expected) < 1e-12
            signs = np.array(SIGNS7, dtype=float)
            assert abs(const + np.abs(signs @ M).sum(axis=1).max() - 5 / 7) < 1e-12        # 1/4 + (13/14)/2


def _cmajor_integer_form():
    game = rg.circle_game(generic=False)
    const, M, mA, mB = rg.xor_form(game)
    V = game.labels["verticals"]
    N = np.rint(4 * V * M).astype(int)
    nA, nB = np.rint(4 * V * mA).astype(int), np.rint(4 * V * mB).astype(int)
    assert np.allclose(N, 4 * V * M) and np.allclose(nA, 4 * V * mA) and np.allclose(nB, 4 * V * mB)
    return game, V, const, N, nA, nB


def test_exact_c_major_pays_for_biased_answers():
    """T9'. wins = 17 + (1/4) sum N a b + (a_C - a_B)/4 + (b_F - b_E)/4, and N differs from the generic matrix in two
    entries only: C under E (0 -> 1) and B under F (-1 -> 0). Checked against the game table on random plans too."""
    game, V, const, N, nA, nB = _cmajor_integer_form()
    assert V == 27 and abs(const * V - 17) < 1e-9
    assert nA.tolist() == [1, 0, 0, 0, 0, 0, -1] and nB.tolist() == [0, 0, -1, 1, 0, 0, 0]
    generic = np.rint(4 * 28 * rg.xor_form(rg.circle_game(generic=True))[1]).astype(int)
    assert [(l, u) for l in range(N7) for u in range(N7) if generic[l, u] != N[l, u]] == [(0, 2), (6, 3)]
    assert N[0, 2] == 1 and generic[0, 2] == 0 and N[6, 3] == 0 and generic[6, 3] == -1
    rng = np.random.default_rng(5)
    for _ in range(200):
        a, b = rng.choice((1, -1), size=N7), rng.choice((1, -1), size=N7)
        counted = V * game.value_of(tuple((1 - a) // 2), tuple((1 - b) // 2))
        assert abs(counted - (17 + (a @ N @ b + nA @ a + nB @ b) / 4)) < 1e-9


def test_unbiased_strategies_stop_short_in_exact_c_major():
    """T9' (a), (b), (d). No strategy with unbiased answers wins more than a bound checked in exact arithmetic; one
    maximally entangled qubit pair reaches it to seven digits; the best strategy known is higher. Spot checks of (c):
    fixing answers on a maximally entangled qubit pair only lowers the bound."""
    game, V, const, N, nA, nB = _cmajor_integer_form()
    U, solver_value, gram = rg.correlation_bound_exact(N)
    upper = (Fraction(17) + U / 4) / V
    vals, vecs = np.linalg.eigh(gram)
    assert vals[-3] < 1e-4 * vals[-2]                                         # the optimal vectors lie in a plane
    plane = vecs[:, -2:] * np.sqrt(vals[-2:])
    angles = np.arctan2(plane[:, 1], plane[:, 0])
    achieved = rg.planar_value(game, math.pi / 4, list(angles[:N7]), list(angles[N7:]))
    best_known = 0.8654815264
    assert 0.865166 < achieved <= float(upper) < 0.865168 and float(upper) < best_known - 3e-4
    # the correlation bound is right on games with known values: the generic game, in closed form
    Ugen = rg.correlation_bound_exact(np.rint(4 * 28 * rg.xor_form(rg.circle_game(generic=True))[1]).astype(int))[0]
    closed = 28 * math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)              # 4 x 7 x L
    assert closed <= float(Ugen) < closed + 1e-4
    # (c) on three patterns: answers fixed on F in both voices; on B below and F above; on every note (a written plan)
    for SA, SB, most in (((3,), (3,), 0.8545), ((6,), (3,), 0.8545), (tuple(range(7)), tuple(range(7)), None)):
        FA, FB = [i for i in range(N7) if i not in SA], [i for i in range(N7) if i not in SB]
        free = rg.correlation_bound_exact(N[np.ix_(FA, FB)])[0] if FA and FB else Fraction(0)
        Nb = N[np.ix_(list(SA), list(SB))]
        fixed = max(int(np.abs(np.array(e) @ Nb + nB[list(SB)]).sum() + nA[list(SA)] @ np.array(e)) for e in itertools.product((1, -1), repeat=len(SA)))
        bound = (Fraction(17) + (free + fixed) / 4) / V
        assert bound < upper
        if most is None:
            assert bound == Fraction(23, 27)
        else:
            assert float(bound) < most


def test_repeated_notes_do_not_change_the_generic_value_beyond_the_eighth_digit():
    """Section 4, remark. With 'stay' also allowed the classical value is 23/28 and an exactly checked bound puts the
    entangled value within 1e-6 of the closed form (the archived run: 3.5e-8)."""
    game = rg.circle_game(generic=True, repeats=True)
    assert abs(rg.classical_value(game)[0] - 23 / 28) < 1e-12
    upper = float(rg.certified_upper_bound(game, "1")["upper_exact"])
    closed = 5 / 8 + math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4) / 4
    assert closed <= upper < closed + 1e-6


def test_exact_form_of_the_diatonic_value():
    """T7. L^2 = |1/2 + (w - w^3)/4|^2 = 1/8 + cos^4(pi/7), exactly, in the field of c = 2 cos(2 pi/7); 16 L^2 = c^2 + 4c + 6
    is a root of y^3 - 19 y^2 + 90 y - 113."""
    F = Fraction

    def red(p):                                   # modulo c^3 = -c^2 + 2c + 1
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
        for i, x in enumerate(p):
            for j, z in enumerate(q):
                r[i + j] += x * z
        return red(r)

    def add(*ps):
        return red([sum((p[i] if i < len(p) else F(0)) for p in ps) for i in range(max(map(len, ps)))])

    c = [F(0), F(1), F(0)]
    cos1, cos2, cos3 = c, add(mul(c, c), [F(-2)]), add(mul(mul(c, c), c), [F(0), F(-3)])       # 2 cos(2 pi j/7), j = 1, 2, 3
    assert add(cos1, cos2, cos3) == [F(-1), F(0), F(0)]
    L2 = add([F(3, 8)], [x / 8 for x in cos1], [-x / 8 for x in cos3], [-x / 16 for x in cos2])
    y = [16 * x for x in L2]
    assert y == [F(6), F(4), F(1)]
    assert add(mul(mul(y, y), y), [-19 * x for x in mul(y, y)], [90 * x for x in y], [F(-113)]) == [F(0)] * 3
    cos4 = [x / 16 for x in mul(add(c, [F(2)]), add(c, [F(2)]))]                                 # cos^4(pi/7) = ((c + 2)/4)^2
    assert add(L2, [F(-1, 8)], [-x for x in cos4]) == [F(0)] * 3
    w = np.exp(2j * np.pi / 7)
    L = math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)
    assert abs(abs(0.5 + (w - w ** 3) / 4) - L) < 1e-14 and abs(cy.entangled_value(N7, C, (0, 4)) - (5 / 8 + L / 4)) < 1e-14
    roots = np.roots([1, -19, 90, -113])
    assert abs(max(roots.real) - 16 * L * L) < 1e-9


def test_two_facts_about_the_census():
    """Counts, section 8. Among the 729 systems on seven degrees whose unison is perfect, 373 have an advantage (the
    second review's count). The largest gain of the census is (sqrt 2 - 1)/5, with the CHSH ratio and the quarter
    frequency, on 8 and on 12 degrees."""
    r = cy.classify(7)
    adv = np.asarray(r["gain"]) > 1e-9
    perfect_unison = (np.asarray(r["P"]) & 1) == 1
    assert (int(perfect_unison.sum()), int((perfect_unison & adv).sum())) == (729, 373)
    r8 = cy.classify(8)
    assert abs(float(np.max(r8["gain"])) - (math.sqrt(2) - 1) / 5) < 1e-12
    for m in (8, 12):
        Cc, Pc = (0, 1, 2, 4, 5), (2,)
        assert cy.classical_value(m, Cc, Pc) == Fraction(4, 5)
        assert abs(cy.entangled_value(m, Cc, Pc) - (3 / 5 + math.sqrt(2) / 5)) < 1e-12
        assert cy.quarter_coefficient(m, Cc, Pc) == (4, 4) and cy.dominant_frequencies(m, Cc, Pc) == [m // 4, 3 * m // 4]
