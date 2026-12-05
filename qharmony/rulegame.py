"""Do real counterpoint rules, played without communication, give entangled voices an advantage?

The private-note game. A referee picks a valid vertical (l, u) and tells each voice only its own note. Each voice
answers with its next note. They win when the move (l, u) -> (l', u') obeys every first-species rule. Entanglement
can help only if no pair of pre-agreed plans l' = f(l), u' = g(u) wins every time, that is, only if the classical
value is below 1. The CHSH and magic-square games of games.py are stylised rules built to have that property; this
module asks the question of the actual rule system, for a family of rule variants and pitch ranges fixed in advance.

Values computed
  classical value   exactly, by enumeration over one voice's plans with the other voice's best reply, or by an
                    integer program when the enumeration is too large
  no-signalling     a linear program; when it equals the classical value no theory without signalling does better
  achieved          the success probability of an explicit state and measurements (a see-saw search finds them;
                    check_strategy recomputes the value from the definition): a lower bound on the entangled value
  relaxation value  what a semidefinite solver returns for a level of the Navascues-Pironio-Acin hierarchy: an
                    upper bound only up to the solver's tolerance, and sometimes slightly below the achieved value
  certified         certified_upper_bound: an upper bound from the solver's dual solution, made exactly feasible and
                    evaluated in integer arithmetic, so that its correctness does not depend on the solver
"""

from itertools import product

import math

import numpy as np

from . import counterpoint as cp

RULE_VARIANTS = {  # allowed melodic intervals in semitones (absolute value); 0 means a repeated note
    "base (repeats allowed, steps and leaps)": frozenset({0, 1, 2, 3, 4, 5, 7}),
    "strict (both voices must move)": frozenset({1, 2, 3, 4, 5, 7}),
    "stepwise (both move by step)": frozenset({1, 2}),
    "stepwise, repeats allowed": frozenset({0, 1, 2}),
}
PITCH_SPACES = {
    "shared octave C4-C5": (cp.diatonic(60, 72), cp.diatonic(60, 72)),
    "shared two octaves C3-C5": (cp.diatonic(48, 72), cp.diatonic(48, 72)),
    "separate octaves C3-C4 / C4-C5": (cp.diatonic(48, 60), cp.diatonic(60, 72)),
}


class Game:
    """A two-player nonlocal game: pi[x, y] question probabilities, win[x, y, a, b] in {0, 1}."""

    def __init__(self, pi, win, labels=None):
        self.pi = np.asarray(pi, dtype=float)
        self.win = np.asarray(win, dtype=float)
        self.nx, self.ny, self.na, self.nb = self.win.shape
        self.labels = labels or {}

    def value_of(self, f, g):
        """Success probability of the deterministic plans f (for voice A) and g (for voice B)."""
        return float(sum(self.pi[x, y] * self.win[x, y, f[x], g[y]] for x in range(self.nx) for y in range(self.ny)))


def private_note_game(lower, upper, melodic, weights="uniform", max_span=None):
    """The one-step private-note game of a first-species rule system.

    max_span: largest distance in semitones allowed between the voices, applied to the vertical that the referee
    draws and to the vertical that the answers form (19 = a perfect twelfth, the usual textbook limit). None, the
    default, imposes no limit; the games of Part A of E9 were defined that way.
    """
    fs = cp.FirstSpecies(lower, upper, melodic=melodic, max_span=max_span)
    xs = sorted({v[0] for v in fs.verticals})
    ys = sorted({v[1] for v in fs.verticals})
    win = np.zeros((len(xs), len(ys), len(fs.lower), len(fs.upper)))
    pi = np.zeros((len(xs), len(ys)))
    for (l, u) in fs.verticals:
        i, j = xs.index(l), ys.index(u)
        pi[i, j] = 1.0
        for a, l2 in enumerate(fs.lower):
            for b, u2 in enumerate(fs.upper):
                if fs.vertical_ok(l2, u2) and fs.transition_ok((l, u), (l2, u2)):
                    win[i, j, a, b] = 1.0
    if weights != "uniform":
        raise ValueError("only uniform weights over the valid verticals are implemented")
    pi /= pi.sum()
    dead = [(xs[i], ys[j]) for i in range(len(xs)) for j in range(len(ys)) if pi[i, j] > 0 and win[i, j].sum() == 0]
    return Game(pi, win, {"x": xs, "y": ys, "a": list(fs.lower), "b": list(fs.upper), "dead_ends": dead, "verticals": len(fs.verticals)})


# ----------------------------------------------------------------------------- classical value

def _undominated(T):
    """Indices of the answers worth keeping, from T[other question, answer, other answer] (1 = win, asked pairs only).

    An answer is dropped when it never wins, or when another answer wins in every case in which it wins (ties keep
    the lower index). Giving the other answer instead never lowers the success probability of any strategy, classical,
    quantum or no-signalling, so every value of the game is unchanged.
    """
    cand = [a for a in range(T.shape[1]) if T[:, a, :].any()]
    keep = []
    for a in cand:
        dominated = False
        for a2 in cand:
            if a2 != a and (T[:, a, :] <= T[:, a2, :]).all() and ((T[:, a, :] < T[:, a2, :]).any() or a2 < a):
                dominated = True
                break
        if not dominated:
            keep.append(a)
    return np.array(keep if keep else [0])


def _useful_answers(game):
    """For each question, the answers that are not dominated by another answer (see _undominated)."""
    asked = game.win * (game.pi > 0)[:, :, None, None]
    ax = [_undominated(asked[x]) for x in range(game.nx)]
    by = [_undominated(np.transpose(asked[:, y], (0, 2, 1))) for y in range(game.ny)]
    return ax, by


def classical_value(game, max_enumeration=3_000_000):
    """Exact classical value and one optimal pair of plans. Returns (value, f, g, method)."""
    ax, by = _useful_answers(game)
    size_a = float(np.prod([len(a) for a in ax], dtype=float))
    size_b = float(np.prod([len(b) for b in by], dtype=float))
    if min(size_a, size_b) > max_enumeration:
        return _classical_value_milp(game, ax, by)
    swap = size_b < size_a
    pi, win = (game.pi.T, np.transpose(game.win, (1, 0, 3, 2))) if swap else (game.pi, game.win)
    opts = by if swap else ax
    # M[x][a] is the (y, b) array of probability won if the enumerated voice answers a to x and the other answers b to y
    M = [[pi[x][:, None] * win[x, :, a, :] for a in range(win.shape[2])] for x in range(win.shape[0])]
    best, best_f, best_g = -1.0, None, None
    for f in product(*opts):
        S = M[0][f[0]].copy()
        for x in range(1, len(f)):
            S += M[x][f[x]]
        val = S.max(axis=1).sum()
        if val > best + 1e-12:
            best, best_f, best_g = float(val), f, tuple(int(b) for b in S.argmax(axis=1))
    f, g = (best_g, best_f) if swap else (best_f, best_g)
    f, g = tuple(int(v) for v in f), tuple(int(v) for v in g)
    assert abs(game.value_of(f, g) - best) < 1e-9
    return best, f, g, "enumeration"


def _classical_value_milp(game, ax, by):
    """Classical value as a mixed-integer linear program (HiGHS through scipy)."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix

    xi, yi, wi, zi = {}, {}, {}, {}
    n = 0
    for x in range(game.nx):
        for a in ax[x]:
            xi[x, int(a)] = n; n += 1
    for y in range(game.ny):
        for b in by[y]:
            yi[y, int(b)] = n; n += 1
    edges = [(x, y) for x in range(game.nx) for y in range(game.ny) if game.pi[x, y] > 0]
    for (x, y) in edges:
        for a in ax[x]:
            wi[x, y, int(a)] = n; n += 1
        zi[x, y] = n; n += 1
    rows, lo, hi = [], [], []

    def add(coeffs, lb, ub):
        rows.append(coeffs); lo.append(lb); hi.append(ub)

    for x in range(game.nx):
        add({xi[x, int(a)]: 1 for a in ax[x]}, 1, 1)
    for y in range(game.ny):
        add({yi[y, int(b)]: 1 for b in by[y]}, 1, 1)
    for (x, y) in edges:
        for a in ax[x]:
            a = int(a)
            add({wi[x, y, a]: 1, xi[x, a]: -1}, -np.inf, 0)                      # w <= x_a
            c = {wi[x, y, a]: 1}
            for b in by[y]:
                if game.win[x, y, a, int(b)] > 0:
                    c[yi[y, int(b)]] = -1
            add(c, -np.inf, 0)                                                   # w <= sum of B's winning replies
        c = {zi[x, y]: 1}
        for a in ax[x]:
            c[wi[x, y, int(a)]] = -1
        add(c, -np.inf, 0)                                                       # z <= sum_a w
    A = lil_matrix((len(rows), n))
    for r, coeffs in enumerate(rows):
        for k, v in coeffs.items():
            A[r, k] = v
    cost = np.zeros(n)
    for (x, y) in edges:
        cost[zi[x, y]] = -game.pi[x, y]
    integrality = np.zeros(n)
    for k in list(xi.values()) + list(yi.values()):
        integrality[k] = 1
    res = milp(cost, constraints=LinearConstraint(A.tocsr(), lo, hi), integrality=integrality, bounds=Bounds(0, 1))
    if not res.success:
        raise RuntimeError(res.message)
    f = tuple(int(max(ax[x], key=lambda a: res.x[xi[x, int(a)]])) for x in range(game.nx))
    g = tuple(int(max(by[y], key=lambda b: res.x[yi[y, int(b)]])) for y in range(game.ny))
    val = game.value_of(f, g)
    assert abs(val + res.fun) < 1e-6, (val, -res.fun)
    return val, f, g, "integer program"


def survey():
    """Classical value of the private-note game for every pre-declared rule variant and pitch space."""
    rows = []
    for space, (lower, upper) in PITCH_SPACES.items():
        for variant, melodic in RULE_VARIANTS.items():
            game = private_note_game(lower, upper, melodic)
            value, f, g, method = classical_value(game)
            rows.append({"pitch space": space, "rules": variant, "verticals": game.labels["verticals"],
                         "dead-end verticals": len(game.labels["dead_ends"]), "questions A": game.nx, "questions B": game.ny,
                         "classical value": value, "rounds lost of verticals": round((1 - value) * game.labels["verticals"], 6),
                         "method": method})
    return rows


# ----------------------------------------------------------------------------- quantum upper bound (NPA hierarchy)

def _reduce(word):
    """Simplify a product of projectors of one voice: P P = P, and two different answers to one question give 0."""
    out = []
    for letter in word:
        if out and out[-1][0] == letter[0]:
            if out[-1][1] == letter[1]:
                continue
            return None
        out.append(letter)
    return tuple(out)


def npa_level_one(game, solver="CLARABEL"):
    """Level 1 of the NPA hierarchy, written directly on the moment matrix: the solver's value of a relaxation.

    The exact optimum of this program is an upper bound on the entangled value. What a numerical solver returns is
    that optimum up to its tolerance (about 1e-8 here, 1e-5 with SCS), and may lie slightly BELOW it; the returned
    'status' says whether the solver reached its tolerance. For a bound that needs no trust in the solver use
    certified_upper_bound.

    Rows and columns: the identity, then one projector per useful answer of every question of voice A, then of
    voice B. Constraints: positive semidefinite, G[1, 1] = 1, the projectors of one question are orthogonal and sum
    to the identity (imposed on whole rows), and every joint probability G[A(a|x), B(b|y)] is non-negative.
    """
    import cvxpy as cvx

    ax, by = _useful_answers(game)
    A_ops = [(x, int(a)) for x in range(game.nx) for a in ax[x]]
    B_ops = [(y, int(b)) for y in range(game.ny) for b in by[y]]
    nA, nB = len(A_ops), len(B_ops)
    n = 1 + nA + nB
    ia = np.arange(1, 1 + nA)
    ib = np.arange(1 + nA, n)
    SA = np.zeros((game.nx, nA))
    SB = np.zeros((game.ny, nB))
    for j, (x, _) in enumerate(A_ops):
        SA[x, j] = 1
    for j, (y, _) in enumerate(B_ops):
        SB[y, j] = 1
    ortho = np.zeros((n, n))
    ortho[np.ix_(ia, ia)] = SA.T @ SA - np.eye(nA)       # same question, different answers
    ortho[np.ix_(ib, ib)] = SB.T @ SB - np.eye(nB)
    C = np.zeros((nA, nB))
    for i, (x, a) in enumerate(A_ops):
        for j, (y, b) in enumerate(B_ops):
            C[i, j] = game.pi[x, y] * game.win[x, y, a, b]
    G = cvx.Variable((n, n), PSD=True)
    cons = [G[0, 0] == 1,
            SA @ G[ia, :] == np.ones((game.nx, 1)) @ G[0:1, :],
            SB @ G[ib, :] == np.ones((game.ny, 1)) @ G[0:1, :],
            cvx.multiply(ortho, G) == 0,
            G[ia, :][:, ib] >= 0]
    problem = cvx.Problem(cvx.Maximize(cvx.sum(cvx.multiply(C, G[ia, :][:, ib]))), cons)
    if solver == "CLARABEL" and n > 150:
        solver = "SCS"          # an interior-point solver needs memory of order n^4; the first-order solver does not
    if solver == "SCS":
        problem.solve(solver="SCS", eps=1e-7, max_iters=200000)
    else:
        problem.solve(solver=solver)
    return {"bound": float(problem.value), "status": problem.status, "matrix_size": n, "solver": solver}


def npa_upper_bound(game, level="1", solver="CLARABEL"):
    """The solver's value of the NPA relaxation at level 1 or 1+AB (an upper bound up to solver tolerance; see
    npa_level_one, and certified_upper_bound for a bound checked in exact arithmetic).

    Level 1 uses npa_level_one. Level 1+AB is built from operator monomials: the projectors A(a|x) and B(b|y) for
    all but the last useful answer of each question and their products A B. The moment matrix is real symmetric;
    entries that are the same operator product (after commuting A's past B's, P P = P and P P' = 0 within a
    measurement, and reversal) share one variable. Every probability is also constrained to be >= 0.
    """
    if level == "1":
        return npa_level_one(game, solver=solver)
    return _npa_monomial(game, level, solver)


def _moment_program(game, level="1"):
    """The relaxation in affine form, as exact integer data.

    Unknowns v: one per distinct operator monomial (after commuting A's past B's, P P = P, P P' = 0 inside one
    measurement, and identifying a monomial with its reverse, i.e. taking real parts). Returns a dict with
      n          side of the moment matrix
      coeff      (n*n) x len(v) sparse 0/1 matrix and const (n*n,) 0/1 vector: G(v) = reshape(const + coeff v)
      P, p0      every probability p(a, b | x, y) of a question that is asked, as P v + p0 (integer entries)
      c, c0      number of verticals x success probability = c v + c0 (integer entries)
      verticals  number of questions with non-zero probability (the game must weight them uniformly)
    """
    from scipy.sparse import lil_matrix

    ax, by = _useful_answers(game)
    A_ops = [(x, int(a)) for x in range(game.nx) for a in ax[x][:-1]]
    B_ops = [(y, int(b)) for y in range(game.ny) for b in by[y][:-1]]
    index = [((), ())] + [((o,), ()) for o in A_ops] + [((), (o,)) for o in B_ops]
    if level == "1+AB":
        index += [((oa,), (ob,)) for oa in A_ops for ob in B_ops]
    elif level != "1":
        raise ValueError("level must be '1' or '1+AB'")

    var = {}

    def monomial(aw, bw):
        """Variable index of <aw bw>, -1 for the identity, None for zero."""
        aw, bw = _reduce(aw), _reduce(bw)
        if aw is None or bw is None:
            return None
        key = min((aw, bw), (tuple(reversed(aw)), tuple(reversed(bw))))
        if key == ((), ()):
            return -1
        return var.setdefault(key, len(var))

    n = len(index)
    entries = {}
    for i, S in enumerate(index):
        for j, T in enumerate(index):
            entries[i, j] = monomial(tuple(reversed(S[0])) + T[0], tuple(reversed(S[1])) + T[1])

    def term(aw, bw, sign, into):
        k = monomial(aw, bw)
        if k is not None:
            into[k] = into.get(k, 0) + sign

    def prob(x, a, y, b):
        """p(a, b | x, y) as {variable index: integer coefficient}, -1 for the constant; also for the last answers,
        which have no operator of their own."""
        a_last, b_last = a == int(ax[x][-1]), b == int(by[y][-1])
        out = {}
        if not a_last and not b_last:
            term(((x, a),), ((y, b),), 1, out)
        elif a_last and not b_last:
            term((), ((y, b),), 1, out)
            for a2 in ax[x][:-1]:
                term(((x, int(a2)),), ((y, b),), -1, out)
        elif b_last and not a_last:
            term(((x, a),), (), 1, out)
            for b2 in by[y][:-1]:
                term(((x, a),), ((y, int(b2)),), -1, out)
        else:
            out[-1] = 1
            for a2 in ax[x][:-1]:
                term(((x, int(a2)),), (), -1, out)
            for b2 in by[y][:-1]:
                term((), ((y, int(b2)),), -1, out)
            for a2 in ax[x][:-1]:
                for b2 in by[y][:-1]:
                    term(((x, int(a2)),), ((y, int(b2)),), 1, out)
        return out

    require_uniform_questions(game)      # exact: a tolerance here would bound the wrong objective for a slightly non-uniform game
    probs, objective = [], {}
    for x in range(game.nx):
        for y in range(game.ny):
            if game.pi[x, y] == 0:
                continue
            for a in ax[x]:
                for b in by[y]:
                    p = prob(x, int(a), y, int(b))
                    if set(p) - {-1}:
                        probs.append(p)
                    if game.win[x, y, int(a), int(b)] > 0:
                        for k, c in p.items():
                            objective[k] = objective.get(k, 0) + c
    m = len(var)
    coeff = lil_matrix((n * n, m), dtype=np.int64)
    const = np.zeros(n * n, dtype=np.int64)
    for (i, j), k in entries.items():
        if k is None:
            continue
        if k == -1:
            const[i * n + j] = 1
        else:
            coeff[i * n + j, k] = 1
    P = lil_matrix((len(probs), m), dtype=np.int64)
    p0 = np.zeros(len(probs), dtype=np.int64)
    for r, p in enumerate(probs):
        for k, c in p.items():
            if k == -1:
                p0[r] = c
            else:
                P[r, k] = c
    c = np.zeros(m, dtype=np.int64)
    for k, v in objective.items():
        if k != -1:
            c[k] = v
    return {"n": n, "coeff": coeff.tocsr(), "const": const, "P": P.tocsr(), "p0": p0, "c": c, "c0": int(objective.get(-1, 0)),
            "verticals": int((game.pi > 0).sum())}


def _npa_monomial(game, level="1", solver="CLARABEL", duals=False, **settings):
    import cvxpy as cvx

    prog = _moment_program(game, level)
    n, V = prog["n"], prog["verticals"]
    v = cvx.Variable(len(prog["c"]))
    G = cvx.reshape(prog["coeff"].astype(float) @ v + prog["const"].astype(float), (n, n), order="C")
    constraints = [G >> 0, prog["P"].astype(float) @ v + prog["p0"].astype(float) >= 0]
    problem = cvx.Problem(cvx.Maximize((prog["c"].astype(float) @ v + prog["c0"]) / V), constraints)
    problem.solve(solver=solver, **settings)
    out = {"bound": float(problem.value), "status": problem.status, "matrix_size": n, "variables": len(prog["c"]), "solver": solver}
    if duals:
        out.update(program=prog, S=np.asarray(constraints[0].dual_value, dtype=float), mu=np.asarray(constraints[1].dual_value, dtype=float).ravel())
    return out


def _positive_definite_exact(M):
    """True when the symmetric integer matrix M (list of lists of Python ints) is positive definite.

    Fraction-free (Bareiss) elimination: after step k the pivot is the leading principal minor of order k + 1,
    computed without any rounding. All minors positive is Sylvester's criterion.
    """
    M = [row[:] for row in M]
    n, prev = len(M), 1
    for k in range(n):
        if M[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            Mi, Mk, mik = M[i], M[k], M[i][k]
            for j in range(i, n):       # symmetric: update the upper triangle and mirror it
                val = (Mi[j] * Mk[k] - mik * Mk[j]) // prev
                Mi[j] = val
                M[j][i] = val
        prev = M[k][k]
    return True


def correlation_bound_exact(N, digits=7):
    """An upper bound, checked in exact arithmetic, on max sum_(l,u) N[l,u] x_l . y_u over unit vectors of any dimension.

    That maximum is the largest value the correlation part sum N[l,u] <alpha_l beta_u> of a two-answer game can take
    with entanglement (Tsirelson's theorem), and the most that any strategy with unbiased answers can get from it.
    Weak duality: whenever Diag(y) - W is positive definite, W = [[0, N/2], [N^T/2, 0]], every Gram matrix G with unit
    diagonal has <W, G> <= sum_i y_i G_ii = sum_i y_i. A semidefinite solver proposes y; it is rounded up to multiples
    of 10^-digits and enlarged until the exact integer test of positive definiteness passes, so a poor proposal only
    weakens the bound.

    N: a matrix of integers. Returns (the bound as a Fraction, the solver's value, the solver's Gram matrix or None).
    """
    import cvxpy as cvx
    from fractions import Fraction

    N = np.asarray(N)
    assert np.array_equal(N, np.rint(N)), "integer coefficients are required"
    N = np.rint(N).astype(int)
    a, b = N.shape
    if a == 0 or b == 0 or not N.any():
        return Fraction(0), 0.0, None
    G = cvx.Variable((a + b, a + b), PSD=True)
    constraint = cvx.diag(G) == 1
    problem = cvx.Problem(cvx.Maximize(cvx.sum(cvx.multiply(N, G[:a, a:]))), [constraint])
    problem.solve(solver="CLARABEL")
    y = np.abs(np.asarray(constraint.dual_value, dtype=float))
    scale, margin = 10 ** digits, 1
    while margin <= 10 ** (digits + 2):
        k = [int(math.ceil(v * scale)) + margin for v in y]
        # 2 * scale * (Diag(y) - W): an integer matrix
        A = [[0] * (a + b) for _ in range(a + b)]
        for i in range(a + b):
            A[i][i] = 2 * k[i]
        for i in range(a):
            for j in range(b):
                A[i][a + j] = A[a + j][i] = -int(N[i, j]) * scale
        if _positive_definite_exact(A):
            return Fraction(sum(k), scale), float(problem.value), G.value
        margin *= 10
    return Fraction(int(np.abs(N).sum())), float(problem.value), G.value      # the trivial bound; not reached in practice


def certified_upper_bound(game, level="1+AB", bits=44, solver="CLARABEL"):
    """An upper bound on the entangled value that does not rely on the accuracy of the numerical solver.

    The solver's dual solution of the relaxation is rounded to rationals with denominator 2**bits, shifted until it
    is exactly feasible, and the bound is then evaluated in exact integer arithmetic:

        for every quantum strategy, with v its vector of moments (real parts, so |v_k| <= 1), G(v) its moment matrix
        (positive semidefinite) and p(v) = P v + p0 its probabilities (non-negative),

            V * (success probability) = c v + c0
                                      = c0 + <S, G0> + mu p0  +  r v  -  <S, G(v)>  -  mu p(v)
                                     <= c0 + <S, G0> + mu p0  +  sum_k |r_k|

        for ANY positive semidefinite S and non-negative mu, where G0 = G(0) and r = c + (coeff^T S) + P^T mu is
        whatever is left over. A good dual solution makes r nearly zero; a bad one only makes the bound weaker.

    S is checked to be positive definite by exact elimination (_positive_definite_exact). Returns a dict with the
    bound as a Fraction ('upper_exact'), as a float rounded up ('upper'), and the solver's own value for comparison.
    """
    from fractions import Fraction
    import math

    settings = {"tol_gap_abs": 1e-11, "tol_gap_rel": 1e-11, "tol_feas": 1e-11, "max_iter": 500} if solver == "CLARABEL" else {}
    sol = _npa_monomial(game, level, solver, duals=True, **settings)
    prog, n, V = sol["program"], sol["matrix_size"], sol["program"]["verticals"]
    scale = 1 << bits
    # the solver maximised (c v + c0) / V, so its multipliers are those of the bound divided by V
    S = (sol["S"] + sol["S"].T) / 2 * V
    mu = np.clip(sol["mu"] * V, 0, None)
    Sint = [[int(round(S[i, j] * scale)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i):
            Sint[i][j] = Sint[j][i]
    mu_int = [int(round(m * scale)) for m in mu]
    shift = max(0.0, -float(np.linalg.eigvalsh(S).min())) + 2.0 ** (-bits + 8)
    for _ in range(60):
        d = int(math.ceil(shift * scale))
        trial = [[Sint[i][j] + (d if i == j else 0) for j in range(n)] for i in range(n)]
        if _positive_definite_exact(trial):
            break
        shift *= 2
    else:
        raise RuntimeError("no positive definite dual matrix found")
    flat = [trial[i][j] for i in range(n) for j in range(n)]
    coeff, P = prog["coeff"].tocsc(), prog["P"].tocsc()
    total = int(prog["c0"]) * scale + sum(f * int(g) for f, g in zip(flat, prog["const"])) + sum(m * int(q) for m, q in zip(mu_int, prog["p0"]))
    leftover = 0
    for k in range(coeff.shape[1]):
        r = int(prog["c"][k]) * scale
        lo, hi = coeff.indptr[k], coeff.indptr[k + 1]
        r += sum(flat[i] * int(x) for i, x in zip(coeff.indices[lo:hi], coeff.data[lo:hi]))
        lo, hi = P.indptr[k], P.indptr[k + 1]
        r += sum(mu_int[i] * int(x) for i, x in zip(P.indices[lo:hi], P.data[lo:hi]))
        leftover += abs(r)
    upper = Fraction(total + leftover, scale * V)
    as_float = float(np.nextafter(float(upper), np.inf))
    return {"upper_exact": upper, "upper": as_float, "upper_times_verticals": float(upper * V), "solver_value": sol["bound"], "status": sol["status"],
            "matrix_size": n, "variables": sol["variables"], "diagonal_shift": d / scale, "leftover_times_verticals": leftover / scale, "bits": bits,
            "level": level}


# ----------------------------------------------------------------------------- quantum lower bound (see-saw)

def _best_povm(X):
    """POVM {E_a} maximising sum_a Tr(E_a X_a) for Hermitian X_a."""
    d = X[0].shape[0]
    if len(X) == 1:
        return [np.eye(d, dtype=complex)]
    if len(X) == 2:  # closed form: project onto the positive part of X_0 - X_1
        w, V = np.linalg.eigh(X[0] - X[1])
        P = (V[:, w > 0] @ V[:, w > 0].conj().T) if (w > 0).any() else np.zeros((d, d), dtype=complex)
        return [P, np.eye(d) - P]
    import cvxpy as cvx

    if all(np.abs(np.imag(x)).max() < 1e-13 for x in X):   # real problem: reuse one compiled program per (outcomes, d)
        prob, params, E = _real_povm_program(len(X), d)
        for prm, x in zip(params, X):
            prm.value = np.real(x + x.T) / 2
        prob.solve(solver="CLARABEL")
        values = [e.value for e in E]
    else:
        E = [cvx.Variable((d, d), hermitian=True) for _ in X]
        cons = [e >> 0 for e in E] + [sum(E) == np.eye(d)]
        prob = cvx.Problem(cvx.Maximize(cvx.real(sum(cvx.trace(e @ x) for e, x in zip(E, X)))), cons)
        prob.solve(solver="CLARABEL")
        values = [e.value for e in E]
    out = []
    for v in values:  # clean numerical noise so that the POVM is exactly valid
        m = (v + v.conj().T) / 2
        w, V = np.linalg.eigh(m)
        out.append((V * np.clip(w, 0, None)) @ V.conj().T)
    S = sum(out)
    w, V = np.linalg.eigh(S)
    R = (V * (1 / np.sqrt(w))) @ V.conj().T
    return [R @ m @ R for m in out]


_POVM_PROGRAMS = {}


def _real_povm_program(k, d):
    """A cached cvxpy program for the best real POVM with k outcomes in dimension d; the X_a are parameters."""
    import cvxpy as cvx

    if (k, d) not in _POVM_PROGRAMS:
        params = [cvx.Parameter((d, d), symmetric=True) for _ in range(k)]
        E = [cvx.Variable((d, d), PSD=True) for _ in range(k)]
        prob = cvx.Problem(cvx.Maximize(sum(cvx.trace(e @ x) for e, x in zip(E, params))), [sum(E) == np.eye(d)])
        _POVM_PROGRAMS[k, d] = (prob, params, E)
    return _POVM_PROGRAMS[k, d]


def _random_povm(k, d, rng, real=False):
    """k random orthogonal projectors summing to the identity (some may be zero when k > d)."""
    z = rng.normal(size=(d, d)) + (0 if real else 1j) * rng.normal(size=(d, d))
    Q, _ = np.linalg.qr(z)
    labels = rng.integers(0, k, size=d)
    return [(Q[:, labels == a] @ Q[:, labels == a].conj().T) for a in range(k)]


def strategy_value(game, psi, E, F, ax, by):
    """Success probability of an explicit quantum strategy, computed directly from the definition."""
    val = 0.0
    for x in range(game.nx):
        for y in range(game.ny):
            if game.pi[x, y] == 0:
                continue
            for ia, a in enumerate(ax[x]):
                for ib, b in enumerate(by[y]):
                    if game.win[x, y, int(a), int(b)] > 0:
                        val += game.pi[x, y] * np.real(np.einsum("ij,ik,jl,kl->", psi.conj(), E[x][ia], F[y][ib], psi))
    return float(val)


def seesaw_lower_bound(game, d=2, restarts=30, iters=200, seed=0, tol=1e-10, real=False):
    """Best entangled strategy found with local dimension d, by alternating optimisation.

    Each step is optimal given the rest: voice A's measurements, then voice B's, then the shared state (the top
    eigenvector of the game operator). The returned value is recomputed from the final strategy and is a true lower
    bound on the entangled value; the search itself can miss the optimum. real=True restricts the search to real
    states and measurements, which is much faster when a question has more than two answers.
    """
    rng = np.random.default_rng(seed)
    ax, by = _useful_answers(game)
    best = {"value": -1.0}
    for _ in range(restarts):
        F = [_random_povm(len(by[y]), d, rng, real) for y in range(game.ny)]
        z = rng.normal(size=(d, d)) + (0 if real else 1j) * rng.normal(size=(d, d))
        psi = z / np.linalg.norm(z)
        last = -1.0
        E = None
        for _ in range(iters):
            E = []
            for x in range(game.nx):
                X = []
                for a in ax[x]:
                    m = np.zeros((d, d), dtype=complex)
                    for y in range(game.ny):
                        if game.pi[x, y] == 0:
                            continue
                        for ib, b in enumerate(by[y]):
                            if game.win[x, y, int(a), int(b)] > 0:
                                m += game.pi[x, y] * np.einsum("ik,jk,lj->il", psi, F[y][ib], psi.conj())
                    X.append((m + m.conj().T) / 2)
                E.append(_best_povm(X))
            F = []
            for y in range(game.ny):
                Y = []
                for b in by[y]:
                    m = np.zeros((d, d), dtype=complex)
                    for x in range(game.nx):
                        if game.pi[x, y] == 0:
                            continue
                        for ia, a in enumerate(ax[x]):
                            if game.win[x, y, int(a), int(b)] > 0:
                                m += game.pi[x, y] * np.einsum("ik,kj,il->jl", E[x][ia], psi, psi.conj())
                    Y.append((m + m.conj().T) / 2)
                F.append(_best_povm(Y))
            B = np.zeros((d * d, d * d), dtype=complex)
            for x in range(game.nx):
                for y in range(game.ny):
                    if game.pi[x, y] == 0:
                        continue
                    for ia, a in enumerate(ax[x]):
                        for ib, b in enumerate(by[y]):
                            if game.win[x, y, int(a), int(b)] > 0:
                                B += game.pi[x, y] * np.kron(E[x][ia], F[y][ib])
            w, V = np.linalg.eigh((B + B.conj().T) / 2)
            psi = V[:, -1].reshape(d, d)
            if w[-1] - last < tol:
                break
            last = w[-1]
        val = strategy_value(game, psi, E, F, ax, by)
        if val > best["value"]:
            best = {"value": val, "psi": psi, "E": E, "F": F, "d": d}
    s = np.linalg.svd(best["psi"], compute_uv=False) ** 2
    best["schmidt_probabilities"] = [float(v) for v in s]
    best["entanglement_ebits"] = float(-(s[s > 1e-15] * np.log2(s[s > 1e-15])).sum())
    return best


# ----------------------------------------------------------------------------- further tools

def no_signalling_value(game):
    """Largest success probability of any no-signalling behaviour (a linear program); an upper bound on every theory."""
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix

    ax, by = _useful_answers(game)
    edges = [(x, y) for x in range(game.nx) for y in range(game.ny) if game.pi[x, y] > 0]
    idx, n = {}, 0
    for (x, y) in edges:
        for a in ax[x]:
            for b in by[y]:
                idx[x, y, int(a), int(b)] = n; n += 1
    ma, mb = {}, {}
    for x in range(game.nx):
        for a in ax[x]:
            ma[x, int(a)] = n; n += 1
    for y in range(game.ny):
        for b in by[y]:
            mb[y, int(b)] = n; n += 1
    rows, rhs = [], []
    for (x, y) in edges:
        for a in ax[x]:   # sum_b p(a, b | x, y) = pA(a | x)
            rows.append({**{idx[x, y, int(a), int(b)]: 1.0 for b in by[y]}, ma[x, int(a)]: -1.0}); rhs.append(0.0)
        for b in by[y]:
            rows.append({**{idx[x, y, int(a), int(b)]: 1.0 for a in ax[x]}, mb[y, int(b)]: -1.0}); rhs.append(0.0)
    for x in range(game.nx):
        rows.append({ma[x, int(a)]: 1.0 for a in ax[x]}); rhs.append(1.0)
    for y in range(game.ny):
        rows.append({mb[y, int(b)]: 1.0 for b in by[y]}); rhs.append(1.0)
    A = lil_matrix((len(rows), n))
    for r, c in enumerate(rows):
        for k, v in c.items():
            A[r, k] = v
    cost = np.zeros(n)
    for (x, y, a, b), k in idx.items():
        if game.win[x, y, a, b] > 0:
            cost[k] = -game.pi[x, y]
    res = linprog(cost, A_eq=A.tocsr(), b_eq=rhs, bounds=(0, 1), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun)


def require_uniform_questions(game):
    """Raise unless every asked question has EXACTLY the same probability and every payoff is exactly 0 or 1.

    The routines that work in integer arithmetic count wins and divide by the number of verticals, so a game whose
    weights differ even slightly would be bounded for the wrong objective (found by the second review: a tolerance
    here once let a perturbed game through)."""
    weights = game.pi[game.pi > 0]
    if weights.size == 0 or not np.all(weights == weights.flat[0]):
        raise ValueError("this routine needs exactly equal probabilities for all asked questions")
    if not np.all((game.win == 0) | (game.win == 1)):
        raise ValueError("this routine needs payoffs that are exactly 0 or 1")


def no_signalling_wins_upper_exact(game, denominators=(1, 2, 3, 4, 6, 12, 60, 420, 10**4, 10**6)):
    """An upper bound, as an exact Fraction, on (number of verticals) x (no-signalling value) of a uniform 0/1 game.

    The linear program of no_signalling_value has a dual: numbers s[x, y, a] and t[x, y, b], one for each asked
    question pair and answer, with s[x, y, a] + t[x, y, b] + win[x, y, a, b] <= 0 for all a, b. For any such numbers
    every no-signalling behaviour wins at most
        - sum_x min_a sum_y s[x, y, a]  -  sum_y min_b sum_x t[x, y, b]
    verticals (multiply each constraint of the behaviour by its number and add; all probabilities are non-negative).
    A floating-point solver proposes s and t; they are rounded to fractions, repaired so that the inequality holds
    exactly, and the bound is evaluated in rational arithmetic. Its correctness does not depend on the solver; only
    its tightness does. All answers are kept (no reduction to undominated answers).
    """
    from fractions import Fraction
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix

    require_uniform_questions(game)
    edges = [(x, y) for x in range(game.nx) for y in range(game.ny) if game.pi[x, y] > 0]
    na, nb = game.na, game.nb
    n_p = len(edges) * na * nb
    col_a = {(x, a): n_p + x * na + a for x in range(game.nx) for a in range(na)}
    col_b = {(y, b): n_p + game.nx * na + y * nb + b for y in range(game.ny) for b in range(nb)}
    n = n_p + game.nx * na + game.ny * nb
    rows, rhs = [], []
    for e, (x, y) in enumerate(edges):
        for a in range(na):
            rows.append({**{(e * na + a) * nb + b: 1.0 for b in range(nb)}, col_a[x, a]: -1.0}); rhs.append(0.0)
        for b in range(nb):
            rows.append({**{(e * na + a) * nb + b: 1.0 for a in range(na)}, col_b[y, b]: -1.0}); rhs.append(0.0)
    for x in range(game.nx):
        rows.append({col_a[x, a]: 1.0 for a in range(na)}); rhs.append(1.0)
    for y in range(game.ny):
        rows.append({col_b[y, b]: 1.0 for b in range(nb)}); rhs.append(1.0)
    A = lil_matrix((len(rows), n))
    for r, c in enumerate(rows):
        for k, v in c.items():
            A[r, k] = v
    cost = np.zeros(n)
    win = {}
    for e, (x, y) in enumerate(edges):
        for a in range(na):
            for b in range(nb):
                win[e, a, b] = int(game.win[x, y, a, b])
                cost[(e * na + a) * nb + b] = -float(win[e, a, b])
    res = linprog(cost, A_eq=A.tocsr(), b_eq=rhs, bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    proposal = np.asarray(res.eqlin.marginals, dtype=float)[: len(edges) * (na + nb)].reshape(len(edges), na + nb)
    best = None
    for sign in (1.0, -1.0):
        for den in denominators:
            s = [[Fraction(sign * float(v)).limit_denominator(den) for v in row[:na]] for row in proposal]
            t = [[Fraction(sign * float(v)).limit_denominator(den) for v in row[na:]] for row in proposal]
            for e in range(len(edges)):                       # repair: make s + t + win <= 0 hold exactly
                excess = max(s[e][a] + t[e][b] + win[e, a, b] for a in range(na) for b in range(nb))
                if excess > 0:
                    s[e] = [v - excess for v in s[e]]
            bound = Fraction(0)
            for x in range(game.nx):
                mine = [e for e, (x2, _) in enumerate(edges) if x2 == x]
                if mine:
                    bound -= min(sum(s[e][a] for e in mine) for a in range(na))
            for y in range(game.ny):
                mine = [e for e, (_, y2) in enumerate(edges) if y2 == y]
                if mine:
                    bound -= min(sum(t[e][b] for e in mine) for b in range(nb))
            if best is None or bound < best:
                best = bound
    return best


def subgame(game, X, Y):
    """The game restricted to the questions X (voice A) and Y (voice B), uniform over the asked pairs that remain."""
    X, Y = list(X), list(Y)
    pi = (game.pi[np.ix_(X, Y)] > 0).astype(float)
    if pi.sum() == 0:
        return None
    labels = dict(game.labels)
    labels["x"] = [game.labels["x"][i] for i in X]
    labels["y"] = [game.labels["y"][j] for j in Y]
    return Game(pi / pi.sum(), game.win[np.ix_(X, Y)], labels)


def behaviour(game, strategy):
    """p[x, y, a, b] of an explicit quantum strategy (a, b index the useful answers), built with Kronecker products."""
    ax, by = _useful_answers(game)
    d = strategy["d"]
    rho = np.outer(strategy["psi"].reshape(-1), strategy["psi"].reshape(-1).conj())
    P = {}
    for x in range(game.nx):
        for y in range(game.ny):
            P[x, y] = np.array([[np.real(np.trace(rho @ np.kron(strategy["E"][x][ia], strategy["F"][y][ib])))
                                 for ib in range(len(by[y]))] for ia in range(len(ax[x]))])
    return P, ax, by


def check_strategy(game, strategy, tol=1e-9):
    """Independent validity checks of a quantum strategy; returns its value recomputed from the behaviour."""
    d = strategy["d"]
    assert abs(np.linalg.norm(strategy["psi"]) - 1) < tol
    for ops in list(strategy["E"]) + list(strategy["F"]):
        assert np.allclose(sum(ops), np.eye(d), atol=1e-8)
        for m in ops:
            assert np.allclose(m, m.conj().T, atol=1e-8) and np.linalg.eigvalsh((m + m.conj().T) / 2).min() > -1e-8
    P, ax, by = behaviour(game, strategy)
    value = 0.0
    for (x, y), p in P.items():
        assert p.min() > -1e-9 and abs(p.sum() - 1) < 1e-8
        if game.pi[x, y] > 0:
            for ia, a in enumerate(ax[x]):
                for ib, b in enumerate(by[y]):
                    value += game.pi[x, y] * game.win[x, y, int(a), int(b)] * p[ia, ib]
    for x in range(game.nx):          # no-signalling: A's marginal must not depend on B's question, and vice versa
        m = [P[x, y].sum(axis=1) for y in range(game.ny)]
        assert max(np.abs(mi - m[0]).max() for mi in m) < 1e-8
    for y in range(game.ny):
        m = [P[x, y].sum(axis=0) for x in range(game.nx)]
        assert max(np.abs(mi - m[0]).max() for mi in m) < 1e-8
    return float(value)


def white_noise_visibility(game, strategy, classical):
    """(v, value on white noise): the visibility v at which the strategy stops beating `classical`.

    With the entangled state replaced by v * state + (1 - v) * (maximally mixed state) and the measurements unchanged,
    the success probability is v * (strategy value) + (1 - v) * (value on white noise); an advantage needs more than v.
    """
    ax, by = _useful_answers(game)
    d = strategy["d"]
    quantum = check_strategy(game, strategy)
    noise = 0.0
    for x in range(game.nx):
        for y in range(game.ny):
            for ia, a in enumerate(ax[x]):
                for ib, b in enumerate(by[y]):
                    if game.pi[x, y] > 0 and game.win[x, y, int(a), int(b)] > 0:
                        noise += game.pi[x, y] * np.real(np.trace(strategy["E"][x][ia])) * np.real(np.trace(strategy["F"][y][ib])) / d**2
    return float((classical - noise) / (quantum - noise)), float(noise)


def _as_pairs(m):
    """A complex matrix as nested [real, imaginary] pairs, rounded to 12 decimals."""
    return [[[round(float(z.real), 12), round(float(z.imag), 12)] for z in row] for row in np.asarray(m)]


def export_strategy(game, strategy, path, value, classical, name=str):
    """Write a strategy as JSON so that anyone can recompute its value from the definition with a few lines of code.

    name: function that turns a question or answer label of the game into the key used in the file.
    """
    import json

    ax, by = _useful_answers(game)
    xs, ys, la, lb = game.labels["x"], game.labels["y"], game.labels["a"], game.labels["b"]
    with open(path, "w") as fh:
        json.dump({
            "note": "psi[i][j] is the amplitude of |i>_lower |j>_upper. For the lower voice on note X, lower_voice[X][Y] is the operator of the "
                    "answer 'move to Y'; the operators of one note sum to the identity. p(Y, Y' | X, X') = <psi| E[X][Y] (x) F[X'][Y'] |psi>. "
                    "Entries are [real, imaginary], rounded to 12 decimals.",
            "psi": _as_pairs(strategy["psi"]),
            "lower_voice": {name(xs[x]): {name(la[int(a)]): _as_pairs(strategy["E"][x][ia]) for ia, a in enumerate(ax[x])} for x in range(game.nx)},
            "upper_voice": {name(ys[y]): {name(lb[int(b)]): _as_pairs(strategy["F"][y][ib]) for ib, b in enumerate(by[y])} for y in range(game.ny)},
            "value": value, "classical_value": classical,
        }, fh, indent=1)


def certificate_summary(game, level="1+AB"):
    """certified_upper_bound as plain numbers and strings, for a JSON file."""
    c = certified_upper_bound(game, level)
    return {"certified_upper_bound": c["upper"], "certified_upper_bound_exact_fraction": f"{c['upper_exact'].numerator}/{c['upper_exact'].denominator}",
            "certified_at_level": level, "relaxation_value_returned_by_solver": c["solver_value"], "solver_status": c["status"],
            "moment_matrix_size": c["matrix_size"]}


# ----------------------------------------------------------------------------- the same game without range limits

MAJOR_SCALE = (0, 2, 4, 5, 7, 9, 11)
GENERIC_SEVEN = {0: 0, 2: 4, 4: 7, 5: 9}   # generic interval in scale steps -> a representative size in semitones


def circle_game(scale=MAJOR_SCALE, generic=False, repeats=False, spelled=False):
    """The stepwise private-note game on the pitch classes of a scale, with no range limits.

    Each voice holds one scale degree (the lower voice sounds below the upper one, in another octave) and must move
    one scale step up or down (with repeats=True it may also stay). A vertical (l, u) is valid when the interval from
    l up to u is consonant; the unison of pitch classes is the octave. The move wins when the new vertical is
    consonant, the voices do not both stay, the same perfect consonance is not sounded twice in a row with both
    voices moving, and a perfect consonance is not entered by similar motion (the same rules as counterpoint.py).

    generic=False judges every interval by its size in semitones. generic=True (seven-note scales) judges it by its
    size in scale steps: octaves and fifths perfect, thirds and sixths imperfect, everything else dissonant. For the
    major scale the two differ only at the diminished fifth between the 7th and 4th degrees.
    spelled=True (seven-note scales, with generic=False) asks for both: the right size in semitones and the right
    spelling, so that an augmented second (three semitones across two adjacent scale degrees, as A flat to B in C
    harmonic minor) is not taken for a minor third. For the major scale this changes nothing.

    Answers: index 0 = one step up, index 1 = one step down, index 2 (repeats only) = stay.
    """
    scale = tuple(scale)
    n = len(scale)
    if (generic or spelled) and n != 7:
        raise ValueError("generic and spelled intervals are defined here for seven-note scales")
    if generic and spelled:
        raise ValueError("choose generic or spelled")
    sizes = {0: (0,), 2: (3, 4), 4: (7,), 5: (8, 9)}       # scale steps -> semitone sizes of a correctly spelled consonance

    def interval(l, u):
        if generic:
            return GENERIC_SEVEN.get((u - l) % n, 1)
        semitones = (scale[u % n] - scale[l % n]) % 12
        if spelled and semitones not in sizes.get((u - l) % n, ()):
            return 1                                         # a dissonance
        return semitones

    moves = (+1, -1, 0) if repeats else (+1, -1)
    win = np.zeros((n, n, len(moves), len(moves)))
    pi = np.zeros((n, n))
    for l in range(n):
        for u in range(n):
            before = interval(l, u)
            if before not in cp.CONSONANT:
                continue
            pi[l, u] = 1.0
            for a, dl in enumerate(moves):
                for b, du in enumerate(moves):
                    after = interval(l + dl, u + du)
                    similar = dl == du and dl != 0
                    if after not in cp.CONSONANT or (dl == 0 and du == 0):
                        continue
                    if before in cp.PERFECT and after == before and dl != 0 and du != 0:
                        continue
                    if after in cp.PERFECT and similar:
                        continue
                    win[l, u, a, b] = 1.0
    verticals = int(pi.sum())
    return Game(pi / pi.sum(), win, {"x": list(range(n)), "y": list(range(n)), "a": ["up", "down", "stay"][:len(moves)],
                                     "b": ["up", "down", "stay"][:len(moves)], "verticals": verticals,
                                     "dead_ends": [(l, u) for l in range(n) for u in range(n) if pi[l, u] > 0 and win[l, u].sum() == 0],
                                     "scale": scale, "generic": generic, "spelled": spelled})


def analyse(game, seesaw_dims=(2, 3), restarts=30, iters=300, seed=20, max_ab_size=150):
    """Classical value, no-signalling value and, where they differ, relaxation values and an explicit strategy.

    Returns a dict. 'advantage' is
      True   when an explicit entangled strategy, re-checked from its definition, beats the classical value by > 1e-6;
      False  when there is a perfect classical plan, or an exactly checked bound on the no-signalling value equals
             the classical value, or the game is a circulant correlation game whose largest Fourier coefficient is
             the constant or the alternating one (a written plan is then optimal, PROOFS.md C12.1);
      None   when undecided. This includes games in which a solver's relaxation value equals the classical value:
             that is numerical evidence against an advantage, and 'decided by' says so, but it is not a proof.
    """
    V = game.labels.get("verticals", int((game.pi > 0).sum()))
    c, f, g, method = classical_value(game)
    out = {"verticals": V, "dead ends": len(game.labels.get("dead_ends", [])), "classical": c, "classical x verticals": c * V,
           "no-signalling": None, "NPA 1": None, "NPA 1+AB": None, "entangled (explicit strategy)": None, "advantage": False,
           "decided by": "perfect classical plan", "solver status": "", "classical plan": (f, g)}
    if c > 1 - 1e-9:
        return out
    out["no-signalling"] = no_signalling_value(game)
    wins = int(round(c * V))
    assert abs(c * V - wins) < 1e-9
    if no_signalling_wins_upper_exact(game) == wins:
        out["decided by"] = "no-signalling value = classical value (exact)"
        return out
    if out["no-signalling"] < c + 1e-7:   # the linear program agrees with the classical value but the exact check did not close
        out["advantage"] = None
        out["decided by"] = "undecided: no-signalling value = classical value numerically, not proved"
        return out
    if game.na == 2 and game.nb == 2 and game.nx == game.ny:
        const, M, mA, mB = xor_form(game)
        if max(np.abs(mA).max(), np.abs(mB).max()) < 1e-12 and all(np.allclose(np.roll(M[0], x), M[x], atol=1e-12) for x in range(game.nx)):
            sizes = np.abs(circulant_xor_quantum_value(game)[2])
            if sizes[0] >= sizes.max() - 1e-12 or (game.nx % 2 == 0 and sizes[game.nx // 2] >= sizes.max() - 1e-12):
                out["decided by"] = "closed form: the largest Fourier coefficient is the constant or the alternating one, so a written plan is optimal"
                return out
    u1 = npa_level_one(game)
    out["NPA 1"] = u1["bound"]
    out["solver status"] = f"level 1: {u1['status']} ({u1['solver']})"
    tol = 1e-6 if u1["solver"] == "CLARABEL" else 2e-5
    if u1["bound"] < c + tol:
        out["advantage"] = None
        out["decided by"] = "undecided: level-1 relaxation value = classical value (numerical evidence against an advantage, not a proof)"
        return out
    ax, by = _useful_answers(game)
    binary = all(len(v) <= 2 for v in ax + by)
    nA, nB = sum(len(a) - 1 for a in ax), sum(len(b) - 1 for b in by)
    upper = u1["bound"]
    if 1 + nA + nB + nA * nB <= max_ab_size:
        u2 = npa_upper_bound(game, "1+AB")
        out["NPA 1+AB"] = u2["bound"]
        out["solver status"] += f"; level 1+AB: {u2['status']}"
        upper = min(upper, out["NPA 1+AB"])
    best = None
    for i, d in enumerate(seesaw_dims):
        if binary:
            s = seesaw_lower_bound(game, d=d, restarts=restarts, iters=iters, seed=seed + i)
        else:   # more than two answers: each step solves small semidefinite programs, so search real strategies only
            s = seesaw_lower_bound(game, d=d, restarts=max(6, restarts // 4), iters=120, seed=seed + i, real=True)
        v = check_strategy(game, s)
        if best is None or v > best[0]:
            best = (v, s)
    out["entangled (explicit strategy)"] = best[0]
    out["strategy"] = best[1]
    out["advantage"] = True if best[0] > c + 1e-6 else None
    out["decided by"] = ("explicit entangled strategy" if out["advantage"] else
                         "undecided: level-1+AB relaxation value = classical value (numerical evidence against an advantage, not a proof)"
                         if upper < c + tol else "undecided")
    return out


def xor_form(game):
    """Write a game with two answers per question as a constant plus correlations and marginals.

    With alpha, beta = +1 for answer 0 and -1 for answer 1, the success probability of any behaviour is
        const + sum_xy M[x, y] <alpha_x beta_y> + sum_x mA[x] <alpha_x> + sum_y mB[y] <beta_y>.
    When mA and mB vanish the success probability is a function of the correlations alone, and the game has the value
    of an XOR game: by Tsirelson's theorem the correlations <alpha_x beta_y> reachable with entanglement are exactly the
    inner products u_x . v_y of unit vectors. (Single verticals need not be XOR conditions; only the sum matters.)
    """
    assert game.na == 2 and game.nb == 2
    s = np.array([1.0, -1.0])
    const = float((game.pi[:, :, None, None] * game.win).sum() / 4)
    M = np.einsum("xy,xyab,a,b->xy", game.pi, game.win, s, s) / 4
    mA = np.einsum("xy,xyab,a->x", game.pi, game.win, s) / 4
    mB = np.einsum("xy,xyab,b->y", game.pi, game.win, s) / 4
    return const, M, mA, mB


def circulant_xor_quantum_value(game):
    """Exact entangled value of a correlation-only game whose coefficient matrix is circulant: const + n max_k |eigenvalue_k|.

    Upper bound: sum_xy M[x, y] u_x . v_y <= ||M|| sqrt(sum |u_x|^2) sqrt(sum |v_y|^2) = n ||M||, and the spectral norm of a
    circulant matrix is its largest eigenvalue magnitude. The Fourier strategy below reaches it.

    Returns (value, k, eigenvalues). The optimum is reached with one maximally entangled qubit pair and measurement
    directions that turn by 2 pi k / n per scale step (a discrete Fourier mode of the scale).
    """
    const, M, mA, mB = xor_form(game)
    n = M.shape[0]
    assert np.abs(mA).max() < 1e-12 and np.abs(mB).max() < 1e-12, "single-voice terms do not cancel"
    row = M[0]
    assert all(np.allclose(np.roll(row, x), M[x]) for x in range(n)), "not circulant"
    eig = np.array([sum(row[d] * np.exp(2j * np.pi * k * d / n) for d in range(n)) for k in range(n)])
    k = int(np.argmax(np.abs(eig)))
    return float(const + n * np.abs(eig[k])), k, eig


def fourier_strategy(game, k=None):
    """The explicit one-ebit strategy for a circulant XOR game: angles that advance by 2 pi k / n per scale step.

    Voice A at degree x measures the observable cos(t) Z + sin(t) X with t = 2 pi k x / n on its half of
    (|00> + |11>)/sqrt(2); voice B at degree y measures the same form with t = 2 pi k y / n + phase, where the phase is
    minus the argument of the k-th eigenvalue. Answer 0 (up) is the +1 outcome. Returned in the format of
    seesaw_lower_bound so that check_strategy can verify it.
    """
    value, kbest, eig = circulant_xor_quantum_value(game)
    k = kbest if k is None else k
    n = game.nx
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def povm(t):
        obs = np.cos(t) * Z + np.sin(t) * X
        return [(I2 + obs) / 2, (I2 - obs) / 2]

    phase = -np.angle(eig[k])
    E = [povm(2 * np.pi * k * x / n) for x in range(n)]
    F = [povm(2 * np.pi * k * y / n + phase) for y in range(n)]
    psi = np.array([[1, 0], [0, 1]], dtype=complex) / np.sqrt(2)
    return {"psi": psi, "E": E, "F": F, "d": 2, "k": k, "phase": float(phase), "state_angle": float(np.pi / 4),
            "angles_A": [2 * np.pi * k * x / n for x in range(n)], "angles_B": [2 * np.pi * k * y / n + phase for y in range(n)]}


def planar_value(game, state_angle, angles_a, angles_b):
    """Success probability of the real two-qubit strategy cos(s)|00> + sin(s)|11> with observables cos(t) Z + sin(t) X.

    Uses <alpha_x beta_y> = cos a_x cos b_y + sin(2s) sin a_x sin b_y and <alpha_x> = cos(2s) cos a_x (same for beta).
    Only for games in which every question has exactly two useful answers.
    """
    const, M, mA, mB = xor_form(game)
    a, b = np.asarray(angles_a, dtype=float), np.asarray(angles_b, dtype=float)
    corr = np.outer(np.cos(a), np.cos(b)) + np.sin(2 * state_angle) * np.outer(np.sin(a), np.sin(b))
    return float(const + (M * corr).sum() + np.cos(2 * state_angle) * (mA @ np.cos(a) + mB @ np.cos(b)))


def best_planar_strategy(game, restarts=200, seed=0):
    """Maximise planar_value over the state angle and all measurement angles (BFGS from random starts).

    Returns (value, state_angle, angles_a, angles_b). A search, so only a lower bound on the entangled value.
    """
    from scipy.optimize import minimize

    ax, by = _useful_answers(game)
    assert all(len(v) == 2 for v in ax + by) and game.na == 2 and game.nb == 2
    rng = np.random.default_rng(seed)
    nx, ny = game.nx, game.ny

    def neg(p):
        return -planar_value(game, p[0], p[1:1 + nx], p[1 + nx:])

    best = None
    for _ in range(restarts):
        p0 = np.concatenate([[rng.uniform(0.3, 1.2)], rng.uniform(0, 2 * np.pi, nx + ny)])
        res = minimize(neg, p0, method="BFGS", options={"gtol": 1e-10, "maxiter": 2000})
        if best is None or res.fun < best.fun:
            best = res
    p = best.x
    s = float(np.mod(p[0], np.pi))
    return -float(best.fun), s, [float(t) for t in np.mod(p[1:1 + nx], 2 * np.pi)], [float(t) for t in np.mod(p[1 + nx:], 2 * np.pi)]


def expand_strategy(game, strategy):
    """The measurements of a strategy indexed by ALL answers of the game (zero operators for the answers it never gives)."""
    ax, by = _useful_answers(game)
    d = strategy["d"]
    zero = np.zeros((d, d), dtype=complex)
    E = [[zero] * game.na for _ in range(game.nx)]
    F = [[zero] * game.nb for _ in range(game.ny)]
    for x in range(game.nx):
        E[x] = list(E[x])
        for ia, a in enumerate(ax[x]):
            E[x][int(a)] = strategy["E"][x][ia]
    for y in range(game.ny):
        F[y] = list(F[y])
        for ib, b in enumerate(by[y]):
            F[y][int(b)] = strategy["F"][y][ib]
    return strategy["psi"], E, F


def full_strategy_value(game, psi, E, F):
    """Success probability in `game` of a strategy given over all answers (E[x][a], F[y][b]); checks that it is valid.

    Used to carry a strategy from one game to another with the same questions and at least the same answers, for
    example from the stepwise game to the game in which repeated notes are also allowed.
    """
    d = psi.shape[0]
    assert abs(np.linalg.norm(psi) - 1) < 1e-9
    for ops in list(E) + list(F):
        assert np.allclose(sum(ops), np.eye(d), atol=1e-8)
        assert all(np.linalg.eigvalsh((m + m.conj().T) / 2).min() > -1e-8 for m in ops)
    value = 0.0
    for x in range(game.nx):
        for y in range(game.ny):
            if game.pi[x, y] == 0:
                continue
            for a in range(len(E[x])):
                for b in range(len(F[y])):
                    if game.win[x, y, a, b] > 0:
                        value += game.pi[x, y] * np.real(np.einsum("ij,ik,jl,kl->", psi.conj(), E[x][a], F[y][b], psi))
    return float(value)


# ----------------------------------------------------------------------------- exact audits (added after the third review)

def classical_wins_exact(game, max_enumeration=3_000_000):
    """The largest number of verticals a pair of written plans can win, counted in integers.

    For a game with exactly equal question probabilities and 0/1 payoffs. One voice's plans are enumerated over its
    undominated answers (see _undominated) and the other voice replies best, note by note. Every sum is a sum of
    integers, so nothing is rounded, and the count is checked once more from the definition. Returns
    (wins, verticals, f, g). Raises ValueError when more than max_enumeration plans would have to be enumerated:
    unlike classical_value, this routine never falls back on an integer program.
    """
    require_uniform_questions(game)
    ax, by = _useful_answers(game)
    size_a, size_b = math.prod(len(a) for a in ax), math.prod(len(b) for b in by)
    if min(size_a, size_b) > max_enumeration:
        raise ValueError(f"{min(size_a, size_b)} plans are too many to enumerate")
    swap = size_b < size_a
    asked = game.pi > 0
    win = np.rint(game.win).astype(np.int64)
    if swap:
        asked, win = asked.T, np.transpose(win, (1, 0, 3, 2))
    opts = by if swap else ax
    # M[x][a]: integer (y, b) array, 1 where the enumerated voice answering a to x wins against the answer b to y
    M = [[asked[x][:, None] * win[x, :, a, :] for a in range(win.shape[2])] for x in range(win.shape[0])]
    best, best_f, best_g = -1, None, None
    for f in product(*opts):
        S = M[0][f[0]].copy()
        for x in range(1, len(f)):
            S += M[x][f[x]]
        val = int(S.max(axis=1).sum())
        if val > best:
            best, best_f, best_g = val, f, tuple(int(b) for b in S.argmax(axis=1))
    f, g = (best_g, best_f) if swap else (best_f, best_g)
    f, g = tuple(int(v) for v in f), tuple(int(v) for v in g)
    recount = sum(int(game.win[x, y, f[x], g[y]]) for x in range(game.nx) for y in range(game.ny) if game.pi[x, y] > 0)
    assert recount == best
    return best, int((game.pi > 0).sum()), f, g


def _hermitian_integers(op, scale):
    """A complex matrix as two integer matrices (real and imaginary parts of scale * its Hermitian part)."""
    H = (np.asarray(op, dtype=complex) + np.asarray(op, dtype=complex).conj().T) / 2
    d = H.shape[0]
    re = [[int(round(float(H[i, j].real) * scale)) for j in range(d)] for i in range(d)]
    im = [[int(round(float(H[i, j].imag) * scale)) for j in range(d)] for i in range(d)]
    for i in range(d):
        im[i][i] = 0
        for j in range(i):
            re[i][j], im[i][j] = re[j][i], -im[j][i]
    return re, im


def _hermitian_positive_definite_exact(re, im):
    """Exact test for a Hermitian matrix given by integer real and imaginary parts: H > 0 iff the real symmetric
    matrix [[Re, -Im], [Im, Re]] > 0."""
    d = len(re)
    big = [[0] * (2 * d) for _ in range(2 * d)]
    for i in range(d):
        for j in range(d):
            big[i][j] = big[d + i][d + j] = re[i][j]
            big[i][d + j] = -im[i][j]
            big[d + i][j] = im[i][j]
    return _positive_definite_exact(big)


def exact_strategy_value(game, strategy, digits=12, shrink_digits=8):
    """A lower bound on the entangled value as an exact Fraction: the success probability of a valid strategy whose
    state and measurements have rational entries next to those of the given strategy.

    Floating point is used only to read the strategy. Its amplitudes and operators are rounded to `digits` decimals
    and from there on are exact rational numbers. For a question with k useful answers the rounded operators E_1..E_k
    (their Hermitian parts) are replaced by (E_a + eps) / (1 + (k + 1) eps) with eps = 10**-shrink_digits. Each of
    these, and what they leave of the identity, is shown to be positive definite by exact integer elimination; the
    function raises if a test fails. What is left of the identity is an extra outcome that never wins (adding it to
    one of the answers gives a measurement that scores at least as much). The state is the rounded vector divided by
    its exact norm. The number returned is therefore the exact success probability of a quantum strategy, whatever
    the rounding did to the one that was passed in. Uniform questions and 0/1 payoffs are required.
    """
    from fractions import Fraction

    require_uniform_questions(game)
    ax, by = _useful_answers(game)
    d = int(strategy["d"])
    scale = 10 ** digits
    eps = 10 ** (digits - shrink_digits)

    def measurement(ops):
        k = len(ops)
        mats = []
        for op in ops:
            re, im = _hermitian_integers(op, scale)
            for i in range(d):
                re[i][i] += eps
            if not _hermitian_positive_definite_exact(re, im):
                raise ValueError("an operator of the strategy is not positive after rounding")
            mats.append((re, im))
        rest_re = [[(scale + eps if i == j else 0) - sum(m[0][i][j] - (eps if i == j else 0) for m in mats) for j in range(d)] for i in range(d)]
        rest_im = [[-sum(m[1][i][j] for m in mats) for j in range(d)] for i in range(d)]
        if not _hermitian_positive_definite_exact(rest_re, rest_im):
            raise ValueError("the operators of one question exceed the identity after rounding")
        return mats, scale + (k + 1) * eps                    # the operators are mats / denominator

    E = [measurement(strategy["E"][x]) for x in range(game.nx)]
    F = [measurement(strategy["F"][y]) for y in range(game.ny)]
    psi = np.asarray(strategy["psi"], dtype=complex)
    pr = [[int(round(float(psi[i, j].real) * scale)) for j in range(d)] for i in range(d)]
    pim = [[int(round(float(psi[i, j].imag) * scale)) for j in range(d)] for i in range(d)]
    norm = sum(pr[i][j] ** 2 + pim[i][j] ** 2 for i in range(d) for j in range(d))

    def expectation(A, B):
        """Re <psi| A (x) B |psi> for Hermitian A, B given as (real, imaginary) integer matrices; an integer."""
        total = 0
        for i in range(d):
            for k in range(d):
                ar, ai = A[0][i][k], A[1][i][k]
                if ar == 0 and ai == 0:
                    continue
                for j in range(d):
                    for l in range(d):
                        br, bi = B[0][j][l], B[1][j][l]
                        # conj(psi_ij) * A_ik * B_jl * psi_kl, real part
                        cr, ci = ar * br - ai * bi, ar * bi + ai * br
                        qr, qi = pr[i][j] * pr[k][l] + pim[i][j] * pim[k][l], pr[i][j] * pim[k][l] - pim[i][j] * pr[k][l]
                        total += cr * qr - ci * qi
        return total

    wins = Fraction(0)
    for x in range(game.nx):
        for y in range(game.ny):
            if game.pi[x, y] == 0:
                continue
            (ea, da), (fb, db) = E[x], F[y]
            hits = sum(expectation(ea[ia], fb[ib]) for ia, a in enumerate(ax[x]) for ib, b in enumerate(by[y])
                       if game.win[x, y, int(a), int(b)] > 0)
            wins += Fraction(hits, da * db)
    return wins / (norm * int((game.pi > 0).sum()))


def strategy_from_file(game, path, name=str):
    """Read a strategy written by export_strategy back into the format of seesaw_lower_bound."""
    import json

    with open(path) as fh:
        data = json.load(fh)
    ax, by = _useful_answers(game)
    xs, ys, la, lb = game.labels["x"], game.labels["y"], game.labels["a"], game.labels["b"]

    def matrix(rows):
        return np.array([[complex(z[0], z[1]) for z in row] for row in rows])

    psi = matrix(data["psi"])
    E = [[matrix(data["lower_voice"][name(xs[x])][name(la[int(a)])]) for a in ax[x]] for x in range(game.nx)]
    F = [[matrix(data["upper_voice"][name(ys[y])][name(lb[int(b)])]) for b in by[y]] for y in range(game.ny)]
    return {"psi": psi, "E": E, "F": F, "d": psi.shape[0], "value": data.get("value"), "classical_value": data.get("classical_value")}


def ordered_signature(game):
    """A name-free description of a ranged game, for telling when two placements are the same game.

    Questions are the notes that are actually asked, numbered in pitch order within each voice; an answer is named by
    how many notes of the voice's range it lies above the question. The signature lists, for every asked vertical,
    the winning pairs of answers. Two games with equal signatures are the same game after renaming the notes in order.
    Returns (signature, signature of the mirror image), where the mirror image exchanges the voices and reverses the
    order of pitch; a game and its inversion have the same pair in the other order.
    """
    xs, ys, la, lb = game.labels["x"], game.labels["y"], list(game.labels["a"]), list(game.labels["b"])
    ia, ib = {q: i for i, q in enumerate(la)}, {q: i for i, q in enumerate(lb)}
    rows, mirrored = [], []
    for i in range(game.nx):
        for j in range(game.ny):
            if game.pi[i, j] == 0:
                continue
            moves = tuple(sorted((a - ia[xs[i]], b - ib[ys[j]]) for a in range(game.na) for b in range(game.nb) if game.win[i, j, a, b] > 0))
            rows.append((i, j, moves))
            mirrored.append((game.ny - 1 - j, game.nx - 1 - i, tuple(sorted((-b, -a) for a, b in moves))))
    return (game.nx, game.ny, tuple(sorted(rows))), (game.ny, game.nx, tuple(sorted(mirrored)))


def _positive_semidefinite_exact(M):
    """True when the symmetric matrix M (integers or Fractions) is positive semidefinite, decided without rounding.

    Symmetric elimination in Fractions. A negative pivot, or a zero pivot whose row is not zero, shows a negative
    direction; if neither ever occurs the matrix is a sum of squares. Unlike _positive_definite_exact this accepts
    singular matrices, which is what an optimal dual solution is.
    """
    from fractions import Fraction

    A = [[Fraction(v) for v in row] for row in M]
    n = len(A)
    for k in range(n):
        if A[k][k] < 0:
            return False
        if A[k][k] == 0:
            if any(A[k][j] != 0 for j in range(k + 1, n)):
                return False
            continue
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / A[k][k]
                for j in range(k + 1, n):
                    A[i][j] -= f * A[k][j]
    return True


def unit_gram_bound_holds(W, y):
    """Exact check of a bound on sum_ij W[i][j] G[i][j] over positive semidefinite G with diagonal entries at most 1.

    If Diag(y) - W is positive semidefinite and every y_i >= 0, then <W, G> <= sum_i y_i G_ii <= sum_i y_i for all
    such G. W: symmetric matrix of integers or Fractions; y: the proposed multipliers. Returns True when the two
    conditions hold exactly. The vectors |psi>, A_l|psi>, B_u|psi> of any quantum strategy with two answers per
    question have such a Gram matrix (real parts), so a correlation expression with single-voice terms is bounded by
    sum_i y_i for every quantum strategy (the first level of the Navascues-Pironio-Acin hierarchy).
    """
    from fractions import Fraction

    n = len(W)
    assert all(W[i][j] == W[j][i] for i in range(n) for j in range(n))
    if any(Fraction(v) < 0 for v in y):
        return False
    return _positive_semidefinite_exact([[(Fraction(y[i]) if i == j else 0) - Fraction(W[i][j]) for j in range(n)] for i in range(n)])
