"""Shared helpers for the third review of "A Nonlocal Game for Stepwise Diatonic Counterpoint".

Everything here is written from the text of the draft (Sections 2, 3 and 5) and from standard facts.
Nothing is imported from the package under review (qharmony/, experiments/, paper/check_numbers.py).
"""
import cmath
import itertools
import math
from fractions import Fraction as F

import numpy as np

NAMES = ["C", "D", "E", "F", "G", "A", "B"]


# ------------------------------------------------------------------------------------------------------------
# The cyclic family (draft, Section 3): rules R1 to R3
# ------------------------------------------------------------------------------------------------------------
def move_wins(n, C, P, d, a, b):
    """a, b in {+1, -1}: the lower and the upper voice move one degree up or down; the interval d becomes d + b - a.
    R1: the new interval is in C.  R2: d in P implies d' != d.  R3: d' in P implies a != b."""
    d2 = (d + b - a) % n
    if d2 not in C:
        return False
    if d in P and d2 == d:
        return False
    if d2 in P and a == b:
        return False
    return True


def profile(n, C, P):
    """kappa_d = s_d/2 - (i_d + o_d)/4 for d in C (0 elsewhere) and c0, as exact fractions."""
    kap, c0 = [F(0)] * n, F(0)
    for d in C:
        s = 0 if d in P else 1
        i = 1 if (d - 2) % n in C else 0
        o = 1 if (d + 2) % n in C else 0
        kap[d] = F(s, 2) - F(i + o, 4)
        c0 += F(s, 2) + F(i + o, 4)
    return kap, c0 / len(C)


def fourier(kap):
    n = len(kap)
    return [sum(float(kap[d]) * cmath.exp(2j * math.pi * k * d / n) for d in range(n)) for k in range(n)]


class BinGame:
    """A game with two answers per question (+1 = up, -1 = down), uniform over the listed verticals.
    win[(x, y)] is the set of winning answer pairs (a, b)."""

    def __init__(self, nx, ny, win):
        self.nx, self.ny, self.win = nx, ny, {q: frozenset(w) for q, w in win.items()}
        self.verticals = sorted(self.win)
        self.V = len(self.verticals)

    def wins_of_plans(self, a, b):
        return sum((a[x], b[y]) in self.win[(x, y)] for x, y in self.verticals)

    def affine_form(self):
        """Expected number of verticals won = const + (1/4) [ sum N[x][y] E(x,y) + sum nA[x] m_x + sum nB[y] m'_y ],
        for every behaviour without signalling with p(a,b|x,y) = (1 + a m_x + b m'_y + ab E(x,y))/4.
        Each winning move (a, b) contributes its probability (1 + a m + b m' + ab E)/4. Integers throughout."""
        N = [[0] * self.ny for _ in range(self.nx)]
        nA, nB, count = [0] * self.nx, [0] * self.ny, 0
        for (x, y), w in self.win.items():
            for a, b in w:
                count += 1
                N[x][y] += a * b
                nA[x] += a
                nB[y] += b
        return F(count, 4), N, nA, nB

    def classical_wins(self):
        """Exact: every plan of the x voice, best reply of the y voice note by note, straight from the win table."""
        ys = {y: [x for (x, yy) in self.verticals if yy == y] for y in range(self.ny)}
        best, arg = -1, None
        for a in itertools.product((1, -1), repeat=self.nx):
            tot, reply = 0, []
            for y in range(self.ny):
                up = sum((a[x], 1) in self.win[(x, y)] for x in ys[y])
                dn = sum((a[x], -1) in self.win[(x, y)] for x in ys[y])
                tot += max(up, dn)
                reply.append(1 if up >= dn else -1)
            if tot > best:
                best, arg = tot, (a, tuple(reply))
        return best, arg

    def win_probability(self, p):
        """p[(x, y)][(a, b)] -> probability; returns the expected number of verticals won."""
        return sum(p[q][ab] for q in self.verticals for ab in self.win[q])


def cyclic_game(n, C, P):
    C, P = set(C), set(P)
    win = {}
    for l in range(n):
        for d in sorted(C):
            win[(l, (l + d) % n)] = {(a, b) for a in (1, -1) for b in (1, -1) if move_wins(n, C, P, d, a, b)}
    return BinGame(n, n, win)


# C major by exact interval size (draft, Section 5)
PC = [0, 2, 4, 5, 7, 9, 11]
CONS_SEMI, PERF_SEMI = {0, 3, 4, 7, 8, 9}, {0, 7}


def semis(l, u):
    return (PC[u % 7] - PC[l % 7]) % 12


def cmajor_game():
    """Stepwise game on the seven pitch classes of C major, intervals judged by their size in semitones."""
    win = {}
    for l in range(7):
        for u in range(7):
            s0 = semis(l, u)
            if s0 not in CONS_SEMI:
                continue
            w = set()
            for a in (1, -1):
                for b in (1, -1):
                    s1 = semis(l + a, u + b)
                    if s1 in CONS_SEMI and not (s0 in PERF_SEMI and s1 == s0) and not (s1 in PERF_SEMI and a == b):
                        w.add((a, b))
            win[(l, u)] = w
    return BinGame(7, 7, win)


# ------------------------------------------------------------------------------------------------------------
# Behaviours
# ------------------------------------------------------------------------------------------------------------
def random_ns_box(nx, ny, rng, extreme=False):
    """A random behaviour without signalling for two answers per question: marginals m, m' and correlators E with
    |m_x + m'_y| - 1 <= E <= 1 - |m_x - m'_y| (positivity of the four probabilities). Every such behaviour arises."""
    m, mp = rng.uniform(-1, 1, nx), rng.uniform(-1, 1, ny)
    lo = np.abs(m[:, None] + mp[None, :]) - 1
    hi = 1 - np.abs(m[:, None] - mp[None, :])
    t = rng.integers(0, 2, (nx, ny)).astype(float) if extreme else rng.uniform(0, 1, (nx, ny))
    return m, mp, lo + t * (hi - lo)


def box_probabilities(m, mp, E):
    return {(x, y): {(a, b): (1 + a * m[x] + b * mp[y] + a * b * E[x, y]) / 4 for a in (1, -1) for b in (1, -1)}
            for x in range(len(m)) for y in range(len(mp))}


Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def qubit_povm(theta):
    """Projective measurement of cos(t) Z + sin(t) X; outcome +1 is 'up'."""
    obs = math.cos(theta) * Z2 + math.sin(theta) * X2
    return {1: (I2 + obs) / 2, -1: (I2 - obs) / 2}


def born(psi, EA, EB):
    """p[(x, y)][(a, b)] = <psi| EA[x][a] (x) EB[y][b] |psi>, psi given as the matrix of amplitudes psi[i, j]."""
    out = {}
    for x, ea in enumerate(EA):
        for y, eb in enumerate(EB):
            out[(x, y)] = {(a, b): float(np.real(np.einsum("ij,ik,jl,kl->", psi.conj(), ea[a], eb[b], psi)))
                           for a in ea for b in eb}
    return out


def planar_strategy(state_angle, angles_a, angles_b):
    """cos(s)|00> + sin(s)|11> with observables cos(t) Z + sin(t) X on each qubit."""
    psi = np.array([[math.cos(state_angle), 0], [0, math.sin(state_angle)]], dtype=complex)
    return psi, [qubit_povm(t) for t in angles_a], [qubit_povm(t) for t in angles_b]


def random_quantum_strategy(nx, ny, d, rng):
    """A random pure state of two d-level systems and random two-outcome projective measurements."""
    psi = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    psi /= np.linalg.norm(psi)

    def povm():
        q, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
        r = int(rng.integers(0, d + 1))
        p = q[:, :r] @ q[:, :r].conj().T
        return {1: p, -1: np.eye(d) - p}

    return psi, [povm() for _ in range(nx)], [povm() for _ in range(ny)]


def box_from_probabilities(p, nx, ny, pairs=None):
    """Marginals and correlators of a table of probabilities (asked pairs only if `pairs` is given)."""
    m, mp, E = np.zeros(nx), np.zeros(ny), np.zeros((nx, ny))
    for (x, y), t in p.items():
        m[x] = sum(a * v for (a, b), v in t.items())
        mp[y] = sum(b * v for (a, b), v in t.items())
        E[x, y] = sum(a * b * v for (a, b), v in t.items())
    return m, mp, E


# ------------------------------------------------------------------------------------------------------------
# Exact arithmetic: positive definiteness, and an exact weak-duality bound for
#     maximise (1/2) <W, G>  over Gram matrices G of unit vectors (G >= 0, unit diagonal),  W symmetric integer.
# For any y with Diag(2y) - W positive semidefinite, <Diag(2y) - W, G> >= 0, hence (1/2) <W, G> <= sum_i y_i.
# ------------------------------------------------------------------------------------------------------------
def is_pd_exact(A):
    """Sylvester's criterion by fraction-free (Bareiss) elimination on a symmetric matrix of Python integers:
    after step k the pivot is the leading principal minor of order k + 1."""
    n = len(A)
    M = [row[:] for row in A]
    prev = 1
    for k in range(n):
        pk = M[k][k]
        if pk <= 0:
            return False
        rowk = M[k]
        for i in range(k + 1, n):
            rowi, mik = M[i], M[i][k]
            for j in range(k + 1, n):
                rowi[j] = (rowi[j] * pk - mik * rowk[j]) // prev
        prev = pk
    return True


def is_pd_fractions(A):
    """The same test by LDL^T elimination in exact fractions (slower; used to cross-check is_pd_exact)."""
    n = len(A)
    M = [[F(v) for v in row] for row in A]
    for k in range(n):
        if M[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] -= f * M[k][j]
    return True


def exact_dual_bound(W, y, bits=40):
    """W: symmetric integer matrix (list of lists or array) with zero diagonal. y: a proposal (floats).
    Returns a Fraction U such that (1/2) <W, G> <= U for every Gram matrix G with unit diagonal. y is rounded up to
    multiples of 2^-bits and enlarged until Diag(2y) - W passes the exact test, so a poor proposal only weakens U."""
    n = len(W)
    scale = 1 << bits
    Wi = [[int(W[i][j]) for j in range(n)] for i in range(n)]
    assert all(Wi[i][j] == Wi[j][i] for i in range(n) for j in range(n)) and all(Wi[i][i] == 0 for i in range(n))
    base = [max(0, math.ceil(float(v) * scale)) for v in y]
    margin = 1
    while True:
        k = [b + margin for b in base]
        A = [[(2 * k[i] if i == j else -Wi[i][j] * scale) for j in range(n)] for i in range(n)]
        if is_pd_exact(A):
            return F(sum(k), scale)
        margin *= 2
        if margin > scale * (1 + sum(abs(v) for row in Wi for v in row)):
            raise RuntimeError("no feasible dual point found")


def mixing_dual(W, rank=None, sweeps=4000, restarts=3, seed=0, tol=1e-15):
    """Coordinate ascent on unit vectors v_i for (1/2) <W, V V^T> (the 'mixing method'): v_i <- g_i/|g_i|,
    g_i = (1/2) sum_j W_ij v_j. Returns (value reached, y_i = |g_i|, V). The value is achieved by explicit unit vectors;
    y is only a PROPOSAL for the dual and is checked exactly by exact_dual_bound."""
    Wf = np.asarray(W, dtype=float) / 2
    n = Wf.shape[0]
    r = rank or min(n, max(3, int(math.ceil(math.sqrt(2 * n))) + 1))
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(restarts):
        V = rng.normal(size=(n, r))
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        last = -np.inf
        for sweep in range(sweeps):
            for i in range(n):
                g = Wf[i] @ V
                ng = np.linalg.norm(g)
                if ng > 0:
                    V[i] = g / ng
            if sweep % 20 == 19:
                val = float(np.sum((Wf @ V) * V))
                if val - last < tol * max(1.0, abs(val)):
                    break
                last = val
        G = Wf @ V
        val = float(np.sum(G * V))
        if best is None or val > best[0]:
            best = (val, np.linalg.norm(G, axis=1), V.copy())
    return best


def repair_dual(W, y, slack=1e-12):
    """Shift a proposal y uniformly until Diag(2y) - W has smallest eigenvalue >= slack (floating point; the exact
    test comes afterwards)."""
    Wf = np.asarray(W, dtype=float)
    lam = np.linalg.eigvalsh(np.diag(2 * np.asarray(y, dtype=float)) - Wf).min()
    return np.asarray(y, dtype=float) + max(0.0, slack - lam) / 2


def sdp_bound(W, bits=40, **kw):
    """(value reached by explicit unit vectors, exact upper bound as a Fraction, vectors) for (1/2) <W, G>."""
    val, y, V = mixing_dual(W, **kw)
    U = exact_dual_bound(W, repair_dual(W, y), bits=bits)
    return val, U, V


def level1_matrix(N, nA, nB):
    """The symmetric integer matrix W with (1/2) <W, G> = sum N[x][y] G[A_x, B_y] + sum nA[x] G[1, A_x] + sum nB[y] G[1, B_y],
    G the Gram matrix of the vectors |psi>, A_x|psi>, B_y|psi> (all of unit length for observables with A^2 = B^2 = 1).
    Maximising over all Gram matrices with unit diagonal is the first level of the NPA hierarchy for a game with two
    answers per question; without the marginal terms it is Tsirelson's vector problem and is exact."""
    nx, ny = len(nA), len(nB)
    n = 1 + nx + ny
    W = [[0] * n for _ in range(n)]
    for x in range(nx):
        W[0][1 + x] = W[1 + x][0] = int(nA[x])
        for y in range(ny):
            W[1 + x][1 + nx + y] = W[1 + nx + y][1 + x] = int(N[x][y])
    for y in range(ny):
        W[0][1 + nx + y] = W[1 + nx + y][0] = int(nB[y])
    return W


def bipartite_matrix(N):
    nx, ny = len(N), len(N[0])
    return level1_matrix(N, [0] * nx, [0] * ny)


# ------------------------------------------------------------------------------------------------------------
# Exact comparison of Fourier sizes of integer profiles: arithmetic in Z[x]/(Phi_n)
# ------------------------------------------------------------------------------------------------------------
def _polydivmod(num, den):
    num = num[:]
    q = [0] * max(1, len(num) - len(den) + 1)
    for i in range(len(num) - len(den), -1, -1):
        c = num[i + len(den) - 1]            # den is monic
        q[i] = c
        if c:
            for j, dj in enumerate(den):
                num[i + j] -= c * dj
    return q, num[:len(den) - 1]


_PHI = {}


def cyclotomic(n):
    if n not in _PHI:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                p, r = _polydivmod(p, cyclotomic(d))
                assert not any(r)
        _PHI[n] = p
    return _PHI[n]


def vanishes_at_root_of_unity(poly, n):
    """True iff the integer polynomial (coefficient list, low degree first) vanishes at exp(2 pi i/n)."""
    phi = cyclotomic(n)
    if len(poly) < len(phi):
        return not any(poly)
    return not any(_polydivmod(list(poly), phi)[1])


def autocorrelation(kap):
    n = len(kap)
    return [sum(kap[d] * kap[(d + m) % n] for d in range(n)) for m in range(n)]


def size2_poly(r, k):
    """|kappa^(k)|^2 = sum_m r(m) zeta^(k m): its coefficient list as a polynomial in zeta, reduced mod zeta^n = 1."""
    n = len(r)
    p = [0] * n
    for m in range(n):
        p[(k * m) % n] += r[m]
    return p


# ------------------------------------------------------------------------------------------------------------
# The same exact test for a rational matrix with any diagonal, and the first NPA level with positivity
# ------------------------------------------------------------------------------------------------------------
def exact_dual_bound_general(M, y, bits=40):
    """M: symmetric matrix of Fractions. Returns U = sum_i y_i (a Fraction) for a y, obtained from the proposal by
    rounding up and enlarging, for which Diag(2y) - M is positive definite by the exact test."""
    n = len(M)
    den = 1
    for row in M:
        for v in row:
            den = den * v.denominator // math.gcd(den, v.denominator)
    scale = 1 << bits
    Mi = [[int(M[i][j] * den) for j in range(n)] for i in range(n)]
    assert all(Mi[i][j] == Mi[j][i] for i in range(n) for j in range(n))
    base = [math.ceil(float(v) * scale) for v in y]
    margin = 1
    while True:
        k = [b + margin for b in base]
        A = [[(2 * k[i] * den - Mi[i][i] * scale) if i == j else -Mi[i][j] * scale for j in range(n)] for i in range(n)]
        if is_pd_exact(A):
            return F(sum(k), scale)
        margin *= 2
        if margin > scale * 10 ** 6:
            raise RuntimeError("no feasible dual point found")


def level1_with_positivity(N, nA, nB, pairs, bits=40):
    """First NPA level for a game with two answers per question, with p(a,b|x,y) >= 0 required on the asked pairs.
    For Gram matrices G of |psi>, A_x|psi>, B_y|psi> with unit diagonal and
        p(a,b|x,y) = (1 + a G[1,A_x] + b G[1,B_y] + ab G[A_x,B_y]) / 4 = <H, G> >= 0,
    any y and mu >= 0 with  Diag(2y) - W - 2 sum_j mu_j H_j  positive semidefinite give
        sum N E + nA.m + nB.m' = (1/2) <W, G> <= sum_i y_i - sum_j mu_j p_j <= sum_i y_i.
    A solver proposes (y, mu); mu is rounded to non-negative multiples of 2^-bits and the matrix inequality is then
    checked exactly. Returns (the solver's value, the exact bound as a Fraction)."""
    import cvxpy as cp

    nx, ny = len(nA), len(nB)
    n = 1 + nx + ny
    Wi = level1_matrix(N, nA, nB)
    Hs = []
    for (x, yy) in pairs:
        for a in (1, -1):
            for b in (1, -1):
                Hs.append((x, yy, a, b))
    Hmat = np.zeros((n * n, len(Hs)))
    for j, (x, yy, a, b) in enumerate(Hs):
        H = np.zeros((n, n))
        H[0, 0] = 1 / 4
        H[0, 1 + x] = H[1 + x, 0] = a / 8
        H[0, 1 + nx + yy] = H[1 + nx + yy, 0] = b / 8
        H[1 + x, 1 + nx + yy] = H[1 + nx + yy, 1 + x] = a * b / 8
        Hmat[:, j] = H.reshape(-1)
    y = cp.Variable(n)
    mu = cp.Variable(len(Hs), nonneg=True)
    S = cp.diag(2 * y) - np.array(Wi, dtype=float) - 2 * cp.reshape(Hmat @ mu, (n, n), order="C")
    prob = cp.Problem(cp.Minimize(cp.sum(y)), [S >> 0])
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=500)
    scale = 1 << bits
    muq = [F(max(0, int(round(float(v) * scale))), scale) for v in mu.value]
    M = [[F(Wi[i][j]) for j in range(n)] for i in range(n)]
    for mq, (x, yy, a, b) in zip(muq, Hs):
        if mq == 0:
            continue
        ia, ib = 1 + x, 1 + nx + yy
        M[0][0] += 2 * mq * F(1, 4)
        M[0][ia] += 2 * mq * F(a, 8); M[ia][0] += 2 * mq * F(a, 8)
        M[0][ib] += 2 * mq * F(b, 8); M[ib][0] += 2 * mq * F(b, 8)
        M[ia][ib] += 2 * mq * F(a * b, 8); M[ib][ia] += 2 * mq * F(a * b, 8)
    U = exact_dual_bound_general(M, y.value, bits=bits)
    return float(prob.value), U
