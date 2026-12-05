"""s05. Repeated notes in the generic game (PROOFS.md, section 4, remark; draft, Section 6): each voice may also stay
(not both). Three answers per voice, so Theorem 1 does not apply. Classical value by enumeration; a lower bound from
the strategy of Theorem 1; an upper bound of my own from the first NPA level, with the dual point checked in exact
rational arithmetic.

Third review; nothing is imported from the package under review.
Run:  python -I s05_repeated_notes.py
"""
import cmath
import itertools
import math
import pathlib
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cvxpy as cp
import numpy as np

import r3common as rc

FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def section(t):
    print("\n== " + t + " ==")


n, C, P = 7, {0, 2, 4, 5}, {0, 4}
MOVES = (1, -1, 0)                      # up, down, stay
NAME = {1: "up", -1: "down", 0: "stay"}


def wins3(d, a, b):
    """The rules with 'stay' allowed: the voices may not both stay; the new interval is consonant; the same perfect
    consonance is not sounded twice with both voices moving; a perfect consonance is not entered by similar motion
    (oblique motion, one voice staying, is not similar motion)."""
    if a == 0 and b == 0:
        return False
    d2 = (d + b - a) % n
    if d2 not in C:
        return False
    if d in P and d2 == d and a != 0 and b != 0:
        return False
    if d2 in P and a == b and a != 0:
        return False
    return True


section("1. The game")
for d, nm in ((0, "octave"), (2, "third"), (4, "fifth"), (5, "sixth")):
    w = [(NAME[a], NAME[b]) for a in MOVES for b in MOVES if wins3(d, a, b)]
    new = [x for x in w if "stay" in x]
    print(f"  {nm:7s} winning moves (lower, upper): {w}")
    print(f"          of these with a repeated note: {new}")
verticals = [(l, (l + d) % n, d) for l in range(n) for d in sorted(C)]
check(all(wins3(d, a, b) == rc.move_wins(n, C, P, d, a, b) for d in C for a in (1, -1) for b in (1, -1)), "without 'stay' the rules are those of the generic game")
# is 'stay' ever a useful answer?  (it is: from a fifth or a sixth oblique motion wins where the stepwise answer loses)
print("  oblique moves win after a fifth and after a sixth, so 'stay' is not a dominated answer and the game really has three answers per voice")

section("2. Classical value")
by_upper = {u: [(l, d) for (l, uu, d) in verticals if uu == u] for u in range(n)}
best, n_best, with_stay = -1, 0, 0
for a in itertools.product(MOVES, repeat=n):
    tot, ties = 0, 1
    for u in range(n):
        scores = [sum(wins3(d, a[l], b) for l, d in by_upper[u]) for b in MOVES]
        tot += max(scores)
    if tot > best:
        best, n_best, with_stay = tot, 1, int(0 in a)
    elif tot == best:
        n_best += 1
        with_stay += int(0 in a)
print(f"  best written plans win {best} of 28; lower-voice plans that reach it: {n_best}, of which {with_stay} use 'stay'")
check(best == 23, "classical value 23/28, unchanged")

section("3. Lower bound: the strategy of Theorem 1(b), which never stays")
kap, c0 = rc.profile(n, C, P)
phi = -cmath.phase(rc.fourier(kap)[2])
psi, EA, EB = rc.planar_strategy(math.pi / 4, [4 * math.pi * l / 7 for l in range(n)], [4 * math.pi * u / 7 + phi for u in range(n)])
p = rc.born(psi, EA, EB)
lower = sum(p[(l, u)][(a, b)] for (l, u, d) in verticals for a in (1, -1) for b in (1, -1) if wins3(d, a, b)) / 28
closed = 5 / 8 + math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4) / 4
print(f"  Born-rule score in the three-answer game: {lower:.12f}; closed form {closed:.12f}")
check(abs(lower - closed) < 1e-13, "the strategy of the generic game still scores 5/8 + L/4")

section("4. Upper bound: first NPA level, dual point checked in exact arithmetic")
# operators: 0 = identity; A_l^up, A_l^down (projectors; 'stay' is 1 - up - down); B_u^up, B_u^down.  29 in all.
iA = lambda l, a: 1 + 2 * l + (0 if a == 1 else 1)
iB = lambda u, b: 15 + 2 * u + (0 if b == 1 else 1)
SIZE = 29


def add(M, i, j, v):
    """add v * Gamma[i, j] to the linear functional <M, Gamma> (M kept symmetric)"""
    if i == j:
        M[i][j] += v
    else:
        M[i][j] += v / 2
        M[j][i] += v / 2


def prob_functional(l, u, a, b):
    """p(a, b | l, u) as a symmetric matrix H with <H, Gamma> = p, for the moment matrix Gamma of a quantum strategy."""
    M = [[F(0)] * SIZE for _ in range(SIZE)]
    if a != 0 and b != 0:
        add(M, iA(l, a), iB(u, b), F(1))
    elif a != 0:
        add(M, 0, iA(l, a), F(1))
        for bb in (1, -1):
            add(M, iA(l, a), iB(u, bb), F(-1))
    elif b != 0:
        add(M, 0, iB(u, b), F(1))
        for aa in (1, -1):
            add(M, iA(l, aa), iB(u, b), F(-1))
    else:
        add(M, 0, 0, F(1))
        for aa in (1, -1):
            add(M, 0, iA(l, aa), F(-1))
        for bb in (1, -1):
            add(M, 0, iB(u, bb), F(-1))
        for aa in (1, -1):
            for bb in (1, -1):
                add(M, iA(l, aa), iB(u, bb), F(1))
    return M


# sanity: the functionals reproduce the Born rule for a random strategy with three-outcome projective measurements
rng = np.random.default_rng(7)


def random_three_outcome(d_):
    q, _ = np.linalg.qr(rng.normal(size=(d_, d_)) + 1j * rng.normal(size=(d_, d_)))
    cut = sorted(rng.integers(0, d_ + 1, 2))
    pu = q[:, :cut[0]] @ q[:, :cut[0]].conj().T
    pd_ = q[:, cut[0]:cut[1]] @ q[:, cut[0]:cut[1]].conj().T
    return {1: pu, -1: pd_, 0: np.eye(d_) - pu - pd_}


d_ = 3
st = rng.normal(size=(d_, d_)) + 1j * rng.normal(size=(d_, d_)); st /= np.linalg.norm(st)
RA, RB = [random_three_outcome(d_) for _ in range(n)], [random_three_outcome(d_) for _ in range(n)]
vecs = [st.reshape(-1)]
for l in range(n):
    for a in (1, -1):
        vecs.append((RA[l][a] @ st).reshape(-1))
for u in range(n):
    for b in (1, -1):
        vecs.append((st @ RB[u][b].T).reshape(-1))
Vm = np.array(vecs)
Gam = (Vm.conj() @ Vm.T).real
pr = rc.born(st, RA, RB)
err = max(abs(sum(float(H[i][j]) * Gam[i, j] for i in range(SIZE) for j in range(SIZE)) - pr[(l, u)][(a, b)])
          for (l, u, d) in verticals[:6] for a in MOVES for b in MOVES for H in [prob_functional(l, u, a, b)])
check(err < 1e-12, f"the moment-matrix expressions for p(a,b|l,u) agree with the Born rule on a random qutrit strategy (error {err:.1e})")
print(f"  trace of that moment matrix: {np.trace(Gam):.4f} (at most 15 for any strategy: 1 + sum over 14 questions of p(up) + p(down))")

Cobj = [[F(0)] * SIZE for _ in range(SIZE)]                 # number of verticals won = <Cobj, Gamma>
Hs = []                                                    # probabilities, each >= 0
for (l, u, d) in verticals:
    for a in MOVES:
        for b in MOVES:
            H = prob_functional(l, u, a, b)
            Hs.append(H)
            if wins3(d, a, b):
                for i in range(SIZE):
                    for j in range(SIZE):
                        Cobj[i][j] += H[i][j]
Fs = []                                                    # functionals that vanish on every moment matrix
for i in range(1, SIZE):                                   # Gamma[i, i] = Gamma[0, i]  (projectors)
    M = [[F(0)] * SIZE for _ in range(SIZE)]
    add(M, i, i, F(1)); add(M, 0, i, F(-1))
    Fs.append(M)
for l in range(n):                                         # up and down are orthogonal
    M = [[F(0)] * SIZE for _ in range(SIZE)]
    add(M, iA(l, 1), iA(l, -1), F(1)); Fs.append(M)
    M = [[F(0)] * SIZE for _ in range(SIZE)]
    add(M, iB(l, 1), iB(l, -1), F(1)); Fs.append(M)
toarr = lambda M: np.array([[float(x) for x in row] for row in M])
Cf = toarr(Cobj)
Hf = np.array([toarr(H).reshape(-1) for H in Hs]).T
Ff = np.array([toarr(M).reshape(-1) for M in Fs]).T
E00 = np.zeros((SIZE, SIZE)); E00[0, 0] = 1
beta = cp.Variable()
mu = cp.Variable(len(Hs), nonneg=True)
lam = cp.Variable(len(Fs))
# For every moment matrix of a quantum strategy:  beta - wins = <S, Gamma> + sum_j mu_j p_j  >= 0  if S is PSD and mu >= 0, where
S = beta * E00 - Cf - cp.reshape(Hf @ mu, (SIZE, SIZE), order="C") - cp.reshape(Ff @ lam, (SIZE, SIZE), order="C")
prob = cp.Problem(cp.Minimize(beta), [S >> 0])
t0 = time.time()
prob.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12, max_iter=1000)
print(f"  solver: status {prob.status}, value {prob.value / 28:.12f} of probability ({prob.value:.10f} wins) [{time.time() - t0:.1f} s]")

BITS = 44
scale = 1 << BITS
muq = [F(max(0, int(round(float(v) * scale))), scale) for v in mu.value]
lamq = [F(int(round(float(v) * scale)), scale) for v in lam.value]
S0 = [[-Cobj[i][j] for j in range(SIZE)] for i in range(SIZE)]
for mq, H in zip(muq, Hs):
    if mq:
        for i in range(SIZE):
            for j in range(SIZE):
                if H[i][j]:
                    S0[i][j] -= mq * H[i][j]
for lq, M in zip(lamq, Fs):
    if lq:
        for i in range(SIZE):
            for j in range(SIZE):
                if M[i][j]:
                    S0[i][j] -= lq * M[i][j]
den = 1
for row in S0:
    for v in row:
        den = den * v.denominator // math.gcd(den, v.denominator)
S0i = [[int(v * den) for v in row] for row in S0]


def pd_with(beta_num, delta_num):
    """is beta E00 + S0 + delta I positive definite?  beta = beta_num / den, delta = delta_num / den (exact integers)"""
    A = [row[:] for row in S0i]
    A[0][0] += beta_num
    for i in range(SIZE):
        A[i][i] += delta_num
    return rc.is_pd_exact(A)


# For any delta > 0 and any beta with beta E00 + S0 + delta I positive definite:
#     wins <= beta + delta * trace(Gamma) <= beta + 15 delta      for every quantum strategy.
best_bound = None
for j in range(18, 44):
    delta_num = den >> j                       # delta = 2^-j
    if delta_num == 0:
        break
    hi = int(math.ceil((float(prob.value) + 1e-3) * den))
    if not pd_with(hi, delta_num):
        continue
    lo = int(math.floor((float(prob.value) - 1e-3) * den))
    while hi - lo > max(1, den >> 50):
        mid = (lo + hi) // 2
        if pd_with(mid, delta_num):
            hi = mid
        else:
            lo = mid
    bound = F(hi, den) + 15 * F(delta_num, den)
    if best_bound is None or bound < best_bound[0]:
        best_bound = (bound, j, F(hi, den))
upper = best_bound[0] / 28
print(f"  exact check passed with delta = 2^-{best_bound[1]}, beta = {float(best_bound[2]):.12f}: wins <= {float(best_bound[0]):.12f}")
print(f"  entangled value with repeated notes: at least {lower:.10f}, at most {float(upper):.10f}; width of the bracket {float(upper) - closed:.2e}")
check(closed <= float(upper), "my upper bound is not below the explicit strategy (consistency)")
check(float(upper) - closed < 4e-8, "allowing repeats changes the entangled value by less than 4e-8, if at all (my own exact bound)")
print("  [PROOFS.md gives 0.8463495582 for its own certificate, a bracket of 3.5e-8]")

print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
