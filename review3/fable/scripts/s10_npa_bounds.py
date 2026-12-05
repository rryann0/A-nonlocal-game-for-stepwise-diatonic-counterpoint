"""s10. Upper bounds on quantum strategies from the NPA hierarchy at level '1 + AB', built here from the definition and
made independent of the solver: a semidefinite solver proposes a dual matrix, and the bound that is reported is
evaluated in exact fractions from a matrix whose positivity is shown exactly.

Used for the sentences of the draft that say "no strategy exceeds ..." (exact C major; E3-E4 under C4-C5), for
"for the other 4 any advantage is below 10^-6" (Section 5), and for the one game that the first level leaves open in
the proof that the best placement under a tenth is the best of the search (RESULTS.md E10 Part C).

Third review. Nothing is imported from the package under review; one table of its results is read as data.
Run:  python -I s10_npa_bounds.py /path/to/qsound-paper
"""
import csv
import math
import pathlib
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import scipy.sparse as sp

import r3common as rc

PKG = pathlib.Path(sys.argv[1])
RES = PKG / "results"
FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text, flush=True)


def section(t):
    print("\n== " + t + " ==", flush=True)


def moment_structure(nx, ny):
    """Level 1 + AB: the monomials 1, A_x, B_y, A_x B_y (A_x^2 = B_y^2 = 1, every A commutes with every B).
    keys[i][j] is the index of the moment Re <S_i^dagger S_j>; index 0 is the constant 1. S_i^dagger S_j is a word in
    the A's times a word in the B's, each of length at most 2; two moments are the same number exactly when one word
    pair is the other read backwards (the real part of <w> equals that of <w^dagger>). Nothing else is identified."""
    mons = [((), ())] + [((x,), ()) for x in range(nx)] + [((), (y,)) for y in range(ny)] + [((x,), (y,)) for x in range(nx) for y in range(ny)]

    def red(w1, w2):
        if w1 and w2 and w1[0] == w2[0]:
            return ()
        return tuple(w1) + tuple(w2)

    index = {((), ()): 0}
    m = len(mons)
    keys = np.zeros((m, m), dtype=np.int64)
    for i, (a1, b1) in enumerate(mons):
        for j, (a2, b2) in enumerate(mons):
            wa, wb = red(a1, a2), red(b1, b2)
            key = min((wa, wb), (wa[::-1], wb[::-1]))
            if key not in index:
                index[key] = len(index)
            keys[i, j] = index[key]
    # only the diagonal carries the constant moment, and the matrix of moments is symmetric: the certificate uses both
    assert all(keys[i, i] == 0 for i in range(m)) and int((keys == 0).sum()) == m and (keys == keys.T).all()
    return m, keys, index


def solve_dual(N, nA, nB, tol=1e-10):
    """minimise tr S over symmetric S >= 0 whose entries, summed over the places of each moment k, equal -c_k, where
    f = sum_xy N[x][y] <A_x B_y> + sum_x nA[x] <A_x> + sum_y nB[y] <B_y> = sum_k c_k v_k. Then f <= tr S."""
    import cvxpy as cp

    nx, ny = len(nA), len(nB)
    m, keys, index = moment_structure(nx, ny)
    nv = len(index)
    c = np.zeros(nv)
    for x in range(nx):
        c[index[((x,), ())]] = nA[x]
    for y in range(ny):
        c[index[((), (y,))]] = nB[y]
    for x in range(nx):
        for y in range(ny):
            c[index[((x,), (y,))]] = N[x][y]
    Amat = sp.csr_matrix((np.ones(m * m), (keys.reshape(-1), np.arange(m * m))), shape=(nv, m * m))[1:]
    S = cp.Variable((m, m), PSD=True)
    prob = cp.Problem(cp.Minimize(cp.trace(S)), [Amat @ cp.vec(S, order="C") == -c[1:]])
    try:
        prob.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    except Exception as exc:                                    # a poorer proposal only weakens the bound
        print("     (solver:", type(exc).__name__, "- retrying with default tolerances)")
        prob.solve(solver="CLARABEL")
    return float(prob.value), np.array(S.value), (m, keys, index, c), prob.status


def exact_certificate(Sv, info, q=52, bareiss=False):
    """A bound that needs no trust in the solver. For ANY real symmetric S' >= 0 and every quantum strategy, with
    moment matrix Gamma >= 0 (constant moment 1 on the diagonal, |v_k| <= 1 elsewhere):
        f = sum_k c_k v_k = tr S' + sum_k v_k (s_k + c_k) - <S', Gamma>  <=  tr S' + sum_k |s_k + c_k|,
    where s_k is the sum of the entries of S' at the places where Gamma carries the moment k.
    S' = S_r + (sigma + rho) I, with S_r a symmetric matrix of fractions close to the solver's matrix. Positivity:
    S_r + sigma I = L L^T + E exactly, for a triangular matrix L of fractions (a rounded Cholesky factor), and rho is
    at least every absolute row sum of E, so E + rho I is diagonally dominant with a non-negative diagonal. Hence
    S' = L L^T + (E + rho I) >= 0. All arithmetic below the float proposals is in Python integers."""
    m, keys, index, c = info
    nv = len(index)
    S0 = (Sv + Sv.T) / 2
    flat = keys.reshape(-1)
    cnt = np.bincount(flat, minlength=nv).astype(float)
    sums = np.bincount(flat, weights=S0.reshape(-1), minlength=nv)
    corr = (sums + c) / cnt                                     # move the solver's small equality violations onto the entries
    corr[0] = 0.0
    S1 = S0 - corr[keys]
    den = 1 << (2 * q)
    Sr = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            Sr[i][j] = Sr[j][i] = int(round(F(float(S1[i, j])) * den))
    Srf = np.array([[Sr[i][j] / den for j in range(m)] for i in range(m)])
    lam = float(np.linalg.eigvalsh(Srf).min())
    sigma = max(0.0, -lam) * 1.01 + 1e-13
    while True:
        try:
            Lf = np.linalg.cholesky(Srf + sigma * np.eye(m))
            break
        except np.linalg.LinAlgError:
            sigma *= 2
    sig_i = int(math.ceil(F(sigma) * den))
    Lq = [[int(round(F(float(Lf[i, j])) * (1 << q))) for j in range(i + 1)] for i in range(m)]
    rho_i = 0
    for i in range(m):
        rowsum, Li = 0, Lq[i]
        for j in range(m):
            Lj = Lq[j]
            prod = sum(Li[t] * Lj[t] for t in range(min(i, j) + 1))
            rowsum += abs(Sr[i][j] + (sig_i if i == j else 0) - prod)
        rho_i = max(rho_i, rowsum)
    shift = sig_i + rho_i
    tr = sum(Sr[i][i] for i in range(m)) + m * shift
    s = [0] * nv
    for i in range(m):
        ki, Si = keys[i], Sr[i]
        for j in range(m):
            s[int(ki[j])] += Si[j]
    assert all(abs(c[k] - round(c[k])) < 1e-12 for k in range(nv))
    resid = sum(abs(s[k] + int(round(c[k])) * den) for k in range(1, nv))
    extra = {"shift": shift / den, "residuals": resid / den, "smallest eigenvalue of the proposal": lam}
    if bareiss:                                                 # the same positivity by Sylvester's criterion, exactly
        A = [[Sr[i][j] + (shift if i == j else 0) for j in range(m)] for i in range(m)]
        extra["positive definite by exact elimination"] = rc.is_pd_exact(A)
    return F(tr + resid, den), extra


def wins_bound(game, label, tol=1e-10, bareiss=False):
    const, N, nA, nB = game.affine_form()
    t0 = time.time()
    val, Sv, info, status = solve_dual(N, nA, nB, tol)
    U, extra = exact_certificate(Sv, info, bareiss=bareiss)
    bound = const + U / 4
    print(f"  {label}: verticals {game.V}; solver value {float(const) + val / 4:.10f} ({status}); exact bound on the number of wins {float(bound):.12f} "
          f"= {float(bound) / game.V:.13f} of the verticals  [matrix {info[0]} x {info[0]}, {len(info[2]) - 1} moments, {time.time() - t0:.0f} s; "
          + "; ".join(f"{k} {v:.2e}" if isinstance(v, float) else f"{k}: {v}" for k, v in extra.items()) + "]", flush=True)
    return bound, extra


CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
WHITE = [mm for mm in range(36, 110) if mm % 12 in (0, 2, 4, 5, 7, 9, 11)]


def white_range(first_midi, size):
    return WHITE[WHITE.index(first_midi): WHITE.index(first_midi) + size]


def ranged_game(lower, upper, cap=None):
    """White keys, each voice one scale step inside its range; a vertical needs the lower voice below the upper one, a
    consonance by size in semitones and at most `cap` semitones; no repeated perfect consonance, none entered by
    similar motion. A vertical without a legal move is asked and lost."""

    def step(note, rng_, a):
        i = rng_.index(note) + a
        return rng_[i] if 0 <= i < len(rng_) else None

    def vok(l, u):
        return l < u and (cap is None or u - l <= cap) and (u - l) % 12 in CONS

    win = {}
    for xi, l in enumerate(lower):
        for yi, u in enumerate(upper):
            if not vok(l, u):
                continue
            w = set()
            for a in (1, -1):
                for b in (1, -1):
                    l2, u2 = step(l, lower, a), step(u, upper, b)
                    if l2 is None or u2 is None or not vok(l2, u2):
                        continue
                    i1, i2 = (u - l) % 12, (u2 - l2) % 12
                    if i1 in PERF and i2 == i1:
                        continue
                    if i2 in PERF and a == b:
                        continue
                    w.add((a, b))
            win[(xi, yi)] = w
    return rc.BinGame(len(lower), len(upper), win)


t_start = time.time()
# ------------------------------------------------------------------------------------------------------------
section("0. The relaxation and the certificate on games whose value is known")


class Chsh:
    V = 4

    @staticmethod
    def affine_form():
        return F(2), [[2, 2], [2, -2]], [0, 0], [0, 0]            # wins of 4 questions = 2 + (1/2)(E00 + E01 + E10 - E11)


b, extra = wins_bound(Chsh, "CHSH game", bareiss=True)
check(0 <= float(b) / 4 - (0.5 + math.sqrt(2) / 4) < 1e-8 and extra["positive definite by exact elimination"], "CHSH: the exact bound is cos^2(pi/8) to 1e-8, from above; exact elimination confirms the positivity")
g = rc.cyclic_game(7, {0, 2, 4, 5}, {0, 4})
b, extra = wins_bound(g, "generic diatonic game", bareiss=True)
closed = 17.5 + 7 * math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)
print(f"     closed form of Theorem 1: {closed:.10f} wins")
check(0 <= float(b) - closed < 1e-6 and extra["positive definite by exact elimination"], "generic game: the exact bound is the closed form to 1e-6, from above (the two positivity tests agree)")

# ------------------------------------------------------------------------------------------------------------
section("1. 'No strategy exceeds ...' (draft, Section 5)")
gc = rc.cmajor_game()
bc, extra = wins_bound(gc, "exact C major", bareiss=True)
check(gc.V == 27 and float(bc) / 27 <= 0.8654816 and extra["positive definite by exact elimination"],
      f"exact C major: no quantum strategy wins more than {float(bc) / 27:.10f} <= 0.8654816 (draft); the best strategy known wins 0.8654815265 (re-scored in s02)")
print("     (lower bounds: the strategies found by my own search in s11, printed there to 13 digits)")
C3, E3, C4 = 48, 52, 60
gl = ranged_game(white_range(E3, 8), white_range(C4, 8), 19)
bl, _ = wins_bound(gl, "E3-E4 under C4-C5, at most a twelfth apart")
cl = gl.classical_wins()[0]
check((gl.V, cl) == (31, 24) and float(bl) / 31 <= 0.7923571, f"E3-E4 under C4-C5 under a twelfth: classical 24/31; no quantum strategy wins more than {float(bl) / 31:.10f} <= 0.7923571 (draft); the stored strategy wins 0.7923569489 (re-scored in s07)")
gd = ranged_game(white_range(C3, 8), white_range(C4, 8), None)
bd, _ = wins_bound(gd, "C3-C4 under C4-C5, no limit (the placement fixed in advance)")
cd = gd.classical_wins()[0]
check((gd.V, cd) == (35, 26) and float(bd) / 35 <= 0.7462245, f"C3-C4 under C4-C5 without a limit: classical 26/35; no quantum strategy wins more than {float(bd) / 35:.10f} (package: 0.7462244389; stored strategy 0.7462241097): the gain is at most {100 * (float(bd) - 26) / 35:.4f} points")

# ------------------------------------------------------------------------------------------------------------
section("2. 'For the other 4 any advantage is below 10^-6' (placements under a twelfth that are neither a yes nor an exact no)")
rows = list(csv.DictReader(open(RES / "e10_placement_search.csv", newline="", encoding="utf-8")))
LIMITS = {"none": None, "perfect twelfth": 19, "major tenth": 16}
four = [r for r in rows if r["limit"] == "perfect twelfth" and r["advantage"] == "below 1e-6"]
check(len(four) == 4, "four such rows in the package's table")
done = {}
for r in four:
    size, lo0, up0 = int(r["notes per voice"]), int(r["lower from (MIDI)"]), int(r["upper from (MIDI)"])
    gme = ranged_game(white_range(lo0, size), white_range(up0, size), 19)
    sig = frozenset((x, y, w) for (x, y), w in gme.win.items())
    cw = gme.classical_wins()[0]
    bnd, _ = wins_bound(gme, f"{r['lower voice']} under {r['upper voice']}")
    room = (bnd - cw) / gme.V
    print(f"     classical {cw}/{gme.V}; the entangled value exceeds the classical value by at most {float(room):.2e}  (package's bound: {r['certified upper bound x verticals']} wins)")
    check(cw == int(r["classical wins"]) and room < F(1, 10 ** 6), f"{r['lower voice']} under {r['upper voice']}: any advantage is below 1e-6 (exact bound of my own)")

# ------------------------------------------------------------------------------------------------------------
section("3. The game that the first level leaves open under a tenth (leader: E3-G4 under A3-C5)")
tenth_yes = [r for r in rows if r["limit"] == "major tenth" and r["advantage"] == "yes"]
lead = max(tenth_yes, key=lambda r: float(r["entangled strategy x verticals"]) / int(r["verticals"]) - int(r["classical wins"]) / int(r["verticals"]))
lead_gain = (F(float(lead["entangled strategy x verticals"])) - F(1, 10 ** 6)) / int(lead["verticals"]) - F(int(lead["classical wins"]), int(lead["verticals"]))
print(f"  leader under a tenth: {lead['lower voice']} under {lead['upper voice']}, {lead['classical wins']}/{lead['verticals']} against {float(lead['entangled strategy x verticals']):.6f} wins "
      f"(its stored strategy was re-scored in s07); gain at least {100 * float(lead_gain):.5f} points")
G3, F4 = 55, 65
go = ranged_game(white_range(G3, 10), white_range(F4, 10), 16)
co = go.classical_wins()[0]
bo, _ = wins_bound(go, "G3-B4 under F4-A5, at most a tenth apart")
room = (bo - co) / go.V
print(f"     classical {co}/{go.V}; its gain is at most {100 * float(room):.5f} points")
check((go.V, co) == (37, 32) and room < lead_gain, "G3-B4 under F4-A5 cannot gain as much as the leader: with s07, the best placement under a tenth is the best of the search")

print(f"\n[{time.time() - t_start:.0f} s]")
print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
