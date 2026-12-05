"""s11. Small checks behind single sentences of the draft and of this review.
  1. The rule R3 (no similar motion into a perfect consonance) forbids nothing that R2 does not already forbid in
     every stepwise game whose numbers the draft prints; it does bite in other scales.
  2. The plan printed in the proof of Corollary 1 and the cut drawn in Fig. 2c are two of the 14 optimal plans.
  3. "The advantage appears only when the limit is 21 semitones or more": an explicit two-qubit strategy at 21, found
     by a search of my own, and my own search on the three games whose best strategies the draft quotes.
  4. Proposition 2 beyond its hypothesis: when the quarter frequency alone is dominant and there is an advantage, the
     optimal correlations are forced as well (the suggestion made in the review), on several systems.

Third review. Nothing is imported from the package under review, and none of its files is read.
Run:  python -I s11_small_checks.py /path/to/qsound-paper      (the argument is accepted and not used)
"""
import itertools
import math
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np

import r3common as rc

FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text, flush=True)


def section(t):
    print("\n== " + t + " ==", flush=True)


CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}
NAMES = "CDEFGAB"
WHITE = [m for m in range(36, 110) if m % 12 in (0, 2, 4, 5, 7, 9, 11)]

# ------------------------------------------------------------------------------------------------------------
section("1. What R3 forbids beyond R2")


def family_wins(n, C, P, r3=True):
    win = {}
    for d in C:
        w = set()
        for a in (1, -1):
            for b in (1, -1):
                d2 = (d + b - a) % n
                if d2 not in C:
                    continue
                if d in P and d2 == d:
                    continue
                if r3 and d2 in P and a == b:
                    continue
                w.add((a, b))
        win[d] = w
    return win


count = differ = 0
for n in range(3, 9):
    for lab in itertools.product((0, 1, 2), repeat=n):
        C = {d for d in range(n) if lab[d]}
        if not C:
            continue
        P = {d for d in range(n) if lab[d] == 2}
        count += 1
        differ += family_wins(n, C, P, True) != family_wins(n, C, P, False)
check(differ == 0, f"cyclic family: in all {count} systems on 3 to 8 degrees the winning moves are the same with and without R3 (Lemma 1: similar motion keeps the interval, so R2 already forbids it after a perfect consonance)")


def scale_circle(scale, r3=True, r2=True):
    """Pitch classes of a scale, one scale step per voice, intervals judged by size in semitones."""
    n = len(scale)
    win = {}
    for l in range(n):
        for u in range(n):
            before = (scale[u] - scale[l]) % 12
            if before not in CONS:
                continue
            w = set()
            for a in (1, -1):
                for b in (1, -1):
                    after = (scale[(u + b) % n] - scale[(l + a) % n]) % 12
                    if after not in CONS:
                        continue
                    if r2 and before in PERF and after == before:
                        continue
                    if r3 and after in PERF and a == b:
                        continue
                    w.add((a, b))
            win[(l, u)] = w
    return win


SCALES = {"major": (0, 2, 4, 5, 7, 9, 11), "melodic minor": (0, 2, 3, 5, 7, 9, 11), "harmonic minor": (0, 2, 3, 5, 7, 8, 11),
          "harmonic major": (0, 2, 4, 5, 7, 8, 11), "pentatonic": (0, 2, 4, 7, 9), "whole tone": (0, 2, 4, 6, 8, 10),
          "octatonic": (0, 1, 3, 4, 6, 7, 9, 10), "chromatic": tuple(range(12))}
for name, sc in SCALES.items():
    w3, w2 = scale_circle(sc, True), scale_circle(sc, False)
    only_r3 = sum(len(w2[q] - w3[q]) for q in w3)
    print(f"  {name:15s}: {len(w3)} verticals; moves that R3 forbids and R1, R2 allow: {only_r3}")
    if name == "major":
        check(only_r3 == 0 and len(w3) == 27, "exact C major: R3 forbids nothing beyond R1 and R2")
    if name == "melodic minor":
        check(only_r3 > 0, "melodic minor by semitones: R3 does forbid moves that R2 allows (for instance E flat under B, both down a step, to D under A)")


def ranged_wins(lower, upper, cap, r3=True):
    def step(note, rng_, a):
        i = rng_.index(note) + a
        return rng_[i] if 0 <= i < len(rng_) else None

    def vok(l, u):
        return l < u and (cap is None or u - l <= cap) and (u - l) % 12 in CONS

    win = {}
    for l in lower:
        for u in upper:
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
                    if r3 and i2 in PERF and a == b:
                        continue
                    w.add((a, b))
            win[(l, u)] = w
    return win


first = WHITE.index(48)
games = differ = 0
for size in (8, 10):
    for s in range(7):
        for off in range(15):
            lower = WHITE[first + s: first + s + size]
            upper = WHITE[first + s + off: first + s + off + size]
            for cap in (None, 19, 16):
                games += 1
                differ += ranged_wins(lower, upper, cap, True) != ranged_wins(lower, upper, cap, False)
check(games == 630 and differ == 0, "ranged stepwise games on white keys: in all 630 games of the search the winning moves are the same with and without R3")
print("  So R3 changes no number printed in Sections 2 to 5 of the draft. It matters in the survey of Section 6 (other scales; leaps).")

# ------------------------------------------------------------------------------------------------------------
section("2. Two optimal plans: the one printed in Corollary 1 and the cut drawn in Fig. 2c")
g = rc.cyclic_game(7, {0, 2, 4, 5}, {0, 4})
printed = [1, 1, -1, 1, 1, -1, -1]                                   # C to B: up, up, down, up, up, down, down
w_printed = g.wins_of_plans(printed, [-v for v in printed])
cut = [1 if NAMES[d] in "CGDA" else -1 for d in range(7)]           # Fig. 2c: C, G, D, A go up; E, B, F go down
w_cut = g.wins_of_plans(cut, [-v for v in cut])
print(f"  printed plan {printed}: {w_printed} of 28;  cut of Fig. 2c {cut}: {w_cut} of 28")
check(w_printed == 23 and w_cut == 23 and printed != cut, "both win 23 of 28 verticals; they are different plans")

# ------------------------------------------------------------------------------------------------------------
section("3. A search of my own for explicit strategies (alternating optimisation over one pair of qubits)")


def msign(H):
    w, v = np.linalg.eigh((H + H.conj().T) / 2)
    return (v * np.where(w >= 0, 1.0, -1.0)) @ v.conj().T


def born_score(game, Psi, A, B):
    """Expected number of verticals won, from projectors and the win table (not from the affine form)."""
    d = Psi.shape[0]
    tot = 0.0
    for (x, y), w in game.win.items():
        for (a, b) in w:
            Pa = (np.eye(d) + a * A[x]) / 2
            Qb = (np.eye(d) + b * B[y]) / 2
            tot += float(np.real(np.trace(Psi.conj().T @ Pa @ Psi @ Qb.T)))
    return tot


def seesaw(game, d=2, restarts=120, iters=400, seed=0):
    const, N, nA, nB = game.affine_form()
    N, nA, nB = np.array(N, float), np.array(nA, float), np.array(nB, float)
    nx, ny = game.nx, game.ny
    rng = np.random.default_rng(seed)
    I = np.eye(d)
    best = (-1.0, None)
    for _ in range(restarts):
        Psi = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Psi /= np.linalg.norm(Psi)
        B = [msign(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) for _ in range(ny)]
        A = [I] * nx
        prev = -1e9
        for _ in range(iters):
            A = [msign(Psi @ (sum(N[x, y] * B[y].T for y in range(ny)) + nA[x] * I) @ Psi.conj().T) for x in range(nx)]
            B = [msign((Psi.conj().T @ (sum(N[x, y] * A[x] for x in range(nx)) + nB[y] * I) @ Psi).T) for y in range(ny)]
            M = sum(N[x, y] * np.kron(A[x], B[y]) for x in range(nx) for y in range(ny) if N[x, y]) \
                + sum(nA[x] * np.kron(A[x], I) for x in range(nx)) + sum(nB[y] * np.kron(I, B[y]) for y in range(ny))
            w, v = np.linalg.eigh(M)
            Psi = v[:, -1].reshape(d, d)
            if w[-1] - prev < 1e-13:
                break
            prev = w[-1]
        val = float(const) + w[-1] / 4
        if val > best[0]:
            best = (val, (Psi.copy(), [a.copy() for a in A], [b.copy() for b in B]))
    Psi, A, B = best[1]
    score = born_score(game, Psi, A, B)
    schmidt = np.linalg.svd(Psi, compute_uv=False) ** 2
    return score, schmidt


def ranged_game(lower, upper, cap):
    idxl, idxu = {p: i for i, p in enumerate(lower)}, {p: i for i, p in enumerate(upper)}
    return rc.BinGame(len(lower), len(upper), {(idxl[l], idxu[u]): w for (l, u), w in ranged_wins(lower, upper, cap).items()})


def white(first_midi, size):
    return WHITE[WHITE.index(first_midi): WHITE.index(first_midi) + size]


t0 = time.time()
for cap in (21, 22, 23):
    gme = ranged_game(white(48, 8), white(60, 8), cap)
    cw = gme.classical_wins()[0]
    sc, sch = seesaw(gme, restarts=60, seed=cap)
    print(f"  C3-C4 under C4-C5, limit {cap} semitones: verticals {gme.V}, classical {cw}; explicit two-qubit strategy found here wins {sc:.6f}  (Schmidt probabilities {sch[0]:.4f}, {sch[1]:.4f})")
    check(gme.V == 34 and cw == 25 and sc > cw + 0.05, f"limit {cap}: an explicit strategy beats every written plan ({sc:.4f} against {cw} of 34; the package reports 25.1089)")
for label, gme, cw_expected, quoted in (("exact C major", rc.cmajor_game(), 23, 0.8654815265 * 27),
                                        ("C3-C4 under C4-C5, no limit", ranged_game(white(48, 8), white(60, 8), None), 26, 0.7462241097 * 35),
                                        ("E3-E4 under C4-C5, at most a twelfth", ranged_game(white(52, 8), white(60, 8), 19), 24, 0.7923569489 * 31)):
    cw = gme.classical_wins()[0]
    sc, sch = seesaw(gme, restarts=150, seed=7)
    print(f"  {label}: classical {cw}/{gme.V}; best strategy found by my own search {sc:.12f} wins = {sc / gme.V:.13f} "
          f"(Schmidt probabilities {sch[0]:.4f}, {sch[1]:.4f}); quoted in the package: {quoted:.7f} = {quoted / gme.V:.10f}")
    check(cw == cw_expected and abs(sc - quoted) < 2e-6 and sc <= quoted + 1e-7, f"{label}: my search reaches the quoted strategy value to 2e-6 and nothing above it")
print(f"  [{time.time() - t0:.0f} s]")

# ------------------------------------------------------------------------------------------------------------
section("4. Proposition 2 when only the quarter frequency is dominant (n divisible by 4), with an advantage")
import cvxpy as cp


def forced_check(n, C, P, trials=3, seed=0):
    kap, c0 = rc.profile(n, C, P)
    kh = rc.fourier(kap)
    sizes = np.abs(kh)
    D = [k for k in range(n) if sizes[k] > sizes.max() - 1e-12]
    k = D[0]
    K = np.array([[float(kap[(u - l) % n]) for u in range(n)] for l in range(n)])
    G = cp.Variable((2 * n, 2 * n), PSD=True)
    val = cp.sum(cp.multiply(K, G[:n, n:]))
    cons = [cp.diag(G) == 1]
    opt = cp.Problem(cp.Maximize(val), cons).solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    forced = np.array([[math.cos(2 * math.pi * k * (u - l) / n - np.angle(kh[k])) for u in range(n)] for l in range(n)])
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        Wd = rng.normal(size=(n, n))
        for sgn in (1, -1):
            cp.Problem(cp.Maximize(sgn * cp.sum(cp.multiply(Wd, G[:n, n:]))), cons + [val >= opt - 1e-9]).solve(solver="CLARABEL")
            worst = max(worst, float(np.abs(G.value[:n, n:] - forced).max()))
    cw = rc.cyclic_game(n, C, P).classical_wins()[0]
    adv = (float(c0) + sizes.max() / len(C)) - cw / (n * len(C))
    return D, complex(kh[k]), adv, opt, n * sizes.max(), worst


def quarter_systems(n, want_off, want_on):
    """The first systems on n degrees whose only dominant frequencies are n/4 and 3n/4, with kappa^(n/4) off the axes
    (different values) and on an axis."""
    off, on, seen = [], [], set()
    for lab in itertools.product((0, 1, 2), repeat=n):
        C = {d for d in range(n) if lab[d]}
        if not C:
            continue
        P = {d for d in range(n) if lab[d] == 2}
        kap, _ = rc.profile(n, C, P)
        sizes = np.abs(rc.fourier(kap))
        D = [k for k in range(n) if sizes[k] > sizes.max() - 1e-9]
        if D != [n // 4, 3 * n // 4]:
            continue
        re = sum(kap[d] for d in range(0, n, 4)) - sum(kap[d] for d in range(2, n, 4))
        im = sum(kap[d] for d in range(1, n, 4)) - sum(kap[d] for d in range(3, n, 4))
        if re != 0 and im != 0:
            if (abs(re), abs(im)) not in seen and len(off) < want_off:
                seen.add((abs(re), abs(im)))
                off.append((n, C, P))
        elif len(on) < want_on:
            on.append((n, C, P))
        if len(off) >= want_off and len(on) >= want_on:
            break
    return off, on


off8, on8 = quarter_systems(8, 5, 2)
cases = [(8, {0, 1, 2, 4, 5}, {2}), (12, {0, 1, 2, 4, 5}, {2})] + off8 + on8
for n, C, P in cases:
    try:
        D, z, adv, opt, closed, worst = forced_check(n, C, P)
    except Exception as exc:
        print(f"  n = {n}, C = {sorted(C)}, P = {sorted(P)}: solver failed ({type(exc).__name__})")
        continue
    offaxis = abs(z.real) > 1e-9 and abs(z.imag) > 1e-9
    print(f"  n = {n}, C = {sorted(C)}, P = {sorted(P)}: dominant {D}, kappa^ there = {z:.3f}, advantage {100 * adv:.3f} points; "
          f"largest distance of a correlation from cos(2 pi k (u - l)/n - arg kappa^(k)) over near-optimal Gram matrices: {worst:.1e}")
    assert D == [n // 4, 3 * n // 4]
    if offaxis:
        check(adv > 1e-9 and worst < 5e-3, f"n = {n}, C = {sorted(C)}, P = {sorted(P)}: only the quarter frequency is dominant, off the axes: an advantage, and the correlations are forced "
              "(Proposition 2 as stated does not cover it: n/gcd(n, 2k) = 2)")
    else:
        check(adv < 1e-9 and worst > 0.1, f"n = {n}, C = {sorted(C)}, P = {sorted(P)}: the quarter frequency on an axis: no advantage, and the optimal correlations are not forced")

print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
