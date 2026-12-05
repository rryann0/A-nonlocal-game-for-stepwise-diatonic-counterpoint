"""s03. Scope: do the value formula, the criteria of Proposition 1 and Proposition 2 (and the supplement's criteria for
n divisible by 4, PROOFS.md C12.2 (iii), (iv)) hold for real profiles that come from no rule set?  Attempts to break them:
exhaustive small-integer profiles with ties decided exactly, spectra designed to sit on the boundaries of the
statements, sizes beyond the package's range (up to 20 points), and the quarter-frequency criterion on every rule
system of 8 and 12 degrees. Then Proposition 2 itself: how far a correlation can sit from its forced value.

Third review; nothing is imported from the package under review.
Run:  python -I s03_scope_real_profiles.py
"""
import cmath
import itertools
import math
import pathlib
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np

import r3common as rc

FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def section(t):
    print("\n== " + t + " ==")


rng = np.random.default_rng(20261204)
t_start = time.time()
SIGNS = {}


def signs(n):
    """All sign vectors with first entry +1 (a and -a give the same value), as a (2^(n-1), n) array."""
    if n not in SIGNS:
        m = 1 << (n - 1)
        idx = np.arange(m)[:, None]
        bits = (idx >> np.arange(n - 1)[None, :]) & 1
        SIGNS[n] = np.concatenate([np.ones((m, 1)), 1.0 - 2.0 * bits], axis=1)
    return SIGNS[n]


def circulants(prof):
    """prof: (P, n) -> K[p, l, u] = prof[p, (u - l) mod n]"""
    n = prof.shape[1]
    idx = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
    return prof[:, idx]


def classical_bias(prof, chunk=None):
    """max over sign vectors a, b of sum_lu K_lu a_l b_u = max_a sum_u |sum_l K_lu a_l|, for each profile (rows)."""
    n = prof.shape[1]
    S = signs(n)
    out = np.empty(prof.shape[0])
    chunk = chunk or max(1, int(4e7 // (S.shape[0] * n)))
    for i in range(0, prof.shape[0], chunk):
        K = circulants(prof[i:i + chunk])
        out[i:i + chunk] = np.abs(S[None, :, :] @ K).sum(axis=2).max(axis=1)
    return out


def verdicts(n, D, re4, im4):
    """What each statement predicts, given the exact dominant set D: 'none', 'advantage' or None (silent)."""
    out = {}
    has0, hasN2 = 0 in D, (n % 2 == 0 and n // 2 in D)
    out["P1(i)"] = "none" if (has0 or hasN2) else None
    if n % 2 == 1:
        out["P1(iii)"] = "none" if has0 else "advantage"
    elif n % 4 == 2:
        out["P1(iii)"] = "none" if (has0 or hasN2) else "advantage"
    else:
        out["P1(iii)"] = None
    out["P2"] = None
    if len(D) == 2 and (D[0] + D[1]) % n == 0 and D[0] != D[1]:
        k = D[0]
        if n // math.gcd(n, 2 * k) >= 3:
            out["P2"] = "advantage"
    out["C12.2(iii)"] = "advantage" if (n % 8 == 4 and not (set(D) & {0, n // 4, n // 2, 3 * n // 4})) else None
    out["C12.2(iv)"] = None
    if n % 4 == 0 and sorted(D) == [n // 4, 3 * n // 4]:
        out["C12.2(iv)"] = "none" if (re4 == 0 or im4 == 0) else "advantage"
    return out


TALLY, BROKEN = {}, []


def record(n, prof_int, D, advantage, source):
    re4 = sum(prof_int[d] for d in range(0, n, 4)) - sum(prof_int[d] for d in range(2, n, 4)) if n % 4 == 0 else None
    im4 = sum(prof_int[d] for d in range(1, n, 4)) - sum(prof_int[d] for d in range(3, n, 4)) if n % 4 == 0 else None
    for name, v in verdicts(n, D, re4, im4).items():
        if v is None:
            continue
        key = (name, v)
        TALLY[key] = TALLY.get(key, 0) + 1
        if (v == "advantage") != advantage:
            BROKEN.append((source, name, n, list(prof_int), D, advantage))


def exact_D_and_advantage(n, prof_int, classical):
    """Dominant set and 'classical < entangled', decided exactly for an integer profile."""
    r = rc.autocorrelation(list(prof_int))
    spec = np.fft.fft(np.array(prof_int, dtype=float))          # sizes equal those of sum_d kappa_d w^(kd)
    size = np.abs(spec)
    top = int(np.argmax(size))
    ptop = rc.size2_poly(r, top)
    D = [k for k in range(n) if size[top] - size[k] < 1e-6 and
         rc.vanishes_at_root_of_unity([x - y for x, y in zip(rc.size2_poly(r, k), ptop)], n)]
    quantum = n * size[top]
    c = int(round(classical))
    if abs(quantum - c) < 1e-6:
        poly = [-n * n * x for x in ptop]
        poly[0] += c * c
        equal = rc.vanishes_at_root_of_unity(poly, n)
    else:
        equal = False
    assert equal or c < quantum, (prof_int, c, quantum)
    return D, (not equal)


# ------------------------------------------------------------------------------------------------------------
section("1. Integer profiles, ties and equality decided exactly in Z[zeta_n]")
count = 0
for n, values, mode in ((3, range(-3, 4), "all"), (4, range(-3, 4), "all"), (5, range(-2, 3), "all"), (6, range(-2, 3), "all"),
                        (7, range(-2, 3), "all"), (8, range(-1, 2), "all"), (9, range(-1, 2), "all"), (10, range(-1, 2), "all"),
                        (11, range(-2, 3), 6000), (12, range(-2, 3), 6000), (13, range(-2, 3), 3000), (14, range(-1, 2), 3000),
                        (15, range(-1, 2), 1500), (16, range(-1, 2), 1500)):
    vals = list(values)
    if mode == "all":
        profs = np.array(list(itertools.product(vals, repeat=n)), dtype=float)
    else:
        profs = rng.choice(vals, size=(mode, n)).astype(float)
    profs = profs[np.any(profs != 0, axis=1)]
    cl = classical_bias(profs)
    for p_, c_ in zip(profs.astype(int), cl):
        D, adv = exact_D_and_advantage(n, [int(x) for x in p_], c_)
        record(n, [int(x) for x in p_], D, adv, "integer")
    count += len(profs)
    print(f"  n = {n:2d}: {len(profs):6d} profiles with entries in [{vals[0]}, {vals[-1]}] ({'every one' if mode == 'all' else 'random'})   [{time.time() - t_start:.0f} s]")
print("  statements applied (statement, prediction): count")
for key in sorted(TALLY):
    print(f"     {key[0]:11s} {key[1]:9s} {TALLY[key]}")
check(not BROKEN, f"{count} integer profiles on 3 to 16 points: no statement contradicted" + ("" if not BROKEN else f"; first counterexamples {BROKEN[:3]}"))
int_tally = dict(TALLY)

# ------------------------------------------------------------------------------------------------------------
section("2. Spectra designed to sit on the boundaries (real, non-integer profiles; floating point, tolerance 1e-9)")


def designed(n, D_half, phases=None, others=0.7):
    """A real profile whose Fourier sizes equal 1 exactly on D (given by representatives k <= n/2) and are random,
    at most `others`, elsewhere. Phases on D random unless given."""
    spec = np.zeros(n, dtype=complex)
    for k in range(n // 2 + 1):
        mag = 1.0 if k in D_half else rng.uniform(0, others)
        ph = (phases or {}).get(k, rng.uniform(0, 2 * math.pi))
        if k == 0 or (n % 2 == 0 and k == n // 2):
            spec[k] = mag * rng.choice([-1, 1])
        else:
            spec[k] = mag * cmath.exp(1j * ph)
            spec[n - k] = np.conj(spec[k])
    # kappa^(k) = sum_d kappa_d w^(kd)  <=>  kappa_d = (1/n) sum_k kappa^(k) w^(-kd)
    kap = np.array([sum(spec[k] * cmath.exp(-2j * math.pi * k * d / n) for k in range(n)) for d in range(n)]) / n
    assert np.abs(kap.imag).max() < 1e-12
    return kap.real, spec


tested = wrong = 0
cases = {}
for n in (5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20):
    half = list(range(n // 2 + 1))
    trials = 60 if n <= 12 else (24 if n <= 16 else 8)
    for t in range(trials):
        size_D = 1 if t % 3 else int(rng.integers(2, 4))
        D_half = sorted(rng.choice(half, size=min(size_D, len(half)), replace=False).tolist())
        phases = None
        if n % 4 == 0 and D_half == [n // 4] and t % 2 == 0:
            phases = {n // 4: rng.choice([0, math.pi / 2, math.pi, 3 * math.pi / 2])}      # on an axis
        kap, spec = designed(n, D_half, phases)
        D = sorted(set(D_half) | {(n - k) % n for k in D_half})
        quantum = n * 1.0
        classical = classical_bias(kap[None, :])[0]
        adv = quantum - classical > 1e-9
        assert classical <= quantum + 1e-9
        q4 = spec[n // 4] if n % 4 == 0 else 0
        re4 = 0 if abs(q4.real) < 1e-9 else 1
        im4 = 0 if abs(q4.imag) < 1e-9 else 1
        for name, v in verdicts(n, D, re4, im4).items():
            if v is None:
                continue
            tested += 1
            cases[(name, v)] = cases.get((name, v), 0) + 1
            if (v == "advantage") != adv:
                wrong += 1
                print("   CONTRADICTION", name, n, D, v, adv, quantum - classical)
print("  statements applied:", {f"{k[0]} {k[1]}": v for k, v in sorted(cases.items())})
check(wrong == 0, f"designed spectra on 5 to 20 points: {tested} applications of the statements, none contradicted")

# Gaussian profiles: no ties; the entangled optimum n max|kappa^| against brute force
gw = 0
for n in range(3, 15):
    profs = rng.normal(size=(200 if n <= 12 else 40, n))
    cl = classical_bias(profs)
    spec = np.abs(np.fft.fft(profs, axis=1))
    q = n * spec.max(axis=1)
    assert np.all(cl <= q + 1e-9)
    for p_, c_, q_, s_ in zip(profs, cl, q, spec):
        D = [k for k in range(n) if s_.max() - s_[k] < 1e-9]
        for name, v in verdicts(n, D, 1, 1).items():
            if v is not None and (v == "advantage") != (q_ - c_ > 1e-9):
                gw += 1
check(gw == 0, "Gaussian profiles on 3 to 14 points (2280 of them): no statement contradicted, and classical <= n max|kappa^| always")

# ------------------------------------------------------------------------------------------------------------
section("3. The quarter-frequency criterion (PROOFS.md C12.2 (iv)) on every rule system of 8 and 12 degrees")
for n, expect in ((8, (976, 320, 656)), (12, (53904, 11196, 42708))):
    t0 = time.time()
    labels = np.array(list(itertools.product((0, 1, 2), repeat=n)), dtype=np.int8)
    labels = labels[labels.any(axis=1)]
    inC = (labels > 0).astype(np.int64)
    s = (labels == 1).astype(np.int64)
    i_ = np.roll(inC, 2, axis=1)                      # i_d = [d - 2 in C]
    o_ = np.roll(inC, -2, axis=1)                     # o_d = [d + 2 in C]
    k4 = (2 * s - i_ - o_) * inC                      # 4 kappa, integers
    spec = np.fft.fft(k4.astype(float), axis=1)
    size = np.abs(spec)
    q = n // 4
    top = size.max(axis=1)
    near = size >= top[:, None] - 1e-6
    only_quarter = near[:, q] & (near.sum(axis=1) == 2) & near[:, 3 * q]
    # candidates whose near-tie pattern is not exactly {q, 3q} but includes q: decide those exactly
    maybe = near[:, q] & ~only_quarter
    exact_extra = 0
    sel = np.where(only_quarter)[0]
    prof = k4[sel]
    re4 = prof[:, 0::4].sum(axis=1) - prof[:, 2::4].sum(axis=1)
    im4 = prof[:, 1::4].sum(axis=1) - prof[:, 3::4].sum(axis=1)
    on_axis = (re4 == 0) | (im4 == 0)
    cl = classical_bias(prof.astype(float))
    quantum = n * np.sqrt(re4.astype(float) ** 2 + im4.astype(float) ** 2)
    # exact comparison in integers: classical^2 against n^2 (re4^2 + im4^2)
    cl_int = np.rint(cl).astype(np.int64)
    equal = cl_int ** 2 == n * n * (re4 ** 2 + im4 ** 2)
    less = cl_int ** 2 < n * n * (re4 ** 2 + im4 ** 2)
    assert np.all(equal | less)
    adv = ~equal
    print(f"  n = {n}: {len(labels)} systems; only n/4 and 3n/4 dominant in {len(sel)}; on an axis {int(on_axis.sum())} (with an advantage: {int((on_axis & adv).sum())}); "
          f"off the axes {int((~on_axis).sum())} (without: {int((~on_axis & ~adv).sum())})   [{time.time() - t0:.0f} s]")
    check((len(sel), int(on_axis.sum()), int((~on_axis).sum())) == expect and not (on_axis & adv).any() and not (~on_axis & ~adv).any(),
          f"n = {n}: an advantage exactly when kappa^(n/4) is neither real nor purely imaginary; counts as in RESULTS.md E12 Part E")
# n = 4: the criterion against all 80 systems (PROOFS says criterion (iii) is empty there and no system has an advantage)
n = 4
adv4 = 0
for labels in itertools.product((0, 1, 2), repeat=4):
    C = {d for d in range(4) if labels[d]}
    P = {d for d in range(4) if labels[d] == 2}
    if not C:
        continue
    g = rc.cyclic_game(4, C, P)
    kap, c0 = rc.profile(4, C, P)
    k4 = [int(4 * x) for x in kap]
    cw = g.classical_wins()[0]
    corr = int(4 * cw - 4 * c0 * g.V)
    re4, im4 = k4[0] - k4[2], k4[1] - k4[3]
    sizes2 = [abs(z) ** 2 for z in rc.fourier(k4)]
    adv4 += corr * corr < 16 * max(sizes2) - 1e-9
check(adv4 == 0, "n = 4: none of the 80 systems has an advantage (classical values from the rules)")

# ------------------------------------------------------------------------------------------------------------
section("4. Proposition 2: how far can a correlation sit from its forced value?")
import cvxpy as cp


def extreme_correlations(kap, slack, pairs, solver="CLARABEL"):
    """Over all Gram matrices of 2n unit vectors with sum_lu K_lu x_l.y_u >= n max|kappa^| - slack, the smallest and
    largest value of x_l.y_u for each listed pair. Returns {(l, u): (lo, hi, Gram at lo, Gram at hi)}."""
    n = len(kap)
    K = np.array([[kap[(u - l) % n] for u in range(n)] for l in range(n)], dtype=float)
    opt = n * max(abs(z) for z in rc.fourier(list(kap)))
    out = {}
    for (l, u) in pairs:
        res = []
        for sgn in (1, -1):
            G = cp.Variable((2 * n, 2 * n), PSD=True)
            prob = cp.Problem(cp.Minimize(sgn * G[l, n + u]), [cp.diag(G) == 1, cp.sum(cp.multiply(K, G[:n, n:])) >= opt - slack])
            for attempt in ({"solver": solver, "tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}, {"solver": solver}, {"solver": "SCS", "eps": 1e-7}):
                try:
                    prob.solve(**attempt)
                    if G.value is not None:
                        break
                except cp.error.SolverError:
                    continue
            res.append((float(G.value[l, n + u]), G.value))
        out[(l, u)] = (res[0][0], res[1][0], res[0][1], res[1][1])
    return out, K, opt


def clean_gram(G):
    """Nearest valid Gram matrix of unit vectors (clip negative eigenvalues, rescale to unit diagonal)."""
    w_, v_ = np.linalg.eigh((G + G.T) / 2)
    G2 = (v_ * np.clip(w_, 0, None)) @ v_.T
    d = np.sqrt(np.diag(G2))
    return G2 / d[:, None] / d[None, :]


kap7 = [-0.5, 0, 0, 0, -0.25, 0.25, 0]
phi = -cmath.phase(rc.fourier(kap7)[2])
L = math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4)
forced = lambda l, u: math.cos(4 * math.pi * (u - l) / 7 + phi)
names = {0: "octave", 1: "second", 2: "third", 3: "fourth", 4: "fifth", 5: "sixth", 6: "seventh"}
for short in (1e-3, 1e-5):
    # 'short' in success probability: Pr = 5/8 + (1/28) sum kappa_d E, so the correlation sum may fall short by 28 x short.
    # A slightly smaller slack is given to the solver so that the cleaned Gram matrix is still within 'short'.
    res, K, opt = extreme_correlations(kap7, 28 * short * 0.98, [(0, u) for u in range(7)])
    worst = None
    for (l, u), (lo, hi, Glo, Ghi) in res.items():
        for val, Gm in ((lo, Glo), (hi, Ghi)):
            Gc = clean_gram(Gm)
            value = 5 / 8 + float((K * Gc[:7, 7:]).sum()) / 28
            dev = abs(Gc[l, 7 + u] - forced(l, u))
            ok = np.linalg.eigvalsh(Gc).min() > -1e-10 and abs(np.diag(Gc) - 1).max() < 1e-12 and (5 / 8 + L / 4) - value <= short
            if ok and (worst is None or dev > worst[0]):
                worst = (dev, u, Gc[l, 7 + u], forced(l, u), (5 / 8 + L / 4) - value)
    print(f"  {short:g} short of the optimum: an explicit Gram matrix of 14 unit vectors (smallest eigenvalue >= 0, unit diagonal) is "
          f"{worst[4]:.2e} short and has E = {worst[2]:+.4f} on a {names[worst[1]]} where the forced value is {worst[3]:+.4f}: deviation {worst[0]:.3f} = {worst[0] / math.sqrt(short):.1f} sqrt(shortfall)")
    if short == 1e-3:
        check(abs(worst[0] - 0.45) < 0.01, "0.001 short of the optimum a correlation can differ from its forced value by 0.45 (an explicit Gram matrix, re-scored here)")
        dev_by_interval = {names[u]: round(max(abs(res[(0, u)][0] - forced(0, u)), abs(res[(0, u)][1] - forced(0, u))), 3) for u in range(7)}
        print("     largest deviation by interval (solver values):", dev_by_interval)
        print("     of the intervals the referee asks (octave, third, fifth, sixth) the largest is", max(dev_by_interval[k] for k in ("octave", "third", "fifth", "sixth")),
              "; of those with a non-zero coefficient (octave, fifth, sixth)", max(dev_by_interval[k] for k in ("octave", "fifth", "sixth")))
# at the optimum itself (slack 1e-9) the range closes: forced
res, K, opt = extreme_correlations(kap7, 1e-9, [(0, u) for u in range(7)])
width = max(hi - lo for (lo, hi, _, _) in res.values())
off = max(max(abs(lo - forced(0, u)), abs(hi - forced(0, u))) for (l, u), (lo, hi, _, _) in res.items())
print(f"  at the optimum (slack 1e-9 in the correlation sum): widest range of a correlation {width:.1e}, largest distance from the forced value {off:.1e}")
check(off < 2e-3, "at the optimum every one of the correlations E(0, u) sits at its forced value (solver accuracy)")
# a random real profile with a single dominant pair: forced as well
kapr, _ = designed(9, [2])
res, K, opt = extreme_correlations(list(kapr), 1e-9, [(0, u) for u in range(9)])
g_ = cmath.phase(rc.fourier(list(kapr))[2])
offr = max(max(abs(lo - math.cos(2 * math.pi * 2 * u / 9 - g_)), abs(hi - math.cos(2 * math.pi * 2 * u / 9 - g_))) for (l, u), (lo, hi, _, _) in res.items())
check(offr < 2e-3, f"a real profile on 9 points that comes from no rules, D = {{2, 7}}: correlations forced as Proposition 2 says (distance {offr:.1e})")
# What if n/gcd(n, 2k) = 2, i.e. D = {n/4, 3n/4}?  Proposition 2 is silent there. My own expectation was that the
# correlations would then be free. They are not: the unit length of the x_l = K y/||K|| gives 1 + sin(2g) alpha.beta = 1,
# g = arg kappa^(n/4), so alpha.beta = 0 whenever kappa^(n/4) is off the axes, which is exactly when there is an advantage.
kap8, spec8 = designed(8, [2], {2: 0.7})
cl8 = classical_bias(kap8[None, :])[0]
res, K, opt = extreme_correlations(list(kap8), 1e-9, [(0, u) for u in range(8)])
g8 = cmath.phase(rc.fourier(list(kap8))[2])
width8 = max(hi - lo for (lo, hi, _, _) in res.values())
off8 = max(max(abs(lo - math.cos(math.pi * u / 2 - g8)), abs(hi - math.cos(math.pi * u / 2 - g8))) for (l, u), (lo, hi, _, _) in res.items())
print(f"  n = 8, D = {{2, 6}}, arg kappa^(2) = {g8:.3f} rad (off the axes): entangled optimum {opt:.6f}, best written plan {cl8:.6f}; "
      f"widest range of a correlation among optimal strategies {width8:.1e}; distance from cos(2 pi k (u - l)/n - arg kappa^(k)): {off8:.1e}")
check(opt - cl8 > 1e-6 and off8 < 2e-3, "n/gcd(n, 2k) = 2 with kappa^(n/4) off the axes: an advantage AND forced correlations, although the hypothesis of Proposition 2 fails "
      "(the conclusion holds whenever D is one pair and there is an advantage)")
kap8b, _ = designed(8, [2], {2: math.pi / 2})
cl8b = classical_bias(kap8b[None, :])[0]
res, K, optb = extreme_correlations(list(kap8b), 1e-9, [(0, u) for u in range(8)])
width8b = max(hi - lo for (lo, hi, _, _) in res.values())
print(f"  n = 8, D = {{2, 6}}, kappa^(2) purely imaginary: entangled optimum {optb:.6f}, best written plan {cl8b:.6f}; widest range of a correlation {width8b:.3f}")
check(abs(optb - cl8b) < 1e-9 and width8b > 0.5, "on an axis: no advantage, and the correlations are not forced")
# two dominant pairs: an advantage (n odd, 0 not dominant) without forced correlations
kap7b, _ = designed(7, [1, 2])
cl7b = classical_bias(kap7b[None, :])[0]
res, K, opt7b = extreme_correlations(list(kap7b), 1e-9, [(0, u) for u in range(7)])
width7b = max(hi - lo for (lo, hi, _, _) in res.values())
print(f"  n = 7, D = {{1, 6, 2, 5}} (two dominant pairs): entangled optimum {opt7b:.6f}, best written plan {cl7b:.6f}; widest range of a correlation {width7b:.3f}")
check(opt7b - cl7b > 1e-6 and width7b > 0.5, "two dominant pairs: an advantage, but the correlations are not forced (so 'D is one pair' is needed in Proposition 2)")

print(f"\n[{time.time() - t_start:.0f} s]")
print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
