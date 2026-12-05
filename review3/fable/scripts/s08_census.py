"""s08. The census of the draft's Section 4, recomputed: every labelling of the interval classes of a scale of 3 to 12
degrees as absent, imperfect or perfect (797,138 systems). For each: the set D of dominant frequencies, decided exactly
(ties in the cyclotomic field, by integer arithmetic), the classical value by enumeration of every plan of the lower
voice up to rotation and sign, and whether there is an advantage, decided exactly. Then:
  - what Proposition 1 AS PRINTED IN THE DRAFT says about each system, and whether it is ever contradicted;
  - what the supplement's further criteria (C12.2 (iii), (iv)) add;
  - the counts quoted in the draft and in PROOFS.md (advantage by number of degrees, perfect unison, the hypothesis of
    Proposition 2, different games, the largest gain of the census).

Third review. Nothing is imported from the package under review; its tables are read as data and compared.
Run:  python -I s08_census.py /path/to/qsound-paper
"""
import csv
import math
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np

import r3common as rc

PKG = pathlib.Path(sys.argv[1])
RES = PKG / "results"
FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def reduction_matrix(n):
    """Row j: the coefficients of x^j modulo the n-th cyclotomic polynomial (the coordinates of zeta^j in the basis
    1, zeta, .., zeta^(phi-1) of the cyclotomic field). Two integer combinations of powers of zeta are equal iff their
    coordinate vectors are equal."""
    phi = rc.cyclotomic(n)
    deg = len(phi) - 1
    R = np.zeros((n, deg), dtype=np.int64)
    cur = [0] * deg
    cur[0] = 1
    for j in range(n):
        R[j] = cur
        top = cur[-1]
        nxt = [0] + cur[:-1]
        if top:
            for t in range(deg):
                nxt[t] -= top * phi[t]
        cur = nxt
    return R


def plan_representatives(n):
    """Plans of the lower voice up to rotation of the scale and exchange of up and down: the classical sum
    sum_u |sum_l kappa_(u-l) a_l| takes the same value on a whole class."""
    seen, reps = set(), []
    full = (1 << n) - 1
    for m in range(1 << n):
        if m in seen:
            continue
        orbit = set()
        for mm in (m, full ^ m):
            for s in range(n):
                orbit.add(((mm << s) | (mm >> (n - s))) & full)
        seen |= orbit
        reps.append(m)
    A = np.array([[1 if (m >> l) & 1 else -1 for l in range(n)] for m in reps], dtype=np.float32)
    return A


def census(n, chunk=20000):
    M = 3 ** n
    R = reduction_matrix(n)
    deg = R.shape[1]
    A = plan_representatives(n)                                   # plans x n
    idx = (np.arange(n)[:, None] - np.arange(n)[None, :]) % n      # [u, d] -> (u - d) mod n
    G = A[:, idx].reshape(-1, n).T.copy()                          # n x (plans * n):  column (p, u), row d: a_p[(u - d) mod n]
    cosm = np.cos(2 * np.pi * np.outer(np.arange(n), np.arange(n)) / n)
    out = {k: [] for k in ("L", "adv", "D", "gain", "onaxis", "csize")}
    unresolved = 0
    for start in range(1, M, chunk):                               # code 0 is the empty system
        codes = np.arange(start, min(M, start + chunk))
        L = np.empty((len(codes), n), dtype=np.int8)
        c = codes.copy()
        for d in range(n):
            L[:, d] = c % 3
            c //= 3
        inC = L > 0
        s = (L == 1)
        i_d = np.roll(inC, 2, axis=1)                              # d - 2 in C
        o_d = np.roll(inC, -2, axis=1)                             # d + 2 in C
        k4 = ((2 * s.astype(np.int64) - i_d - o_d) * inC).astype(np.int64)      # 4 kappa_d
        # classical: max over plans of sum_u |sum_d 4 kappa_d a_(u-d)|
        T = (k4.astype(np.float32) @ G).reshape(len(codes), A.shape[0], n)
        S = np.abs(T).sum(axis=2).max(axis=1).round().astype(np.int64)
        # Fourier sizes: |4 kappa^(k)|^2 = sum_j r_j zeta^(jk), r the autocorrelation
        r = np.stack([(k4 * np.roll(k4, -j, axis=1)).sum(axis=1) for j in range(n)], axis=1)
        P = r @ cosm                                               # float, [system, k]
        E = np.zeros((len(codes), n, deg), dtype=np.int64)         # exact coordinates of |4 kappa^(k)|^2
        for k in range(n):
            ck = np.zeros((len(codes), n), dtype=np.int64)
            for j in range(n):
                ck[:, (j * k) % n] += r[:, j]
            E[:, k, :] = ck @ R
        kmax = P.argmax(axis=1)
        Emax = E[np.arange(len(codes)), kmax]
        equal = (E == Emax[:, None, :]).all(axis=2)                # exactly tied with the float maximum
        near = P >= P.max(axis=1)[:, None] - 1e-6
        bad = (near & ~equal).any(axis=1)                          # near the maximum but not exactly equal to it
        if bad.any():
            import mpmath as mp
            mp.mp.dps = 80
            for row in np.nonzero(bad)[0]:
                vals = [sum(int(r[row, j]) * mp.cos(2 * mp.pi * j * k / n) for j in range(n)) for k in range(n)]
                top = max(vals)
                order = [k for k in range(n) if abs(vals[k] - top) < mp.mpf(10) ** -60]
                kk = order[0]
                equal[row] = (E[row] == E[row, kk][None, :]).all(axis=1)
                Emax[row] = E[row, kk]
                unresolved += 1
        # no advantage  <=>  S^2 = n^2 max_k |4 kappa^(k)|^2  exactly
        target = np.zeros((len(codes), deg), dtype=np.int64)
        target[:, 0] = S * S
        noadv = (n * n * Emax == target).all(axis=1)
        Pmax = P.max(axis=1)
        gain = (n * np.sqrt(np.maximum(Pmax, 0)) - S) / (4.0 * n * inC.sum(axis=1))
        assert (gain[~noadv] > 1e-9).all() and (np.abs(gain[noadv]) < 1e-9).all()
        if n % 4 == 0:
            re = k4[:, 0::4].sum(axis=1) - k4[:, 2::4].sum(axis=1)
            im = k4[:, 1::4].sum(axis=1) - k4[:, 3::4].sum(axis=1)
            onaxis = (re == 0) | (im == 0)
        else:
            onaxis = np.zeros(len(codes), dtype=bool)
        out["L"].append(L); out["adv"].append(~noadv); out["D"].append(equal); out["gain"].append(gain)
        out["onaxis"].append(onaxis); out["csize"].append(inC.sum(axis=1))
    res = {k: np.concatenate(v) for k, v in out.items()}
    res["float_ties_resolved_in_high_precision"] = unresolved
    res["plans"] = A.shape[0]
    return res


def orbit_count(L, flags, reflect=False):
    """Systems up to renaming the upper voice's notes (rotation of the labelling); with reflect, also up to reading both
    scales downwards (d -> -d)."""
    n = L.shape[1]
    w = 3 ** np.arange(n, dtype=np.int64)
    best = None
    variants = [L] + ([L[:, (-np.arange(n)) % n]] if reflect else [])
    for V in variants:
        for sft in range(n):
            code = np.roll(V, sft, axis=1).astype(np.int64) @ w
            best = code if best is None else np.minimum(best, code)
    uniq, first = np.unique(best, return_index=True)
    return len(uniq), int(flags[first].sum())


pkg_rows = {int(r["degrees"]): r for r in csv.DictReader(open(RES / "e12_family_by_size.csv", newline="", encoding="utf-8"))}
unison_rows = {int(r["degrees"]): r for r in csv.DictReader(open(RES / "e13_perfect_unison.csv", newline="", encoding="utf-8"))}

t0 = time.time()
tot = dict(systems=0, adv=0, printed_none=0, printed_adv=0, printed_silent=0, printed_silent_adv=0, printed_contra=0,
           supp_none=0, supp_adv=0, supp_open=0, supp_open_adv=0, supp_contra=0, hyp2=0, hyp2_noadv=0, hyp2ext=0, hyp2ext_noadv=0)
best_gain = (0.0, None)
print("degrees | systems | advantage | Proposition 1 as printed: none / advantage / silent (of these with an advantage) / contradicted |"
      " with the supplement's (iii), (iv): none / advantage / open (with an advantage) / contradicted")
for n in range(3, 13):
    r = census(n)
    L, adv, D, gain = r["L"], r["adv"], r["D"], r["gain"]
    N = len(L)
    zero = D[:, 0]
    half = D[:, n // 2] if n % 2 == 0 else np.zeros(N, dtype=bool)
    p_none = zero | half
    if n % 2 == 1 or n % 4 == 2:
        p_adv = ~p_none
    else:
        p_adv = np.zeros(N, dtype=bool)
    p_silent = ~(p_none | p_adv)
    p_contra = (p_none & adv) | (p_adv & ~adv)
    s_none, s_adv = p_none.copy(), p_adv.copy()
    if n % 4 == 0:
        q = n // 4
        only_quarter = D[:, q] & D[:, 3 * q] & (D.sum(axis=1) == 2)
        s_none |= only_quarter & r["onaxis"]
        s_adv |= only_quarter & ~r["onaxis"]
        if n % 8 == 4:
            s_adv |= ~(D[:, 0] | D[:, q] | D[:, 2 * q] | D[:, 3 * q])
    s_open = ~(s_none | s_adv)
    s_contra = (s_none & adv) | (s_adv & ~adv) | (s_none & s_adv)
    # hypothesis of Proposition 2: D = {k, n - k} and n / gcd(n, 2k) >= 3
    ks = np.arange(n)
    period_ok = np.array([n // math.gcd(n, (2 * k) % n if (2 * k) % n else n) >= 3 for k in ks])
    single_pair = (D.sum(axis=1) == 2) & (D & D[:, (-ks) % n]).all(axis=1) | False
    single_pair = (D.sum(axis=1) == 2)
    hyp2 = single_pair & (D & period_ok[None, :]).any(axis=1)
    hyp2ext = single_pair & adv                                    # the weaker hypothesis suggested in this review
    row = pkg_rows[n]
    ok = (N == int(row["systems"]) and int(adv.sum()) == int(row["with an advantage"])
          and int(s_none.sum()) == int(row["criterion says none"]) and int(s_adv.sum()) == int(row["criterion says advantage"])
          and int(s_open.sum()) == int(row["not decided by these criteria"]) and int((s_open & adv).sum()) == int(row["of these with an advantage "]))
    g_n = float(gain.max())
    arg = int(gain.argmax())
    Cset = " ".join(str(d) for d in range(n) if L[arg, d] > 0)
    Pset = " ".join(str(d) for d in range(n) if L[arg, d] == 2)
    ok &= abs(100 * g_n - float(row["largest gain (percentage points)"])) < 1e-5
    pos = gain[adv]
    if len(pos):
        ok &= abs(100 * float(pos.min()) - float(row["smallest positive gain (percentage points)"])) < 1e-5
    games, games_adv = orbit_count(L, adv)
    games_r, games_r_adv = orbit_count(L, adv, reflect=True)
    ok &= (games, games_adv, games_r, games_r_adv) == (int(row["different games (notes relabelled)"]), int(row["of these with an advantage  "]),
                                                       int(row["different games (also read downwards)"]), int(row["of these with an advantage   "]))
    uni = L[:, 0] == 2
    ur = unison_rows[n]
    ok &= (int(uni.sum()), int((uni & adv).sum())) == (int(ur["systems whose unison is perfect"]), int(ur["of these with an advantage"]))
    print(f"  {n:2d} | {N:6d} | {int(adv.sum()):6d} | {int(p_none.sum()):6d} / {int(p_adv.sum()):6d} / {int(p_silent.sum()):6d} ({int((p_silent & adv).sum())}) / {int(p_contra.sum())} |"
          f" {int(s_none.sum()):6d} / {int(s_adv.sum()):6d} / {int(s_open.sum()):5d} ({int((s_open & adv).sum())}) / {int(s_contra.sum())}"
          f" | largest gain {100 * g_n:.6f} points at C = {{{Cset}}}, P = {{{Pset}}} | perfect unison {int((uni & adv).sum())} of {int(uni.sum())}"
          f" | games {games} ({games_adv}), direction ignored {games_r} ({games_r_adv})"
          f" | plans enumerated per system {r['plans']} | near-ties settled in high precision {r['float_ties_resolved_in_high_precision']}"
          + ("" if ok else "   <-- differs from the package's table"))
    if not ok:
        FAILED.append(f"census row n = {n}")
    if g_n > best_gain[0] + 1e-12:
        best_gain = (g_n, [(n, Cset, Pset)])
    elif abs(g_n - best_gain[0]) <= 1e-12:
        best_gain[1].append((n, Cset, Pset))
    for key, val in (("systems", N), ("adv", adv.sum()), ("printed_none", p_none.sum()), ("printed_adv", p_adv.sum()), ("printed_silent", p_silent.sum()),
                     ("printed_silent_adv", (p_silent & adv).sum()), ("printed_contra", p_contra.sum()), ("supp_none", s_none.sum()), ("supp_adv", s_adv.sum()),
                     ("supp_open", s_open.sum()), ("supp_open_adv", (s_open & adv).sum()), ("supp_contra", s_contra.sum()),
                     ("hyp2", hyp2.sum()), ("hyp2_noadv", (hyp2 & ~adv).sum()), ("hyp2ext", hyp2ext.sum())):
        tot[key] += int(val)
    if n == 7:
        seven = dict(adv=int(adv.sum()), N=N, uni=int(uni.sum()), uni_adv=int((uni & adv).sum()), games=games, games_adv=games_adv)
        cp = np.array([{0: 2, 2: 1, 4: 2, 5: 1}.get(d, 0) for d in range(7)], dtype=np.int8)       # the counterpoint system: 0 absent, 1 imperfect, 2 perfect
        me = int(np.nonzero((L == cp[None, :]).all(axis=1))[0][0])
        g0 = gain[me]
        seven.update(gain=100 * float(g0), more=int((gain > g0 + 1e-12).sum()), same=int((np.abs(gain - g0) <= 1e-12).sum()) - 1)

print(f"\n[{time.time() - t0:.0f} s]\n")
print("totals:", tot)
check(tot["systems"] == 797138, "797,138 systems on 3 to 12 degrees")
check(tot["printed_contra"] == 0 and tot["supp_contra"] == 0, "no criterion, printed or in the supplement, is contradicted by an exact classical value")
print(f"  Proposition 1 as printed decides {tot['printed_none'] + tot['printed_adv']:,} systems and is silent on {tot['printed_silent']:,} "
      f"({100 * tot['printed_silent'] / tot['systems']:.1f}%), all on 4, 8 or 12 degrees; {tot['printed_silent_adv']:,} of those have an advantage")
print(f"  with the supplement's criteria for n divisible by 4, {tot['supp_open']:,} stay open ({tot['supp_open_adv']:,} with an advantage)")
check(tot["printed_silent"] > 0, "FINDING: 'the classification by exact classical values agrees with the criteria in every case' cannot mean that Proposition 1 "
      "classifies every system: it is silent on the systems counted above; 'is never contradicted' is what holds")
check(tot["hyp2"] == 353625 and tot["hyp2_noadv"] == 0, f"hypothesis of Proposition 2: {tot['hyp2']:,} systems, every one with an advantage")
print(f"  systems with a single dominant pair and an advantage (the weaker hypothesis discussed in the review): {tot['hyp2ext']:,}")
check(seven["adv"] == 1274 and seven["N"] == 2186 and (seven["uni"], seven["uni_adv"]) == (729, 373) and (seven["games"], seven["games_adv"]) == (314, 182),
      "seven degrees: 1274 of 2186; perfect unison 373 of 729; 182 of 314 different games")
check((seven["more"], seven["same"]) == (784, 27) and abs(seven["gain"] - 2.4921) < 1e-3, f"the counterpoint system gains {seven['gain']:.4f} points; 784 labelled systems gain more, 27 others the same")
g = best_gain[0]
print(f"  largest gain of the census: {100 * g:.6f} points, reached by {best_gain[1]};  (sqrt 2 - 1)/5 = {100 * (math.sqrt(2) - 1) / 5:.6f}")
check(abs(g - (math.sqrt(2) - 1) / 5) < 1e-12 and sorted(x[0] for x in best_gain[1]) == [8, 12] and all(x[1:] == ("0 1 2 4 5", "2") for x in best_gain[1]),
      "largest gain (sqrt 2 - 1)/5 = 8.28 points, on 8 and on 12 degrees, for C = {0, 1, 2, 4, 5} with P = {2}")
for n in (8, 12):
    kap, c0 = rc.profile(n, {0, 1, 2, 4, 5}, {2})
    kh = rc.fourier(kap)
    gme = rc.cyclic_game(n, {0, 1, 2, 4, 5}, {2})
    cw = gme.classical_wins()[0]
    V = gme.V
    sizes = [abs(z) for z in kh]
    print(f"     n = {n}: classical {cw}/{V} = {cw / V:.6f} (game rebuilt from the rules R1 to R3), c0 = {c0}, kappa^(n/4) = {complex(kh[n // 4]):.4f}, "
          f"entangled c0 + |kappa^(n/4)|/5 = {float(c0) + sizes[n // 4] / 5:.6f}; 3/5 + sqrt(2)/5 = {0.6 + math.sqrt(2) / 5:.6f}; "
          f"dominant frequencies {[k for k in range(n) if sizes[k] > max(sizes) - 1e-12]}")
    check(abs(cw / V - 0.8) < 1e-12 and abs(float(c0) + max(sizes) / 5 - (0.6 + math.sqrt(2) / 5)) < 1e-12 and abs(complex(kh[n // 4]) - (1 + 1j)) < 1e-12,
          f"n = {n}: classical 4/5, entangled 3/5 + sqrt(2)/5, kappa^(n/4) = 1 + i")

print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
