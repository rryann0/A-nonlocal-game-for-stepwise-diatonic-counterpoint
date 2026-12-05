"""Independent audit. Python 3.11+, numpy, scipy, sympy, cvxpy, clarabel, scs.
Run: OPENBLAS_NUM_THREADS=1 python verify_qsound_v3.py
--quick skips the exhaustive small SDPs, large census, and sensitivity/NPA runs.
No QSound import, network, account, or input files are required.
"""

import argparse
import json
import math
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from collections import Counter
import numpy as np
from scipy.optimize import linprog
from scipy.stats import beta, binom
from scipy.special import xlogy
import cvxpy as cp

SIGNS = (-1, 1)
MAJOR = (0, 2, 4, 5, 7, 9, 11)
CONS = {0, 3, 4, 7, 8, 9}
PERF = {0, 7}


def cyclic_table(labels):
    n = len(labels)
    rows = np.zeros((n, 2, 2), dtype=int)
    for d, label in enumerate(labels):
        if label:
            for i, a in enumerate(SIGNS):
                for j, b in enumerate(SIGNS):
                    dest = (d + b - a) % n
                    rows[d, i, j] = (
                        labels[dest] != 0
                        and (label != 2 or dest != d)
                        and (labels[dest] != 2 or a != b)
                    )
    return rows


@lru_cache(None)
def plans(n):
    return np.array(list(product(SIGNS, repeat=n)), dtype=np.int16)


def components(rows):
    z = np.array(SIGNS)
    return (
        rows.sum(axis=(1, 2)),
        rows @ z @ z,
        np.einsum("dij,i->d", rows, z),
        np.einsum("dij,j->d", rows, z),
    )


def circulant(v):
    return v[(np.arange(len(v))[None, :] - np.arange(len(v))[:, None]) % len(v)]


def best_pair_raw(table):
    """Count 0/1 wins by looking up both players' plans, without the profile formula."""
    n = len(table)
    choices = (plans(n) + 1) // 2
    # Per Alice plan, upper question and upper answer, then score every Bob plan.
    base = np.zeros((len(choices), n, 2), dtype=np.int16)
    for l, u in product(range(n), repeat=2):
        base[:, u, :] += table[(u - l) % n, choices[:, l], :]
    best = 0
    for i in range(0, len(choices), 128):
        block = base[i : i + 128]
        scores = (
            block[:, :, 0].sum(axis=1)[:, None]
            + (block[:, :, 1] - block[:, :, 0]) @ choices.T
        )
        best = max(best, int(scores.max()))
    return best


def raw_sign_sdp(n):
    G = cp.Variable((2 * n, 2 * n), symmetric=True)
    weight = cp.Parameter((n, n))
    prog = cp.Problem(
        cp.Maximize(cp.sum(cp.multiply(weight, G[:n, n:]))), [G >> 0, cp.diag(G) == 1]
    )

    def solve(K):
        weight.value = K
        return prog.solve(solver="CLARABEL", tol_gap_abs=3e-8, tol_gap_rel=1e-8)

    return solve


def family_tests(quick):
    rng = np.random.default_rng(4217)
    worst = 0.0
    counts = Counter()
    for n in range(3, 13):
        seq = (
            product(range(3), repeat=n)
            if n <= 6 and not quick
            else rng.integers(0, 3, size=(2 if quick else 8, n))
        )
        solve = raw_sign_sdp(n)
        for labels in seq:
            if not any(labels):
                continue
            rows = cyclic_table(labels)
            c, k, a, b = components(rows)
            assert a.sum() == b.sum() == 0
            K = circulant(k)
            v = n * np.count_nonzero(labels)
            spectrum = np.fft.ifft(k) * n
            mode = int(abs(spectrum).argmax())
            angles = 2 * np.pi * mode * np.arange(n) / n
            corr = np.cos(angles[None, :] - angles[:, None] - np.angle(spectrum[mode]))
            optimum = (n * c.sum() + n * abs(spectrum[mode])) / (4 * v)
            evaluated = (n * c.sum() + np.sum(K * corr)) / (4 * v)
            assert abs(optimum - evaluated) < 1e-12
            enum = best_pair_raw(rows)
            reply = int(abs(plans(n) @ K).sum(axis=1).max())
            assert 4 * enum == n * c.sum() + reply
            value = (n * c.sum() + solve(K)) / (4 * v)
            worst = max(worst, abs(value - optimum))
            counts[n] += 1
    print(
        "Raw pair enumeration & independent full Gram SDP:",
        dict(counts),
        "max score discrepancy",
        worst,
        flush=True,
    )


@lru_cache(None)
def cosine_enclosures(n):
    """Integer enclosures of cos(2*pi*j/n), using Machin's formula & Taylor series."""
    den = 10**12

    def arctan_inverse(q):
        v = sum((F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(22)), F(0))
        return v, v + F(1, 45 * q**45)

    a, b = arctan_inverse(5)
    c, d = arctan_inverse(239)
    pi_lo, pi_hi = 16 * a - 4 * d, 16 * b - 4 * c
    centers = []
    uncertainty = []
    for j in range(n):
        u = F(2 * min(j, n - j), n)
        # Evaluate at a nearby rational, bound angular error by unit Lipschitz constant.
        angle = F(round(float(u * pi_lo) * den), den)
        angular = max(abs(angle - u * pi_lo), abs(angle - u * pi_hi))
        val = sum(
            ((-1) ** h * angle ** (2 * h) / math.factorial(2 * h) for h in range(18)),
            F(0),
        )
        err = angular + angle**36 / math.factorial(36)
        center = round(val * den)
        centers.append(center)
        uncertainty.append(math.ceil(abs(val * den - center) + err * den))
    return den, np.array(centers), max(uncertainty)


@lru_cache(None)
def cyclotomic_reductions(n):
    """Reduction of sum_j autocorr[j]*z^(j*k) modulo Phi_n for exact ties."""
    import sympy as sy

    z = sy.Symbol("z")
    poly = sy.Poly(sy.cyclotomic_poly(n, z), z)
    basis = np.array(
        [
            [int(sy.rem(sy.Poly(z**i, z), poly).nth(j)) for j in range(poly.degree())]
            for i in range(n)
        ]
    )
    return [basis[(np.arange(n) * k) % n] for k in range(n)]


def certified_norm_data(k):
    n = k.shape[1]
    auto = np.stack(
        [np.sum(k * np.roll(k, j, axis=1), axis=1) for j in range(n)], axis=1
    )
    den, centers, err = cosine_enclosures(n)
    approx = auto @ centers[(np.arange(n)[:, None] * np.arange(n)) % n]
    radius = np.abs(auto).sum(axis=1) * err
    maximum = approx.max(axis=1)
    dom = (maximum[:, None] - approx) <= 2 * radius[:, None]
    winner = approx.argmax(axis=1)
    # Intersecting enclosures must be true ties; certify them in the cyclotomic field.
    red = cyclotomic_reductions(n)
    for i in range(n):
        for j in range(i):
            for x, y in ((i, j), (j, i)):
                which = (winner == x) & dom[:, y]
                if which.any():
                    assert not np.any(auto[which] @ (red[x] - red[y]))
    # Use a heuristic for a candidate integer only; its exact enclosing bounds
    # exclude all other nonnegative integers squared.
    cand = np.rint(np.sqrt(np.maximum(maximum, 0) / den)).astype(int)
    assert np.all((maximum - radius > (cand - 1) ** 2 * den) | (cand == 0))
    assert np.all(maximum + radius < (cand + 1) ** 2 * den)
    integral = abs(maximum - cand**2 * den) <= radius
    for j in range(n):
        which = (winner == j) & integral
        if which.any():
            r = auto[which] @ red[j]
            r[:, 0] -= cand[which] ** 2
            assert not np.any(r)
    return dom, integral, cand


def census(n):
    """Use literal move tables, vectorized over ternary words. Integer saturation check.
    If a sign plan saturates then K b = ||K|| a, hence ||K|| must be integer for integer K.
    For unresolved integral norms check signs directly. Keep exact autocorrelations.
    """
    signs = plans(n)
    freq = np.arange(n)
    total = hits = forced = 0
    same_spectrum = {}
    collision = None
    unresolved_examples = {}
    min_noninteger = 1.0
    for start in range(1, 3**n, 16384):
        code = np.arange(start, min(start + 16384, 3**n))
        labels = (code[:, None] // (3**freq)) % 3
        asked = labels != 0
        c = np.zeros_like(labels)
        k = np.zeros_like(labels)
        for a, b in product(SIGNS, repeat=2):
            to = np.roll(labels, a - b, axis=1)
            win = (
                asked
                & (to != 0)
                & ((labels != 2) | ((b - a) % n != 0))
                & ((to != 2) | (a != b))
            )
            c += win
            k += a * b * win
        rho = abs(np.fft.fft(k, axis=1))
        norm = rho.max(axis=1)
        dom, integral, integer_norm = certified_norm_data(k)
        frac = abs(norm - np.rint(norm))
        if np.any(frac > 1e-9):
            min_noninteger = min(min_noninteger, frac[frac > 1e-9].min())
        local = dom[:, 0].copy()
        if n % 2 == 0:
            local |= dom[:, n // 2]
        ambiguous = ~local & integral
        for i in np.where(ambiguous)[0]:
            magnitude = int(integer_norm[i])
            # For small n, one representative for a global sign suffices.
            out = signs[: len(signs) // 2] @ circulant(k[i]).T
            local[i] = np.any(np.all(abs(out) == magnitude, axis=1))
        if n <= 9:
            # All classical optima independently, up to translations/reflections of Alice and global flip.
            reps = orbit_plans(n)
            classical = np.zeros(len(code), int)
            for s in reps:
                best = np.abs(k @ circulant(s)).sum(axis=1)
                classical = np.maximum(classical, best)
            assert np.all((abs(classical - n * norm) < 1e-8) == local)
        if n % 2:
            assert np.all(local == dom[:, 0])
        elif n % 4 == 2:
            assert np.all(local == (dom[:, 0] | dom[:, n // 2]))
        elif n % 8 == 4:
            assert not np.any(local & ~dom[:, :: n // 4].any(axis=1))
        rigid = (dom.sum(axis=1) == 2) & (n // np.gcd(n, 2 * dom.argmax(axis=1)) >= 3)
        assert not np.any(rigid & local)
        forced += rigid.sum()
        # For quarter-frequency ambiguity compare full power spectra, not just D.
        quarter = (n % 4 == 0) & dom[:, n // 4] & ~dom[:, 0]
        if n % 2 == 0:
            quarter &= ~dom[:, n // 2]
        if n in (8, 12):
            for i in np.where(quarter)[0]:
                word = "".join(map(str, labels[i]))
                outcome = bool(local[i])
                unresolved_examples.setdefault(outcome, word)
                if collision is None:
                    autoc = tuple(
                        int(k[i] @ np.roll(k[i], j)) for j in range(n // 2 + 1)
                    )
                    if autoc in same_spectrum and same_spectrum[autoc][0] != outcome:
                        collision = (same_spectrum[autoc][1], word, autoc)
                    else:
                        same_spectrum[autoc] = (outcome, word)
        total += len(code)
        hits += np.sum(~local)
    print(
        "n, total, advantage, rigid, closest nonintegral norm:",
        n,
        total,
        hits,
        forced,
        min_noninteger,
        "quarter-frequency examples (True = classical equality)",
        unresolved_examples,
        "isospectral collision",
        collision,
        flush=True,
    )
    return int(hits)


@lru_cache(None)
def orbit_plans(n):
    keep = []
    seen = set()
    for plan in plans(n):
        if tuple(plan) not in seen:
            keep.append(plan)
            # Rotation and global flip always preserve the l1 objective; reflection need not.
            for j in range(n):
                q = np.roll(plan, j)
                seen.update((tuple(q), tuple(-q)))
    return keep


def pitch(j, scale=MAJOR):
    q, r = divmod(j, len(scale))
    return 12 * q + scale[r]


def build_game(scale=MAJOR, ranges=None, cap=100, spelled=False, repeat=False):
    n = len(scale)
    L, U = (tuple(range(n)),) * 2 if ranges is None else tuple(map(tuple, ranges))
    actions = (-1, 0, 1) if repeat else SIGNS
    A = {i: tuple(s for s in actions if ranges is None or i + s in L) for i in L}
    B = {j: tuple(s for s in actions if ranges is None or j + s in U) for j in U}

    def kind(i, j):
        delta = pitch(j, scale) - pitch(i, scale)
        if ranges and not 0 < delta <= cap:
            return None
        q = delta % 12
        if q not in CONS:
            return None
        if spelled and q not in {0: {0}, 2: {3, 4}, 4: {7}, 5: {8, 9}}.get(
            (j - i) % n, set()
        ):
            return None
        return q

    W = {}
    for i, j in product(L, U):
        old = kind(i, j)
        if old is None:
            continue
        wins = set()
        for a, b in product(A[i], B[j]):
            new = kind(i + a, j + b)
            if new is None or (a == b == 0):
                continue
            if new in PERF and (a * b > 0 or (a * b != 0 and new == old)):
                continue
            wins.add((a, b))
        W[i, j] = wins
    return W, A, B


def classical(game):
    W, A, B = game
    padded = list(product(*A.values()))
    plans_a = np.array(padded)
    counts = np.zeros(len(padded), int)
    for j, moves in B.items():
        arr = np.zeros((len(padded), len(moves)), int)
        for r, i in enumerate(A):
            for k, b in enumerate(moves):
                for a in A[i]:
                    if (a, b) in W.get((i, j), ()):
                        arr[:, k] += plans_a[:, r] == a
        counts += arr.max(axis=1)
    return int(counts.max())


def ns(game):
    W, A, B = game
    ids = [(i, j, a, b) for i, j in W for a, b in product(A[i], B[j])]
    lookup = {key: t for t, key in enumerate(ids)}
    equations = []
    rhs = []

    def row(plus, minus=(), v=0):
        r = np.zeros(len(ids), int)
        for key in plus:
            r[lookup[key]] += 1
        for key in minus:
            r[lookup[key]] -= 1
        equations.append(r)
        rhs.append(v)

    for i, j in W:
        row([(i, j, a, b) for a, b in product(A[i], B[j])], v=1)
    for i in A:
        js = [j for x, j in W if x == i]
        for j in js[1:]:
            for a in A[i][:-1]:
                row([(i, j, a, b) for b in B[j]], [(i, js[0], a, b) for b in B[js[0]]])
    for j in B:
        ix = [i for i, y in W if y == j]
        for i in ix[1:]:
            for b in B[j][:-1]:
                row([(i, j, a, b) for a in A[i]], [(ix[0], j, a, b) for a in A[ix[0]]])
    cost = np.array([-int((a, b) in W[i, j]) for i, j, a, b in ids])
    M = np.array(equations)
    fit = linprog(cost, A_eq=M, b_eq=rhs, bounds=(0, None), method="highs")
    assert fit.success
    y = [F(float(v)).limit_denominator(100000) for v in fit.eqlin.marginals]
    den = math.lcm(*(v.denominator for v in y))
    ints = np.array([int(t * den) for t in y], dtype=np.int64)
    assert np.all(ints @ M <= den * cost)
    return -F(int(ints @ rhs), den)


def generic():
    labels = [2, 0, 1, 0, 2, 1, 0]
    raw = cyclic_table(labels)
    W = {
        (i, j): {
            (a, b)
            for r, a in enumerate(SIGNS)
            for s, b in enumerate(SIGNS)
            if raw[(j - i) % 7, r, s]
        }
        for i, j in product(range(7), repeat=2)
        if labels[(j - i) % 7]
    }
    moves = dict.fromkeys(range(7), SIGNS)
    return W, moves, moves


def entropy(p):
    p = np.asarray(p)
    return -xlogy(p, p).sum() / np.log(2)


def passage(m):
    notes = [pitch(i) for i in range(m)]
    V = [(x, y) for x, y in product(notes, repeat=2) if y > x and (y - x) % 12 in CONS]
    T = np.zeros((len(V),) * 2, int)
    for i, (x, y) in enumerate(V):
        for j, (z, w) in enumerate(V):
            a, b = z - x, w - y
            before, after = (y - x) % 12, (w - z) % 12
            if not (a or b) or any(abs(s) not in (0, 1, 2, 3, 4, 5, 7) for s in (a, b)):
                continue
            if after in PERF and (a * b > 0 or (a * b != 0 and after == before)):
                continue
            T[i, j] = 1
    vals, R = np.linalg.eig(T)
    lam = vals.real.max()
    r = abs(R[:, vals.real.argmax()].real)
    vl, L = np.linalg.eig(T.T)
    stationary = abs(L[:, vl.real.argmax()].real) * r
    stationary /= stationary.sum()
    cond = 0.0
    for i, row in enumerate(T):
        p = row * r / (lam * r[i])
        joint = np.zeros((m, m))
        for q, (x, y) in zip(p, V):
            joint[notes.index(x), notes.index(y)] = q
        cond += stationary[i] * (
            entropy(joint.sum(0)) + entropy(joint.sum(1)) - entropy(joint)
        )
    B = T.astype(bool)
    power = B.copy()
    for exponent in range(1, 100):
        if power.all():
            break
        power = power @ B
    assert power.all()
    print(
        "Passages:",
        m,
        len(V),
        T.sum(),
        "positive power",
        exponent,
        "Perron root",
        lam,
        "MI lower slope",
        cond,
    )


def statistics():
    p = F(251, 10000)
    print(
        "P11: n=2, p=(0,251/10000), mean",
        p / 2,
        "lower(1,2)",
        beta.ppf(0.025, 1, 2),
        "false coverage event probability",
        p,
    )
    for V, k in [(4, 3), (9, 8), (28, 23), (27, 23)]:
        n = 4096 * V
        t = int(binom.isf(0.025, n, k / V)) + 1
        print(
            "equal shots fixed null",
            k,
            V,
            n,
            "cutoff",
            t,
            "mean",
            n * k / V,
            "binomial tail",
            binom.sf(t - 1, n, k / V),
        )
    # Independent exact rational convolution, including a local boundary CHSH strategy:
    # uniform distribution on four optimal deterministic plans chosen to lose different questions,
    # or nonuniform choices; every realization is local and averages exactly 3/4.
    for failures in [
        (F(1, 4),) * 4,
        (F(7, 10), F(1, 5), F(1, 10), F(0)),
        (F(1), F(0), F(0), F(0)),
    ]:
        mass = [F(1)]
        for f in list(failures) * 8:
            new = [F(0)] * (len(mass) + 1)
            for k, v in enumerate(mass):
                new[k] += f * v
                new[k + 1] += (1 - f) * v
            mass = new
        rate = sum(
            v for k, v in enumerate(mass) if k and beta.ppf(0.025, k, 33 - k) > 0.75
        )
        print(
            "local CHSH losses",
            tuple(map(str, failures)),
            "false pass (exact)",
            rate,
            "=",
            float(rate),
        )
    # Product |0>_A x I/d_B, independent shots; error rates are 1-m/d and 1-1/d.
    d, m, N = 12, 6, 4096

    def bound(k, s):
        u = np.r_[beta.ppf(0.975, k[:-1] + 1, N - k[:-1]), 1]
        q = np.minimum(u, 1 - s / d)
        return (
            -xlogy(q, q) - xlogy(1 - q, 1 - q) + q * np.log(d - s) + (1 - q) * np.log(s)
        ) / np.log(2)

    ks = np.arange(N + 1)
    b1, b2 = bound(ks, m), bound(ks, 1)
    limit = np.searchsorted(b2, np.log2(d) - b1, side="left") - 1
    prob = binom.pmf(ks, N, 1 - m / d) @ binom.cdf(limit, N, 1 - 1 / d)
    print("Fano product-state false pass", prob, "(double precision, may underflow)")


def observable_npa(game, level="1+AB"):
    """Independent binary reflection algebra. Endpoints have a single available move.
    Every entry is a word in involutions; simultaneous reversal preserves its real part.
    """
    W, A, B = game
    left = [i for i in A if len(A[i]) > 1]
    right = [j for j in B if len(B[j]) > 1]
    words = [((), ())] + [((i,), ()) for i in left] + [((), (j,)) for j in right]
    if level == "1+AB":
        words += [((i,), (j,)) for i, j in product(left, right)]

    def reduce_word(x):
        out = []
        for s in x:
            if out and out[-1] == s:
                out.pop()
            else:
                out.append(s)
        return tuple(out)

    keys = {((), ()): 0}

    def id_for(a, b):
        k = (reduce_word(a), reduce_word(b))
        k = min(k, (k[0][::-1], k[1][::-1]))
        return keys.setdefault(k, len(keys))

    codes = np.array(
        [[id_for(a[::-1] + c, b[::-1] + d) for c, d in words] for a, b in words]
    )
    m = len(words)
    # 4 p(a,b|i,j) expanded in identity and local reflections.
    terms = []
    pay = []
    for (i, j), wins in W.items():
        for a, b in product(A[i], B[j]):
            row = Counter()
            aa = [((), 1), ((i,), a)] if i in left else [((), 2)]
            bb = [((), 1), ((j,), b)] if j in right else [((), 2)]
            for (x, s), (y, t) in product(aa, bb):
                row[id_for(x, y)] += s * t
            terms.append(row)
            pay.append(int((a, b) in wins))
    mat = np.zeros((len(terms), len(keys)), int)
    for r, term in enumerate(terms):
        for c, v in term.items():
            mat[r, c] = v
    obj = np.array(pay) @ mat
    z = cp.Variable(len(keys))
    G = cp.reshape(z[codes.ravel()], (m, m), order="C")
    constraints = [G >> 0, mat @ z >= 0, z[0] == 1]
    prog = cp.Problem(cp.Maximize(obj @ z / (4 * len(W))), constraints)
    val = prog.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-10,
        tol_gap_rel=1e-10,
        tol_feas=1e-10,
        max_iter=300,
    )
    # Independent certificate. Make the rounded PSD multiplier a rational Gram matrix
    # L Lᵀ by rounding a square root. There is no eigenvalue or PSD test to trust.
    scale = 2**35
    S = constraints[0].dual_value * (4 * len(W))
    eig, Q = np.linalg.eigh((S + S.T) / 2)
    root = (
        np.rint((Q * np.sqrt(np.maximum(0, eig))) * scale)
        .astype(np.int64)
        .astype(object)
    )
    exact = root @ root.T
    den = scale**2
    mu = [
        max(0, round(float(t) * 4 * len(W) * scale)) * scale
        for t in constraints[1].dual_value
    ]
    residual = obj.astype(object) * den + np.array(mu, dtype=object) @ mat
    for idx, v in zip(codes.flat, exact.flat):
        residual[idx] += int(v)
    bound = F(
        int(residual[0] + sum(abs(int(v)) for v in residual[1:])), 4 * len(W) * den
    )
    print(
        "NPA",
        level,
        "questions",
        len(W),
        "matrix",
        m,
        "solver",
        val,
        "rational upper",
        bound,
        "decimal",
        float(bound),
        "status",
        prog.status,
        flush=True,
    )
    return bound


def detailed(quick):
    G, A, B = generic()
    major = build_game()
    c, k, _, _ = components(cyclic_table([2, 0, 1, 0, 2, 1, 0]))
    spectrum = np.fft.ifft(k) * 7 / 4
    phase = -np.angle(spectrum[2])
    t = 4 * np.pi * np.arange(7) / 7
    E = np.cos(t[None, :] + phase - t[:, None])
    print(
        "Generic kappa, offset, Fourier moduli, turn:",
        k / 4,
        c.sum() / 16,
        abs(spectrum[:4]),
        np.rad2deg(phase),
    )

    def score(game, s, alpha, delta):
        count = 0.0
        for (i, j), w in game[0].items():
            ca, cb = np.cos(alpha[i]), np.cos(delta[j])
            joint = ca * cb + np.sin(2 * s) * np.sin(alpha[i]) * np.sin(delta[j])
            for a, b in w:
                count += (1 + np.cos(2 * s) * (a * ca + b * cb) + a * b * joint) / 4
        return count / len(game[0])

    optimum = score((G, A, B), np.pi / 4, t, t + phase)
    print(
        "generic and inherited scores", optimum, score(major, np.pi / 4, t, t + phase)
    )
    for q in G:
        if q not in major[0] or G[q] != major[0][q]:
            print(
                "changed question",
                q,
                "removed",
                G[q] - major[0].get(q, set()),
                "whole question removed?",
                q not in major[0],
            )
    planar = STRATEGIES["planar"]
    print(
        "optimized rounded C major",
        score(major, planar["state_angle"], planar["angles_A"], planar["angles_B"]),
    )
    s = plans(7)
    wins = (7 * c.sum() + s @ circulant(k) @ s.T) // 4
    optimal = set(
        (tuple(s[i]), tuple(s[j])) for i, j in zip(*np.where(wins == wins.max()))
    )
    angles = np.r_[t, t + phase]
    splits = np.sort((np.r_[angles + np.pi / 2, angles - np.pi / 2]) % (2 * np.pi))
    halfcuts = set()
    for h in (splits + np.r_[splits[1:], splits[0] + 2 * np.pi]) / 2:
        z = np.sign(np.cos(angles - h))
        halfcuts.add((tuple(z[:7]), tuple(z[7:])))
    print(
        "written best and count",
        wins.max(),
        len(optimal),
        "cut pairs",
        len(halfcuts),
        "optimal cut pairs",
        len(optimal & halfcuts),
        "intersections by score",
        Counter(
            (int((7 * c.sum() + np.array(a) @ circulant(k) @ np.array(b)) // 4))
            for a, b in halfcuts
        ),
    )
    assert optimal <= halfcuts
    order = np.array([0, 4, 1, 5, 2, 6, 3])
    for a, b in optimal:
        v = np.array(a)[order]
        assert (
            np.sum(v != np.roll(v, 1)) == 2
            and np.sum(v == 1) in (3, 4)
            and np.all(np.array(a) == -np.array(b))
        )
    for key, ranges, cap in [
        ("best", (range(2, 10), range(7, 15)), 19),
        ("adjacent", (range(8), range(7, 15)), 24),
    ]:
        game = build_game(ranges=ranges, cap=cap)
        born_range(game, STRATEGIES[key])
        print(
            "range",
            key,
            "classical",
            classical(game),
            "NS wins",
            ns(game),
            "dead ends",
            [q for q, w in game[0].items() if not w],
        )
    for limit in (12, 16, 19):
        g = build_game(ranges=(range(8), range(7, 15)), cap=limit)
        print("declared cap", limit, len(g[0]), classical(g), ns(g))
    for scale in [
        MAJOR,
        (0, 2, 3, 5, 7, 9, 11),
        (0, 2, 3, 5, 7, 8, 11),
        (0, 2, 4, 5, 7, 8, 11),
    ]:
        for repeat in (False, True):
            for spelled in (False, True):
                g = build_game(scale=scale, spelled=spelled, repeat=repeat)
                print(
                    "spelling", scale, repeat, spelled, len(g[0]), classical(g), ns(g)
                )
    if not quick:
        sensitivity(c, k, E, optimum)
        observable_npa((G, A, B), "1")
        observable_npa(major)
        observable_npa(build_game(ranges=(range(2, 10), range(7, 15)), cap=19))
        observable_npa(build_game(ranges=(range(8), range(7, 15)), cap=24))


def sensitivity(c, k, E, optimum):
    # Change Gram coordinates to separate the two optimal modes from the
    # directions whose squared norms are O(eps). This reduces cancellation.
    K = circulant(k).astype(float)
    objective = np.block([[np.zeros((7, 7)), K], [K.T, np.zeros((7, 7))]]) / 224
    vals, Q = np.linalg.eigh(np.eye(14) * np.linalg.norm(K, 2) / 224 - objective)
    active = vals > 1e-10
    for eps in (1e-3, 1e-5, 1e-7):
        R = Q * np.where(active, np.sqrt(eps), 1.0)
        H = cp.Variable((14, 14), symmetric=True)
        gram = R @ H @ R.T
        cone = [H >> 0, cp.diag(gram) == 1, vals[active] @ cp.diag(H)[active] <= 1]
        selector = cp.Parameter((7, 7))
        prog = cp.Problem(
            cp.Maximize(
                cp.sum(cp.multiply(selector, (gram[:7, 7:] - E))) / np.sqrt(eps)
            ),
            cone,
        )
        worst = 0.0
        for d, sign in product(range(7), SIGNS):
            S = np.zeros((7, 7))
            S[0, d] = sign
            selector.value = S
            try:
                ext = prog.solve(
                    solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-9
                )
            except cp.error.SolverError:
                ext = prog.solve(solver="SCS", eps=1e-7, max_iters=70000)
            worst = max(worst, ext * np.sqrt(eps))
        print(
            "correlation max deviation all 49 pairs by translation",
            eps,
            worst,
            flush=True,
        )


def born_range(game, record):
    W, A, B = game

    def name(i):
        return "CDEFGAB"[i % 7] + str(3 + i // 7)

    def decode(x):
        x = np.array(x)
        return x[..., 0] + 1j * x[..., 1]

    psi = decode(record["psi"]).flatten()
    print("rounded strategy norm error", abs(np.linalg.norm(psi) - 1))
    psi /= np.linalg.norm(psi)

    def effects(dictionary, options):
        out = {}
        for i, moves in options.items():
            if len(moves) == 1:
                out[i, moves[0]] = np.eye(2)
                continue
            orig = decode(dictionary[name(i)][name(i + moves[0])])
            eig, unitary = np.linalg.eigh((orig + orig.conj().T) / 2)
            ef = (unitary * np.clip(eig, 0, 1)) @ unitary.conj().T
            out[i, moves[0]] = ef
            out[i, moves[1]] = np.eye(2) - ef
        return out

    lower = effects(record["lower_voice"], A)
    upper = effects(record["upper_voice"], B)
    win = white = 0.0
    for (i, j), wins in W.items():
        for a, b in wins:
            op = np.kron(lower[i, a], upper[j, b])
            win += np.vdot(psi, op @ psi).real
            white += np.trace(op).real / 4
    print(
        "Born physicalized score",
        win / len(W),
        "white",
        white / len(W),
        "visibility",
        (classical(game) - white) / (win - white),
    )


# Input data only: exported measurement parameters from the reviewed v3 archive.
STRATEGIES = json.loads(
    r"""{"best": {"psi": [[[-0.626408476188, 0.0], [0.180694848839, -0.280238145859]], [[-0.224370699009, 0.238961721304], [0.175925648448, 0.598359110872]]], "lower_voice": {"E3": {"F3": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}, "F3": {"E3": [[[0.388139536481, 0.0], [-0.262465635244, 0.410608118548]], [[-0.262465635244, -0.410608118548], [0.611860463519, 0.0]]], "G3": [[[0.611860463519, 0.0], [0.262465635244, -0.410608118548]], [[0.262465635244, 0.410608118548], [0.388139536481, 0.0]]]}, "G3": {"F3": [[[0.98439619667, 0.0], [-0.010309779506, -0.123507218809]], [[-0.010309779506, 0.123507218809], [0.01560380333, 0.0]]], "A3": [[[0.01560380333, 0.0], [0.010309779506, 0.123507218809]], [[0.010309779506, -0.123507218809], [0.98439619667, 0.0]]]}, "A3": {"G3": [[[0.214047286004, 0.0], [0.270399268836, -0.308407653555]], [[0.270399268836, 0.308407653555], [0.785952713996, 0.0]]], "B3": [[[0.785952713996, 0.0], [-0.270399268836, 0.308407653555]], [[-0.270399268836, -0.308407653555], [0.214047286004, 0.0]]]}, "B3": {"A3": [[[0.141862612075, 0.0], [-0.148071865363, 0.315930900765]], [[-0.148071865363, -0.315930900765], [0.858137387925, 0.0]]], "C4": [[[0.858137387925, 0.0], [0.148071865363, -0.315930900765]], [[0.148071865363, 0.315930900765], [0.141862612075, 0.0]]]}, "C4": {"B3": [[[0.956598080628, 0.0], [-0.169156160923, 0.113597473514]], [[-0.169156160923, -0.113597473514], [0.043401919372, 0.0]]], "D4": [[[0.043401919372, 0.0], [0.169156160923, -0.113597473514]], [[0.169156160923, 0.113597473514], [0.956598080628, 0.0]]]}, "D4": {"C4": [[[0.480305372042, 0.0], [0.287248401678, -0.408779252609]], [[0.287248401678, 0.408779252609], [0.519694627958, 0.0]]], "E4": [[[0.519694627958, 0.0], [-0.287248401678, 0.408779252609]], [[-0.287248401678, -0.408779252609], [0.480305372042, 0.0]]]}, "E4": {"D4": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}}, "upper_voice": {"C4": {"D4": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}, "D4": {"C4": [[[0.412439362043, 0.0], [0.470409624435, 0.145079012679]], [[0.470409624435, -0.145079012679], [0.587560637957, 0.0]]], "E4": [[[0.587560637957, 0.0], [-0.470409624435, -0.145079012679]], [[-0.470409624435, 0.145079012679], [0.412439362043, 0.0]]]}, "E4": {"D4": [[[0.733113674827, 0.0], [-0.041929207049, -0.440340727397]], [[-0.041929207049, 0.440340727397], [0.266886325173, 0.0]]], "F4": [[[0.266886325173, 0.0], [0.041929207049, 0.440340727397]], [[0.041929207049, -0.440340727397], [0.733113674827, 0.0]]]}, "F4": {"E4": [[[0.394878456855, 0.0], [-0.437049094695, 0.218946454626]], [[-0.437049094695, -0.218946454626], [0.605121543145, 0.0]]], "G4": [[[0.605121543145, 0.0], [0.437049094695, -0.218946454626]], [[0.437049094695, 0.218946454626], [0.394878456855, 0.0]]]}, "G4": {"F4": [[[0.308476484509, 0.0], [0.301544565736, 0.349842275731]], [[0.301544565736, -0.349842275731], [0.691523515491, 0.0]]], "A4": [[[0.691523515491, 0.0], [-0.301544565736, -0.349842275731]], [[-0.301544565736, 0.349842275731], [0.308476484509, 0.0]]]}, "A4": {"G4": [[[0.700478870571, 0.0], [0.238640884046, -0.390971547451]], [[0.238640884046, 0.390971547451], [0.299521129429, 0.0]]], "B4": [[[0.299521129429, 0.0], [-0.238640884046, 0.390971547451]], [[-0.238640884046, -0.390971547451], [0.700478870571, 0.0]]]}, "B4": {"A4": [[[0.52702776857, 0.0], [-0.498426219715, -0.028996607163]], [[-0.498426219715, 0.028996607163], [0.47297223143, 0.0]]], "C5": [[[0.47297223143, 0.0], [0.498426219715, 0.028996607163]], [[0.498426219715, -0.028996607163], [0.52702776857, 0.0]]]}, "C5": {"B4": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}}, "value": 0.7923569489440193, "classical_value": 0.7741935483870968}, "adjacent": {"psi": [[[-0.288944671926, 0.0], [0.614721787765, -0.040117787656]], [[0.456475097683, -0.438241966665], [0.150086404769, -0.337738357725]]], "lower_voice": {"C3": {"D3": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}, "D3": {"C3": [[[0.791147942745, 0.0], [0.179506517614, -0.364705752038]], [[0.179506517614, 0.364705752038], [0.208852057255, 0.0]]], "E3": [[[0.208852057255, 0.0], [-0.179506517614, 0.364705752038]], [[-0.179506517614, -0.364705752038], [0.791147942745, 0.0]]]}, "E3": {"D3": [[[0.562928081879, 0.0], [-0.026688281948, 0.495305756193]], [[-0.026688281948, -0.495305756193], [0.437071918121, 0.0]]], "F3": [[[0.437071918121, 0.0], [0.026688281948, -0.495305756193]], [[0.026688281948, 0.495305756193], [0.562928081879, 0.0]]]}, "F3": {"E3": [[[0.12901437718, 0.0], [-0.205896916163, 0.264530012617]], [[-0.205896916163, -0.264530012617], [0.87098562282, 0.0]]], "G3": [[[0.87098562282, 0.0], [0.205896916163, -0.264530012617]], [[0.205896916163, 0.264530012617], [0.12901437718, 0.0]]]}, "G3": {"F3": [[[0.583268865799, 0.0], [0.094630577282, -0.483850544933]], [[0.094630577282, 0.483850544933], [0.416731134201, 0.0]]], "A3": [[[0.416731134201, 0.0], [-0.094630577282, 0.483850544933]], [[-0.094630577282, -0.483850544933], [0.583268865799, 0.0]]]}, "A3": {"G3": [[[0.952307322646, 0.0], [0.212665574996, 0.01383615165]], [[0.212665574996, -0.01383615165], [0.047692677354, 0.0]]], "B3": [[[0.047692677354, 0.0], [-0.212665574996, -0.01383615165]], [[-0.212665574996, 0.01383615165], [0.952307322646, 0.0]]]}, "B3": {"A3": [[[0.325410625196, 0.0], [-0.133909324338, 0.448984234757]], [[-0.133909324338, -0.448984234757], [0.674589374804, 0.0]]], "C4": [[[0.674589374804, 0.0], [0.133909324338, -0.448984234757]], [[0.133909324338, 0.448984234757], [0.325410625196, 0.0]]]}, "C4": {"B3": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}}, "upper_voice": {"C4": {"D4": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}, "D4": {"C4": [[[0.458349709119, 0.0], [0.237433884405, 0.438052969178]], [[0.237433884405, -0.438052969178], [0.541650290881, 0.0]]], "E4": [[[0.541650290881, 0.0], [-0.237433884405, -0.438052969178]], [[-0.237433884405, 0.438052969178], [0.458349709119, 0.0]]]}, "E4": {"D4": [[[0.933591189965, 0.0], [-0.007588685203, -0.24887967342]], [[-0.007588685203, 0.24887967342], [0.066408810035, 0.0]]], "F4": [[[0.066408810035, 0.0], [0.007588685203, 0.24887967342]], [[0.007588685203, -0.24887967342], [0.933591189965, 0.0]]]}, "F4": {"E4": [[[0.296863246795, 0.0], [-0.272628109676, -0.366618839275]], [[-0.272628109676, 0.366618839275], [0.703136753205, 0.0]]], "G4": [[[0.703136753205, 0.0], [0.272628109676, 0.366618839275]], [[0.272628109676, -0.366618839275], [0.296863246795, 0.0]]]}, "G4": {"F4": [[[0.309290169419, 0.0], [0.183284686653, 0.424307063526]], [[0.183284686653, -0.424307063526], [0.690709830581, 0.0]]], "A4": [[[0.690709830581, 0.0], [-0.183284686653, -0.424307063526]], [[-0.183284686653, 0.424307063526], [0.309290169419, 0.0]]]}, "A4": {"G4": [[[0.786892020075, 0.0], [0.266704303457, 0.310743919224]], [[0.266704303457, -0.310743919224], [0.213107979925, 0.0]]], "B4": [[[0.213107979925, 0.0], [-0.266704303457, -0.310743919224]], [[-0.266704303457, 0.310743919224], [0.786892020075, 0.0]]]}, "B4": {"A4": [[[0.658525336816, 0.0], [-0.197241090315, -0.431237370689]], [[-0.197241090315, 0.431237370689], [0.341474663184, 0.0]]], "C5": [[[0.341474663184, 0.0], [0.197241090315, 0.431237370689]], [[0.197241090315, -0.431237370689], [0.658525336816, 0.0]]]}, "C5": {"B4": [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]}}, "value": 0.7462241096794208, "classical_value": 0.7428571428571429}, "planar": {"state_angle": 0.752532, "angles_A": [1.644381, 6.263663, 4.53261, 2.347887, 0.954714, 5.181981, 4.019335], "angles_B": [4.892167, 3.161114, 1.497211, 5.405442, 4.242796, 2.186878, 0.793705]}}"""
)


def rational_born(game, record):
    """Round-decimal amplitude column -> normalized rank-one rational projector."""
    import sympy as sy

    def scalar(pair):
        return sy.Rational(str(pair[0])) + sy.I * sy.Rational(str(pair[1]))

    def matrix(raw):
        return sy.Matrix([[scalar(x) for x in row] for row in raw])

    def name(i):
        return "CDEFGAB"[i % 7] + str(3 + i // 7)

    def effects(table, choices):
        ret = {}
        for i, moves in choices.items():
            if len(moves) == 1:
                ret[i, moves[0]] = sy.eye(2)
            else:
                mat = matrix(table[name(i)][name(i + moves[0])])
                tr = float(sy.re(mat.trace()))
                if tr < 0.5:
                    e = sy.zeros(2)
                elif tr > 1.5:
                    e = sy.eye(2)
                else:
                    j = int(float(sy.re(mat[1, 1])) > float(sy.re(mat[0, 0])))
                    v = mat[:, j]
                    e = (v * v.H / (v.H * v)[0]).applyfunc(sy.cancel)
                ret[i, moves[0]] = e
                ret[i, moves[1]] = sy.eye(2) - e
        return ret

    W, A, B = game
    left = effects(record["lower_voice"], A)
    right = effects(record["upper_voice"], B)
    state = matrix(record["psi"]).reshape(4, 1)
    density = (state * state.H / (state.H * state)[0]).applyfunc(sy.cancel)
    total = sy.Integer(0)
    for (i, j), pairs in W.items():
        for a, b in pairs:
            total += sy.re(
                (density * sy.kronecker_product(left[i, a], right[j, b])).trace()
            ).expand()
    value = sy.cancel(total / len(W))
    assert value.is_Rational
    print(
        "exact rational Born lower (decimal floored to 15 places)",
        int(value * 10**15) / 10**15,
        flush=True,
    )
    return F(int(value.p), int(value.q))


def spectrum_witness(n):
    """Two legitimate rule profiles with exactly equal indexed Fourier magnitudes."""
    # n=36 or n=48. Three disjoint six-site words. Reflected block positions
    # replace one polynomial factor by its reciprocal in the cyclic convolution.
    assert n in (36, 48)
    step = n // 3
    positions = (1, step, 2 * step)
    powers = []
    for sign in (1, -1):
        word = np.zeros(n, int)
        for shift in positions:
            for i, label in enumerate((2, 1, 2, 2, 1, 1)):
                word[(3 + i + sign * shift) % n] = label
        k = components(cyclic_table(word))[1]
        powers.append(tuple(int(k @ np.roll(k, j)) for j in range(n)))
        h = np.array([sum(k[j::4]) for j in range(4)])
        x, y = int(h[0] - h[2]), int(h[1] - h[3])
        assert x * x + y * y == 100
        K = circulant(k)
        slack = (100 * np.eye(n, dtype=int) - K.T @ K).astype(object)
        # The cos/sin period-four vectors span a known kernel and have
        # independent last-two coordinate restrictions. A positive definite
        # leading (n-2)-square block proves this is the full kernel and slack PSD.
        u = np.resize([1, 0, -1, 0], n)
        v = np.roll(u, 1)
        assert not np.any(slack @ u) and not np.any(slack @ v)
        mat = slack[:-2, :-2].copy()
        prev = 1
        for i in range(n - 2):
            p = mat[i, i]
            assert p > 0
            mat[i + 1 :, i + 1 :] = (
                p * mat[i + 1 :, i + 1 :] - np.outer(mat[i + 1 :, i], mat[i, i + 1 :])
            ) // prev
            prev = p
        print(
            "exact isospectral example",
            n,
            sign,
            "4*kappa Fourier at n/4",
            x,
            y,
            "classical equality",
            x * y == 0,
        )
    assert powers[0] == powers[1]


def previous_checks():
    def cap(errors, total, m, d=12):
        u = beta.ppf(0.975, errors + 1, total - errors) if errors < total else 1.0
        q = min(1 - m / d, u)
        return entropy([q, 1 - q]) + (1 - q) * np.log2(m) + q * np.log2(d - m)

    snapshots = {
        "Boston": ((169, 4016, 369, 3995), (370, 3983, 373, 3977)),
        "Kingston": ((388, 3761, 1108, 3897), (929, 3682, 919, 3703)),
        "Sherbrooke": ((735, 3677, 1486, 3663), (1456, 3714, 1527, 3640)),
        "Torino": ((623, 3617, 1502, 3735), (1395, 3584, 1323, 3529)),
    }
    for name, settings in snapshots.items():
        print(
            "archived snapshot upper W",
            name,
            [cap(a, n, m) + cap(b, v, 1) for (a, n, b, v), m in zip(settings, (6, 1))],
        )
    N = 32
    exact = sum(
        math.comb(N, i) * math.comb(N, j)
        for i, j in product(range(N + 1), repeat=2)
        if cap(i, N, 1, 2) + cap(j, N, 1, 2) < 1
    )
    print(
        "qubit product |0> times I/2, N=32 per basis, exact P6-prime false pass",
        F(exact, 2 ** (2 * N)),
    )
    N = 4096
    fourier = np.tile(np.array([4063] + [3] * 11) / (12 * N), 12)
    note = np.zeros((12, 12))
    note[0, :] = 1 / 12
    nr = np.random.default_rng(602)
    fr = np.random.default_rng(1729)
    for i in range(4):
        note_table = nr.multinomial(N, note.ravel()).reshape(12, 12)
        four_table = fr.multinomial(N, fourier).reshape(12, 12)
    a, b = np.indices((12, 12))
    e1 = note_table[~np.isin((b - a) % 12, list(CONS))].sum()
    e2 = four_table[(a + b) % 12 != 0].sum()
    print(
        "earlier fourth null sample: errors",
        e1,
        e2,
        "new witness upper",
        cap(e1, N, 6) + cap(e2, N, 1),
    )

    # The earlier review fixed the following random seeds for its stress test.
    def mm(t):
        marginal = t.sum(axis=-2)
        x = xlogy(marginal, marginal).sum(axis=-1) - xlogy(t, t).sum(axis=(-1, -2))
        return (x + ((t > 0).sum(axis=(-1, -2)) - (marginal > 0).sum(axis=-1)) / 2) / (
            N * np.log(2)
        )

    rng = np.random.default_rng(1729)
    bs = np.random.default_rng(308)
    passes = 0
    for i in range(350):
        tab = rng.multinomial(N, fourier).reshape(12, 12)
        draws = bs.multinomial(N, tab.ravel() / N, size=300).reshape(300, 12, 12)
        passes += 2 * mm(tab) - np.quantile(mm(draws), 0.025) < np.log2(12)
    print("old descriptive bootstrap interpreted as a verdict", passes, "of 350")


def extras():
    for n in (36, 48):
        spectrum_witness(n)
    print(
        "unequal-shot CHSH: local all-win probability",
        F(3, 4) ** 5,
        "bootstrap on that event [1,1]",
    )
    for n, con, per in [
        (7, {0, 2, 4, 5}, {0}),
        (7, {0, 2, 3, 4, 5}, {0, 4}),
        (12, {0, 3, 4, 7, 8, 9}, {0, 7}),
    ]:
        rows = cyclic_table([2 if d in per else int(d in con) for d in range(n)])
        c, k, _, _ = components(rows)
        ct = abs(plans(n) @ circulant(k)).sum(1).max()
        print(
            "variant",
            n,
            sorted(con),
            sorted(per),
            F(int(n * c.sum() + ct), 4 * n * len(con)),
            (c.sum() + max(abs(np.fft.fft(k)))) / (4 * len(con)),
        )
    diffs = []
    for lab in product(range(3), repeat=7):
        if not any(lab):
            continue
        rows = cyclic_table(lab)
        c, k, _, _ = components(rows)
        v = 7 * np.count_nonzero(lab)
        diffs.append(
            (7 * max(abs(np.fft.fft(k))) - abs(plans(7) @ circulant(k)).sum(1).max())
            / (4 * v)
        )
    gain = 0.846349523404844 - 23 / 28
    print(
        "7-note gains strictly above/equal diatonic",
        sum(d > gain + 1e-10 for d in diffs),
        sum(abs(d - gain) < 1e-10 for d in diffs),
    )
    score = 0.846349523404844 + 7e-7 * (1 - 0.42432134168448066)
    print("nonuniform instance explicit Bell score", score)
    for word in ("20100000", "21100000", "201000000000", "211000000000"):
        lab = list(map(int, word))
        c, k, _, _ = components(cyclic_table(lab))
        v = len(lab) * np.count_nonzero(lab)
        print(
            "quarter-frequency example",
            word,
            "classical",
            F(
                int(
                    len(lab) * c.sum()
                    + abs(plans(len(lab)) @ circulant(k)).sum(1).max()
                ),
                4 * v,
            ),
            "quantum",
            (c.sum() + max(abs(np.fft.fft(k)))) / (4 * np.count_nonzero(lab)),
        )


def ranged_survey():
    records = []
    target = build_game(ranges=(range(2, 10), range(7, 15)), cap=19)
    leader_gain = rational_born(target, STRATEGIES["best"]) - F(24, 31)
    rivals = []
    ordinary_max = F(0)
    for cap, n, start, off in product((100, 19, 16), (8, 10), range(7), range(15)):
        g = build_game(
            ranges=(range(start, start + n), range(start + off, start + off + n)),
            cap=cap,
        )
        W = len(g[0])
        c = classical(g)
        upper = F(c) if c == W else ns(g)
        records.append(
            (cap, n, start, off, W, sum(not w for w in g[0].values()), c, upper)
        )
        if (
            cap == 19
            and (n, start, off) != (8, 2, 5)
            and (upper - c) / W >= leader_gain
        ):
            u = observable_npa(g, "1")
            if u - F(c, W) >= leader_gain:
                u = observable_npa(g)
            rivals.append((float(u - F(c, W)), n, start, off))
        elif cap == 19 and (n, start, off) != (8, 2, 5):
            ordinary_max = max(ordinary_max, (upper - c) / W)
    assert (
        all(gap < float(leader_gain) for gap, *_ in rivals)
        and ordinary_max < leader_gain
    )
    print("Highest NS gap among other rivals", ordinary_max)
    print(
        "All 630 placements: number with certified classical=NS by cap",
        Counter(cap for cap, n, s, o, w, e, c, up in records if up == c),
    )
    print("Twelfth rival upper gaps requiring SDP", sorted(rivals, reverse=True))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true")
    opt = parser.parse_args()
    extras()
    detailed(opt.quick)
    for m in (8, 15):
        passage(m)
    statistics()
    previous_checks()
    family_tests(opt.quick)
    if not opt.quick:
        print("total with an advantage", sum(census(n) for n in range(3, 13)))
        ranged_survey()
