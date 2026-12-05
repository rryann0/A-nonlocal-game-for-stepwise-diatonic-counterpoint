"""Stepwise private-note games on a cyclic scale, solved in closed form (PROOFS.md, T12 and its corollaries).

The family. A scale of n degrees in a circle (Z_n). A set C of interval classes counts as consonant and a subset P of C as
perfect. A referee draws a degree l and a consonant interval d uniformly, tells the lower voice l and the upper voice
u = l + d, and each voice moves one degree up or down. They win when the new interval is consonant, a perfect interval
is not repeated, and a perfect interval is not entered by similar motion. With n = 7, C = {0, 2, 4, 5} (octave, third,
fifth, sixth) and P = {0, 4} this is the diatonic game of PROOFS.md T7.

For such a game, with a, b = +1 for "up" and -1 for "down", every behaviour without signalling wins with probability

    c0 + (1 / (n |C|)) * sum over l and d in C of kappa[d] <a_l b_(l+d)>,

    kappa[d] = s/2 - (i + o)/4,     c0 = (1/|C|) sum over d in C of (s/2 + (i + o)/4),

where s = 1 if d is imperfect (similar motion wins), i = 1 if d - 2 is consonant (lower up, upper down wins) and
o = 1 if d + 2 is consonant (lower down, upper up wins). No term depends on one voice alone, whatever C and P are.
Hence (Tsirelson's theorem) the entangled value is c0 + max_k |kappa^(k)| / |C| with kappa^ the Fourier transform of
kappa, reached with one maximally entangled qubit pair measured at angles 2 pi k l / n.

Everything here is exact or closed-form; `game` builds the same game from the rule text for cross-checks.
"""

import itertools
from fractions import Fraction

import numpy as np

from . import rulegame as rg

DIATONIC = (7, (0, 2, 4, 5), (0, 4))            # n, consonant interval classes in scale steps, perfect ones
CHROMATIC = (12, (0, 3, 4, 7, 8, 9), (0, 7))


def _sets(n, C, P):
    if n < 3:
        raise ValueError("at least three degrees are needed: with two, contrary motion returns to the same interval class")
    C = sorted({int(d) % n for d in C})
    P = sorted({int(d) % n for d in P})
    if not C:
        raise ValueError("at least one consonant interval is needed")
    if not set(P) <= set(C):
        raise ValueError("perfect intervals must be consonant")
    return C, P


def game(n, C, P):
    """The game as a rulegame.Game, built from the rule text (not from the coefficients below).

    Questions: lower degree l, upper degree u, asked when u - l is in C. Answers: 0 = one degree up, 1 = one degree down.
    """
    C, P = _sets(n, C, P)
    win = np.zeros((n, n, 2, 2))
    pi = np.zeros((n, n))
    for l in range(n):
        for u in range(n):
            d = (u - l) % n
            if d not in C:
                continue
            pi[l, u] = 1.0
            for a, dl in enumerate((+1, -1)):
                for b, du in enumerate((+1, -1)):
                    after = (d + du - dl) % n
                    if after not in C:
                        continue                              # the new vertical must be consonant
                    if d in P and after == d:
                        continue                              # a perfect interval is not repeated (both voices move)
                    if after in P and dl == du:
                        continue                              # no similar motion into a perfect interval
                    win[l, u, a, b] = 1.0
    return rg.Game(pi / pi.sum(), win, {"x": list(range(n)), "y": list(range(n)), "a": ["up", "down"], "b": ["up", "down"],
                                        "verticals": int(pi.sum()),
                                        "dead_ends": [(l, u) for l in range(n) for u in range(n) if pi[l, u] > 0 and win[l, u].sum() == 0]})


def coefficients(n, C, P):
    """(kappa, c0): the correlation coefficient of every interval class as a list of n Fractions, and the constant."""
    C, P = _sets(n, C, P)
    kappa = [Fraction(0)] * n
    const = Fraction(0)
    for d in C:
        s = 0 if d in P else 1
        i = 1 if (d - 2) % n in C else 0
        o = 1 if (d + 2) % n in C else 0
        kappa[d] = Fraction(2 * s - i - o, 4)
        const += Fraction(2 * s + i + o, 4)
    return kappa, const / len(C)


def spectrum(n, C, P):
    """|kappa^(k)| for k = 0 .. n-1, where kappa^(k) = sum_d kappa[d] exp(2 pi i k d / n)."""
    kappa, _ = coefficients(n, C, P)
    return np.abs(np.fft.ifft(np.array([float(x) for x in kappa])) * n)


def dominant_frequencies(n, C, P, tol=1e-9):
    """The frequencies k at which |kappa^(k)| is largest (k and n - k always come together)."""
    spec = spectrum(n, C, P)
    return [int(k) for k in np.flatnonzero(spec >= spec.max() - tol)]


def entangled_value(n, C, P):
    """The largest success probability of entangled voices: c0 + max_k |kappa^(k)| / |C| (PROOFS.md T12)."""
    C_, _ = _sets(n, C, P)
    _, c0 = coefficients(n, C, P)
    return float(c0) + float(spectrum(n, C, P).max()) / len(C_)


def strategy_angles(n, C, P):
    """(k, lower angles, upper angles) of an optimal strategy on one maximally entangled qubit pair.

    The voice on degree j measures cos(t) Z + sin(t) X; outcome +1 means "up". Lower voice: t = 2 pi k j / n. Upper
    voice: t = 2 pi k j / n + phase, with the phase that aligns the correlations cos(t_u - t_l) with kappa.
    """
    kappa, _ = coefficients(n, C, P)
    kap = np.array([float(x) for x in kappa])
    k = dominant_frequencies(n, C, P)[0]
    phase = -float(np.angle((kap * np.exp(2j * np.pi * k * np.arange(n) / n)).sum()))
    lower = [2 * np.pi * k * j / n for j in range(n)]
    return k, lower, [t + phase for t in lower]


def _necklaces(n):
    """One +-1 vector from every orbit of rotations and of the global sign flip."""
    seen, reps = set(), []
    for bits in range(2 ** n):
        a = tuple((bits >> i) & 1 for i in range(n))
        if a in seen:
            continue
        for s in range(n):
            r = a[s:] + a[:s]
            seen.add(r)
            seen.add(tuple(1 - x for x in r))
        reps.append([1 if x else -1 for x in a])
    return np.array(reps, dtype=np.int64)


def classical_value(n, C, P):
    """The exact classical value as a Fraction: every plan of the lower voice, with the upper voice's best reply.

    sum_(l,u) kappa[u - l] a_l b_u is largest, for a given plan a of the lower voice, at b_u = sign(sum_l kappa[u - l] a_l).
    Rotating a plan or flipping all its signs does not change that maximum, so one plan per orbit is enough.
    """
    C_, _ = _sets(n, C, P)
    kappa, c0 = coefficients(n, C, P)
    k4 = np.array([int(4 * x) for x in kappa], dtype=np.int64)
    best = 0
    for a in _necklaces(n):
        best = max(best, int(sum(abs(int(sum(k4[(u - l) % n] * a[l] for l in range(n)))) for u in range(n))))
    return c0 + Fraction(best, 4 * n * len(C_))


def optimal_plans(n, C, P):
    """Every optimal pair of written plans (a, b), as tuples of +1 (up) and -1 (down) by degree. For small n only."""
    kappa, _ = coefficients(n, C, P)
    k4 = np.array([int(4 * x) for x in kappa], dtype=np.int64)
    M = np.array([[k4[(u - l) % n] for u in range(n)] for l in range(n)])
    best, plans = None, []
    for a in itertools.product((1, -1), repeat=n):
        col = np.array(a) @ M
        for b in itertools.product((1, -1), repeat=n):
            v = int(col @ np.array(b))
            if best is None or v > best:
                best, plans = v, []
            if v == best:
                plans.append((a, b))
    return plans


def verdict(n, C, P, tol=1e-9):
    """What the spectrum alone says about an advantage (PROOFS.md, corollaries of T12).

    Returns one of
      "none: coefficients of one sign"        kappa has no negative entry or no positive entry
      "none: frequency 0 dominant"            a constant pattern is optimal, and a written plan can follow it
      "none: frequency n/2 dominant"          an alternating pattern is optimal, likewise
      "none: frequency n/4 dominant, on an axis"   the only dominant frequencies are n/4 and 3n/4 and kappa^(n/4) is real
                                              or purely imaginary (C12.2 (iv); decided in integer arithmetic)
      "advantage"                             proved: n odd and frequency 0 not dominant; or n not divisible by 8 and no
                                              dominant frequency of period 1, 2 or 4; or the only dominant frequencies
                                              are n/4 and 3n/4 and kappa^(n/4) is neither real nor purely imaginary
      "not decided by these criteria"         everything else (n even; ties that involve n/4, or n divisible by 8).
                                              The general criterion of C12.2 still decides such a case; these
                                              shortcuts do not.
    """
    kappa, _ = coefficients(n, C, P)
    if all(x >= 0 for x in kappa) or all(x <= 0 for x in kappa):
        return "none: coefficients of one sign"
    dom = dominant_frequencies(n, C, P, tol)
    if 0 in dom:
        return "none: frequency 0 dominant"
    if n % 2 == 0 and n // 2 in dom:
        return "none: frequency n/2 dominant"
    if n % 2 == 1:
        return "advantage"
    if n % 4 == 0 and dom == [n // 4, 3 * n // 4]:
        re, im = quarter_coefficient(n, C, P)
        return "none: frequency n/4 dominant, on an axis" if re == 0 or im == 0 else "advantage"
    periods = {n // int(np.gcd(n, k)) for k in dom}
    if n % 8 != 0 and not periods & {1, 2, 4}:
        return "advantage"
    return "not decided by these criteria"


def quarter_coefficient(n, C, P):
    """4 kappa^(n/4) = sum_d 4 kappa_d i^d as a pair of integers (real part, imaginary part); n divisible by 4."""
    kappa, _ = coefficients(n, C, P)
    k4 = [int(4 * x) for x in kappa]
    return sum(k4[0::4]) - sum(k4[2::4]), sum(k4[1::4]) - sum(k4[3::4])


def verdict_table(r, tol=1e-9):
    """verdict() for every system of a classify() result, vectorised. Returns an array of the same strings."""
    n, K, spec = r["n"], r["kappa4"], r["spectrum"]
    dom = spec >= spec.max(axis=1)[:, None] - tol
    one_sign = (K >= 0).all(axis=1) | (K <= 0).all(axis=1)
    out = np.full(len(K), "not decided by these criteria", dtype=object)
    period = np.array([n // int(np.gcd(n, k)) for k in range(n)])
    special = dom[:, np.isin(period, (1, 2, 4))].any(axis=1)
    if n % 2 == 1:
        out[:] = "advantage"
    elif n % 8 != 0:
        out[~special] = "advantage"
    if n % 4 == 0:
        q = n // 4
        only_quarter = dom[:, q] & dom[:, 3 * q] & (dom.sum(axis=1) == 2)
        re = K[:, 0::4].sum(axis=1) - K[:, 2::4].sum(axis=1)
        im = K[:, 1::4].sum(axis=1) - K[:, 3::4].sum(axis=1)
        on_axis = (re == 0) | (im == 0)
        out[only_quarter & on_axis] = "none: frequency n/4 dominant, on an axis"
        out[only_quarter & ~on_axis] = "advantage"
    if n % 2 == 0:
        out[dom[:, n // 2]] = "none: frequency n/2 dominant"
    out[dom[:, 0]] = "none: frequency 0 dominant"
    out[one_sign] = "none: coefficients of one sign"
    return out


def relabelling_classes(r, inversion=False):
    """Group the systems of a classify() result into games that differ only by a relabelling of the notes.

    Adding t to every interval class (C + t, P + t) is the same game with the upper voice's notes renamed; replacing
    every interval class d by -d is the same game with both scales read downwards and 'up' and 'down' exchanged
    (inversion=True counts that as the same game too). Returns an integer class label for every system.
    """
    n = r["n"]
    labels = np.array([[(int(c) >> d & 1) + (int(p_) >> d & 1) for d in range(n)] for c, p_ in zip(r["C"], r["P"])], dtype=np.int64)
    weights = 3 ** np.arange(n, dtype=np.int64)
    key = None
    for base in ((labels, labels[:, ::-1]) if inversion else (labels,)):
        for t in range(n):
            code = np.roll(base, t, axis=1) @ weights
            key = code if key is None else np.minimum(key, code)
    return np.unique(key, return_inverse=True)[1]


def classify(n, chunk=1500):
    """Every system (C, P) on Z_n with C non-empty: exact classical value, entangled value, spectrum.

    Returns a dict of arrays over the 3**n - 1 systems: 'C' and 'P' as bit masks (bit d set when d is in the set), 'size',
    'classical_num' and 'den' (the classical value is classical_num / den exactly), 'entangled', 'gain', 'spectrum'
    (|kappa^(k)|), and 'kappa4' (4 kappa as integers).
    """
    K, const, size, Cm, Pm = [], [], [], [], []
    for cmask in range(1, 2 ** n):
        C = [d for d in range(n) if cmask >> d & 1]
        i = np.array([cmask >> ((d - 2) % n) & 1 for d in C])
        o = np.array([cmask >> ((d + 2) % n) & 1 for d in C])
        for psub in range(2 ** len(C)):
            s = np.array([0 if psub >> j & 1 else 1 for j in range(len(C))])
            k4 = np.zeros(n, dtype=np.int64)
            k4[C] = 2 * s - (i + o)
            K.append(k4)
            const.append(int((2 * s + i + o).sum()))
            size.append(len(C))
            Cm.append(cmask)
            Pm.append(sum(1 << C[j] for j in range(len(C)) if psub >> j & 1))
    K, const, size = np.array(K), np.array(const), np.array(size)
    FA = np.fft.fft(_necklaces(n), axis=1)
    best = np.zeros(len(K), dtype=np.int64)
    for start in range(0, len(K), chunk):
        FK = np.fft.fft(K[start:start + chunk], axis=1)
        # circular convolutions of small integers, sum_l k4[u - l] a[l]: the rounded result is exact
        conv = np.rint(np.fft.ifft(FK[:, None, :] * FA[None, :, :], axis=2).real)
        best[start:start + chunk] = np.abs(conv).sum(axis=2).max(axis=1).astype(np.int64)
    spec = np.abs(np.fft.fft(K, axis=1)) / 4
    den = 4 * n * size
    classical_num = n * const + best
    entangled = (n * const + 4 * n * spec.max(axis=1)) / den
    return {"n": n, "C": np.array(Cm), "P": np.array(Pm), "size": size, "classical_num": classical_num, "den": den,
            "classical": classical_num / den, "entangled": entangled, "gain": entangled - classical_num / den, "spectrum": spec, "kappa4": K}


def members(n, mask):
    """The set encoded by a bit mask of classify()."""
    return [d for d in range(n) if int(mask) >> d & 1]
