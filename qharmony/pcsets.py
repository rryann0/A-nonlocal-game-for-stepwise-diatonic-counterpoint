"""Pitch-class set theory on Z_N: interval content, the discrete Fourier transform, set classes.

Everything here is classical music theory and plain numpy. The quantum side (states.py) is
compared against these functions, so that each claim of the form "this quantum quantity equals
that music-theory quantity" is checked against an independent implementation.

Conventions
-----------
A pitch-class set is a sorted tuple of distinct integers in range(N). N = 12 is 12-tone equal
temperament; N = 4 is the diminished-seventh cycle {0, 3, 6, 9} of 12-TET written as {0, 1, 2, 3};
N = 8 and N = 16 are 8-EDO and 16-EDO.
"""

from itertools import combinations

import numpy as np

NOTE_NAMES = ["C", "C#", "D", "Eb", "E", "F", "F#", "G", "Ab", "A", "Bb", "B"]


def pcset(C, N=12):
    """Normalise any iterable of integers to a sorted tuple of distinct pitch classes mod N."""
    return tuple(sorted({int(c) % N for c in C}))


def indicator(C, N=12):
    """The characteristic function of C as a 0/1 vector of length N."""
    v = np.zeros(N)
    v[list(pcset(C, N))] = 1.0
    return v


def dft(C, N=12):
    """Fourier coefficients of the characteristic function: C^(k) = sum_{c in C} exp(-2 pi i k c / N).

    This is the transform of Lewin (1959) and Quinn (2006). |C^(k)| is invariant under transposition
    and inversion; |C^(0)| is the cardinality.
    """
    k = np.arange(N)[:, None]
    c = np.array(pcset(C, N))[None, :]
    return np.exp(-2j * np.pi * k * c / N).sum(axis=1)


def interval_function(C, N=12):
    """Lewin's interval function IFUNC(C, C): r[d] = number of ordered pairs (x, y) in C x C with y - x = d mod N.

    r[0] = |C|. This is also the cyclic autocorrelation of the characteristic function.
    """
    C = pcset(C, N)
    r = np.zeros(N, dtype=int)
    for x in C:
        for y in C:
            r[(y - x) % N] += 1
    return r


def interval_class_vector(C, N=12):
    """Forte's interval-class vector: unordered pairs at interval class 1 .. N // 2."""
    r = interval_function(C, N)
    icv = [int(r[d]) for d in range(1, (N + 1) // 2)]
    if N % 2 == 0:
        icv.append(int(r[N // 2]) // 2)
    return tuple(icv)


def transpose(C, t, N=12):
    return pcset([c + t for c in C], N)


def invert(C, N=12):
    return pcset([-c for c in C], N)


def multiply(C, m, N=12):
    """The multiplicative transform M_m (m a unit of Z_N); M_5 and M_7 swap the chromatic scale and the circle of fifths."""
    return pcset([m * c for c in C], N)


def set_class(C, N=12, inversion=True):
    """Canonical representative of the T (inversion=False) or T/I (inversion=True) orbit: the smallest tuple."""
    forms = [transpose(C, t, N) for t in range(N)]
    if inversion:
        inv = invert(C, N)
        forms += [transpose(inv, t, N) for t in range(N)]
    return min(forms)


def all_pcsets(N=12, sizes=None):
    """Every nonempty subset of Z_N (or only those of the given cardinalities)."""
    sizes = range(1, N + 1) if sizes is None else sizes
    for k in sizes:
        for C in combinations(range(N), k):
            yield C


def set_classes(N=12, inversion=True):
    """Dictionary: canonical representative -> list of all sets in that class."""
    classes = {}
    for C in all_pcsets(N):
        classes.setdefault(set_class(C, N, inversion), []).append(C)
    return classes


def stabilizer(C, N=12):
    """Transpositions t with C + t = C. A nontrivial stabilizer is Messiaen's 'limited transposition'."""
    C = pcset(C, N)
    return tuple(t for t in range(N) if transpose(C, t, N) == C)


def names(C):
    """Note names for a 12-TET pitch-class set."""
    return " ".join(NOTE_NAMES[c % 12] for c in C)


# Interval sets used as two-voice harmonic rules. Entries are semitones from the lower to the upper voice, mod 12.
RULES_12TET = {
    "unison only": (0,),
    "parallel fifths (organum)": (7,),
    "perfect consonances": (0, 7),
    "imperfect consonances": (3, 4, 8, 9),
    "consonances (counterpoint)": (0, 3, 4, 7, 8, 9),
    "consonances incl. fourth": (0, 3, 4, 5, 7, 8, 9),
    "dissonances": (1, 2, 5, 6, 10, 11),
    "no unison (no doubling)": tuple(range(1, 12)),
    "whole-tone related": (0, 2, 4, 6, 8, 10),
    "minor-third related": (0, 3, 6, 9),
    "tritone or unison": (0, 6),
    "no constraint": tuple(range(12)),
}


# ----------------------------------------------------------------------------- the two extreme kinds of interval set

def is_coset(C, N=12):
    """True when C is a coset of a subgroup of Z_N: |C| divides N and C is one residue class modulo N/|C|.

    Examples in Z_12: a single interval, a tritone pair {0, 6}, an augmented triad, a diminished seventh chord,
    a whole-tone scale, the full chromatic. These are the sets with C + h = C for exactly |C| transpositions h.
    """
    C = pcset(C, N)
    if N % len(C):
        return False
    step = N // len(C)
    return len({c % step for c in C}) == 1


def is_difference_set(C, N=12):
    """True when every non-zero interval occurs equally often between members of C (a cyclic difference set).

    Trivial cases: one note, all notes, all notes but one. Non-trivial ones need |C|(|C|-1) = lambda (N-1), which
    has no solution with 1 < |C| < 11 in Z_12; they exist for example in Z_7 {1,2,4}, Z_13 {0,1,3,9}, Z_31.
    """
    r = interval_function(C, N)
    return bool(np.all(r[1:] == r[1]))


def additive_energy(C, N=12):
    """Number of quadruples (a, b, c, d) in C with a - b = c - d (mod N): the sum of squares of the interval function."""
    r = interval_function(C, N)
    return int((r.astype(np.int64) ** 2).sum())
