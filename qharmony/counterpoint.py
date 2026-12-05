"""Two-voice first-species counterpoint as a transition system, and its rule state.

A vertical is a pair (lower pitch, upper pitch) sounding together. The rules split into
  vertical rules    which verticals may sound at all                (a relation between the voices)
  transition rules  which vertical may follow which                 (a relation between time steps)
so the set of valid passages of length L is the set of walks of length L in a directed graph with
adjacency matrix T. The uniform superposition over all valid passages,

    |Psi_L> = Z_L^(-1/2)  sum over valid passages |l_1 u_1 l_2 u_2 ... l_L u_L>,

is the horizontal analogue of the vertical rule state in states.py. Measuring it in the note basis
returns a uniformly random valid passage, so every rule holds with probability 1 by construction.

Rules implemented (after Fux, as usually formalised for constraint solvers)
  V1  the harmonic interval is a consonance: unison/octave, third, fifth or sixth (mod 12: 0 3 4 7 8 9)
  V2  no voice crossing, and no unison unless allow_unison
  V3  (optional, max_span) the voices are at most max_span semitones apart. Textbooks set this limit at a tenth or a
      twelfth; with max_span=None, the default, the voices may be as far apart as their ranges allow
  M1  each voice moves by a step, a third, a fourth or a fifth, or repeats (semitones 0 1 2 3 4 5 7)
  T1  the two voices do not both repeat
  T2  no parallel perfect consonances (fifth to fifth, octave to octave) when both voices move
  T3  no direct (hidden) fifths or octaves: a perfect consonance is not approached by similar motion
"""

import numpy as np

from .states import shannon

MAJOR = (0, 2, 4, 5, 7, 9, 11)
CONSONANT = frozenset({0, 3, 4, 7, 8, 9})
PERFECT = frozenset({0, 7})
MELODIC = frozenset({0, 1, 2, 3, 4, 5, 7})


def diatonic(lo, hi, tonic=0, scale=MAJOR):
    """MIDI pitches of the scale between lo and hi inclusive."""
    return [m for m in range(lo, hi + 1) if (m - tonic) % 12 in scale]


def sign(x):
    return (x > 0) - (x < 0)


class FirstSpecies:
    def __init__(self, lower, upper, allow_unison=False, melodic=MELODIC, max_span=None):
        self.lower = list(lower)
        self.upper = list(upper)
        self.allow_unison = allow_unison
        self.melodic = frozenset(melodic)
        self.max_span = max_span
        self.verticals = [(l, u) for l in self.lower for u in self.upper if self.vertical_ok(l, u)]
        self.index = {v: i for i, v in enumerate(self.verticals)}
        n = len(self.verticals)
        self.T = np.zeros((n, n))
        for i, a in enumerate(self.verticals):
            for j, b in enumerate(self.verticals):
                if self.transition_ok(a, b):
                    self.T[i, j] = 1.0

    # ------------------------------------------------------------------ the rules
    def vertical_ok(self, l, u):
        if u < l or (u == l and not self.allow_unison):
            return False  # V2
        if self.max_span is not None and u - l > self.max_span:
            return False  # V3
        return (u - l) % 12 in CONSONANT  # V1

    def transition_ok(self, a, b):
        (l1, u1), (l2, u2) = a, b
        dl, du = l2 - l1, u2 - u1
        if abs(dl) not in self.melodic or abs(du) not in self.melodic:
            return False  # M1
        if dl == 0 and du == 0:
            return False  # T1
        i1, i2 = (u1 - l1) % 12, (u2 - l2) % 12
        if i1 in PERFECT and i2 == i1 and dl != 0 and du != 0:
            return False  # T2
        if i2 in PERFECT and sign(dl) == sign(du) and dl != 0:
            return False  # T3
        return True

    # ------------------------------------------------------------------ counting
    def count(self, L):
        """Number of valid passages of length L (exact integer arithmetic)."""
        T = self.T.astype(int).astype(object)
        v = np.ones(len(self.verticals), dtype=object)
        for _ in range(L - 1):
            v = T.dot(v)
        return int(v.sum())

    def growth_rate(self):
        """Perron eigenvalue of T: valid passages multiply by this factor per added step."""
        return float(np.max(np.abs(np.linalg.eigvals(self.T))))

    def passages(self, L):
        """Every valid passage of length L as a tuple of vertical indices (depth-first enumeration)."""
        succ = [np.flatnonzero(row).tolist() for row in self.T]

        def extend(prefix):
            if len(prefix) == L:
                yield tuple(prefix)
                return
            for j in succ[prefix[-1]]:
                yield from extend(prefix + [j])

        for i in range(len(self.verticals)):
            yield from extend([i])

    def sample(self, L, rng, size=1):
        """Uniform samples of valid passages, by backward counting (no rejection).

        This is a Markov chain whose transition probabilities depend on the number of steps left: from vertical i,
        with m steps to go, the next vertical j has probability T[i, j] r_m[j] / r_(m+1)[i], r_m = T^m 1. A walk
        that picks uniformly among the allowed successors samples a different distribution. The counts are held
        in floating point, which is exact up to about 2^53 passages (length 14 for the wide graph); for longer
        passages use integer counts (count()).
        """
        n = len(self.verticals)
        r = [np.ones(n)]
        for _ in range(L - 1):
            r.append(self.T @ r[-1])
        r = r[::-1]  # r[t][i] = number of valid completions of a passage that is in state i at step t
        out = []
        for _ in range(size):
            p = r[0] / r[0].sum()
            s = [int(rng.choice(n, p=p))]
            for t in range(1, L):
                w = self.T[s[-1]] * r[t]
                s.append(int(rng.choice(n, p=w / w.sum())))
            out.append(tuple(s))
        return out

    # ------------------------------------------------------------------ entanglement across cuts
    def time_cut_spectrum(self, L, t):
        """Schmidt probabilities of |Psi_L> across the cut between steps t and t+1 (1 <= t < L).

        With l[i] = number of valid prefixes of length t ending in vertical i and r[j] = number of valid
        suffixes of length L - t starting in vertical j, the Schmidt matrix is G[i, j] = sqrt(l[i]) T[i, j] sqrt(r[j]).
        """
        n = len(self.verticals)
        l = np.ones(n)
        for _ in range(t - 1):
            l = l @ self.T
        r = np.ones(n)
        for _ in range(L - t - 1):
            r = self.T @ r
        G = np.sqrt(l)[:, None] * self.T * np.sqrt(r)[None, :]
        s = np.linalg.svd(G, compute_uv=False) ** 2
        return s / s.sum()

    def voice_cut_matrix(self, L):
        """0/1 matrix A[lower line, upper line] over the lines that occur in some valid passage of length L."""
        lows, ups, pairs = {}, {}, []
        for p in self.passages(L):
            lo = tuple(self.verticals[i][0] for i in p)
            up = tuple(self.verticals[i][1] for i in p)
            pairs.append((lows.setdefault(lo, len(lows)), ups.setdefault(up, len(ups))))
        A = np.zeros((len(lows), len(ups)))
        for i, j in pairs:
            A[i, j] = 1.0
        return A, list(lows), list(ups)

    def voice_cut_spectrum(self, L):
        """Schmidt probabilities of |Psi_L> across the cut (whole lower line | whole upper line)."""
        A, _, _ = self.voice_cut_matrix(L)
        s = np.linalg.svd(A, compute_uv=False) ** 2
        return s / s.sum()

    def line_mutual_information(self, L):
        """Classical mutual information (bits) between the measured lower line and the measured upper line."""
        A, _, _ = self.voice_cut_matrix(L)
        P = A / A.sum()
        return shannon(P.sum(axis=1)) + shannon(P.sum(axis=0)) - shannon(P)

    def bulk_conditional_information(self):
        """Lower bound, in bits per step, on the growth of the voice-cut entropy of long passages (PROOFS.md, P8).

        Deep inside a long uniformly random valid passage the next vertical j follows the previous one i with
        probability T[i, j] r[j] / (lam r[i]), and i occurs with probability l[i] r[i] / (l . r), where lam, r and l
        are the Perron eigenvalue and the right and left Perron vectors of T. Returns the average over i of the
        mutual information between the two voices' next notes given i. It is positive as soon as some vertical has
        a set of successors that is not a rectangle.
        """
        w, vr = np.linalg.eig(self.T)
        k = int(np.argmax(w.real))
        lam, r = float(w[k].real), np.abs(vr[:, k].real)
        wl, vl = np.linalg.eig(self.T.T)
        l = np.abs(vl[:, int(np.argmax(wl.real))].real)
        pi = l * r / (l @ r)
        P = self.T * r[None, :] / (lam * r[:, None])
        li = {m: i for i, m in enumerate(self.lower)}
        ui = {m: i for i, m in enumerate(self.upper)}
        total = 0.0
        for i in range(len(self.verticals)):
            J = np.zeros((len(self.lower), len(self.upper)))
            for j in np.flatnonzero(P[i]):
                lo, up = self.verticals[j]
                J[li[lo], ui[up]] = P[i, j]
            total += pi[i] * (shannon(J.sum(axis=1)) + shannon(J.sum(axis=0)) - shannon(J))
        return float(total)

    # ------------------------------------------------------------------ the state itself
    def amplitudes(self, L):
        """Dense amplitude tensor of |Psi_L> with axes (l_1, u_1, ..., l_L, u_L) indexed into self.lower / self.upper."""
        kl, ku = len(self.lower), len(self.upper)
        li = {m: i for i, m in enumerate(self.lower)}
        ui = {m: i for i, m in enumerate(self.upper)}
        psi = np.zeros((kl, ku) * L)
        for p in self.passages(L):
            idx = tuple(x for i in p for x in (li[self.verticals[i][0]], ui[self.verticals[i][1]]))
            psi[idx] = 1.0
        return psi / np.linalg.norm(psi)


def all_pairs_fraction(fs, L):
    """Fraction of all note strings of length L (any notes in range, both voices) that satisfy every rule."""
    return fs.count(L) / float(len(fs.lower) * len(fs.upper)) ** L


def violations(lower_line, upper_line, allow_unison=False):
    """Independent rule checker for a finished passage, written without reference to FirstSpecies.

    Takes the two melodic lines as MIDI numbers and returns a list of (rule, position) for every broken rule.
    The tests use it to confirm that everything in the support of |Psi_L> is rule-abiding, and that
    random note strings mostly are not.
    """
    found = []
    for t, (l, u) in enumerate(zip(lower_line, upper_line)):
        if u < l:
            found.append(("V2 voice crossing", t))
        if u == l and not allow_unison:
            found.append(("V2 unison", t))
        if (u - l) % 12 in (1, 2, 5, 6, 10, 11):
            found.append(("V1 dissonance", t))
    for t in range(len(lower_line) - 1):
        dl = lower_line[t + 1] - lower_line[t]
        du = upper_line[t + 1] - upper_line[t]
        for name, d in (("lower", dl), ("upper", du)):
            if abs(d) == 6 or abs(d) > 7:
                found.append((f"M1 {name} leap", t))
        if dl == 0 and du == 0:
            found.append(("T1 both repeat", t))
        before = (upper_line[t] - lower_line[t]) % 12
        after = (upper_line[t + 1] - lower_line[t + 1]) % 12
        if before == after and before in (0, 7) and dl != 0 and du != 0:
            found.append(("T2 parallel perfect", t))
        if after in (0, 7) and dl * du > 0:
            found.append(("T3 direct perfect", t))
    return found
