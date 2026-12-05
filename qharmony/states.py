"""Harmonic rules as bipartite quantum states.

A two-voice harmonic rule is a relation R between the pitches of voice A and the pitches of voice B,
stored as a 0/1 matrix M with M[a, b] = 1 when the pair (a, b) is allowed. The rule state is

    |R> = |R|^(-1/2)  sum_{(a, b) in R} |a>|b>

and is stored as the amplitude matrix psi[a, b], so every bipartite quantity is linear algebra on psi:

    Schmidt coefficients          singular values of psi
    reduced state of voice A      psi psi^dagger
    note-basis joint distribution |psi|^2
    measurement in another basis  U_A psi U_B^T

No quantum library is needed here; circuits.py builds the same states from gates and the tests
check that the two agree.
"""

import numpy as np

from .pcsets import dft, interval_function, pcset

TOL = 1e-12


# ----------------------------------------------------------------------------- rules -> states

def interval_rule(C, N=12):
    """Relation matrix of a transposition-invariant rule: M[a, b] = 1 iff (b - a) mod N is in C."""
    C = set(pcset(C, N))
    a = np.arange(N)[:, None]
    b = np.arange(N)[None, :]
    return np.isin((b - a) % N, list(C)).astype(float)


def relation(pitches_a, pitches_b, allowed):
    """Relation matrix from a predicate allowed(a, b) over two lists of pitches."""
    return np.array([[1.0 if allowed(a, b) else 0.0 for b in pitches_b] for a in pitches_a])


def rule_state(M, weights=None):
    """Amplitude matrix of the rule state. With weights W >= 0 the amplitudes are sqrt(W) on the support of M."""
    M = np.asarray(M, dtype=float)
    amp = M if weights is None else np.sqrt(np.asarray(weights, dtype=float)) * (M > 0)
    norm = np.linalg.norm(amp)
    if norm == 0:
        raise ValueError("the rule allows nothing")
    return amp / norm


# ----------------------------------------------------------------------------- entropies

def shannon(p):
    """Shannon entropy in bits of a probability vector or array (zeros are ignored)."""
    p = np.asarray(p, dtype=float).ravel()
    p = p[p > TOL]
    return float(-(p * np.log2(p)).sum())


def schmidt(psi):
    """Schmidt probabilities (squared singular values, descending, summing to 1)."""
    s = np.linalg.svd(np.asarray(psi), compute_uv=False)
    return s**2


def schmidt_rank(psi, tol=1e-9):
    return int((schmidt(psi) > tol).sum())


def entanglement_entropy(psi):
    """Von Neumann entropy of either voice's reduced state, in ebits."""
    return shannon(schmidt(psi))


def renyi2_entropy(psi):
    """Renyi-2 entanglement entropy, -log2 Tr(rho_A^2)."""
    return float(-np.log2((schmidt(psi) ** 2).sum()))


def reduced_state(psi):
    """Reduced density matrix of voice A."""
    psi = np.asarray(psi)
    return psi @ psi.conj().T


# ----------------------------------------------------------------------------- measured statistics

def note_distribution(psi):
    """Joint distribution of the two measured notes, P[a, b] = |psi[a, b]|^2."""
    return np.abs(np.asarray(psi)) ** 2


def mutual_information(P):
    """Classical mutual information (bits) between the row and column variables of a joint distribution."""
    P = np.asarray(P, dtype=float)
    return shannon(P.sum(axis=1)) + shannon(P.sum(axis=0)) - shannon(P)


def conditional_entropy(P, shots=None):
    """H(row | column) in bits.

    For an exact distribution leave shots=None. For a distribution estimated from `shots` samples the plug-in
    entropy is biased low, by about (occupied cells - 1) / (2 shots ln 2); passing shots adds the Miller-Madow
    correction, (occupied joint cells - occupied column cells) / (2 shots ln 2).

    The corrected value is a point estimate only. It is still biased low when some cells are rare or unobserved, and
    a bootstrap interval around it inherits that bias: the independent review of December 2026 exhibited a product
    state that this estimate, with a bootstrap interval, placed below the bound for unentangled states. No verdict
    in this package rests on it. Certificates use certified_entropy_upper below.
    """
    P = np.asarray(P, dtype=float)
    h = shannon(P) - shannon(P.sum(axis=0))
    if shots:
        h += (np.count_nonzero(P > 0) - np.count_nonzero(P.sum(axis=0) > 0)) / (2 * shots * np.log(2))
    return h


def fano_bound(e, m, d):
    """Upper bound in bits on H(A | B) when every outcome of B predicts a set of m of the d outcomes of A and A falls
    outside the predicted set with probability e:  h(e) + (1 - e) log2 m + e log2(d - m).

    Proof: let F say whether A is outside the predicted set. H(A|B) <= H(A, F|B) = H(F|B) + H(A|B, F)
    <= h(e) + (1 - e) log2 m + e log2(d - m). The right side increases with e up to e = 1 - m/d, where it equals
    log2 d, so when e is only known to be at most u the bound is taken at min(u, 1 - m/d).
    For a rule state the predicted sets are the notes allowed by the rule (m = number of allowed intervals) in the
    note basis and the single opposite index (m = 1) in the Fourier basis; without noise e = 0 in both.
    """
    if m >= d:
        return float(np.log2(d))
    e = min(max(float(e), 0.0), 1 - m / d)
    return float(shannon([e, 1 - e]) + (1 - e) * np.log2(m) + e * np.log2(d - m))


def binomial_upper(errors, n, alpha=0.025):
    """One-sided Clopper-Pearson upper confidence limit (level 1 - alpha) for a probability, from `errors` in n trials."""
    from scipy.stats import beta

    errors, n = int(errors), int(n)
    if n <= 0 or errors >= n:
        return 1.0
    return float(beta.ppf(1 - alpha, errors + 1, n - errors))


def binomial_lower(successes, n, alpha=0.025):
    """One-sided Clopper-Pearson lower confidence limit (level 1 - alpha) for a probability, from `successes` in n trials.

    For n independent trials with ONE success probability. For trials with different success probabilities (the
    circuits of one game) this limit is not valid in general as a bound on their average: with two trials of success
    probabilities 0.0251 and 0 it exceeds the average with probability 2.51% at alpha = 2.5% (second review; Mattner
    and Tasto 2015, who show that the failure is confined to a single observed success). Verdicts on games therefore
    use pooled_test_thresholds, which carries the condition under which the pooled test is valid (PROOFS.md P11).
    """
    from scipy.stats import beta

    successes, n = int(successes), int(n)
    if n <= 0 or successes <= 0:
        return 0.0
    return float(beta.ppf(alpha, successes, n - successes + 1))


def pooled_test_thresholds(n, bound, alpha=0.025):
    """Thresholds of the two one-sided tests of a success probability against `bound`, from the wins pooled over n shots.

    Returns (c_up, valid_up, c_low, valid_low).
      c_up   the smallest count c with P(Bin(n, bound) >= c) <= alpha (n + 1 when no count is enough). Observed wins
             K >= c_up are taken as evidence that the success probability is above the bound.
      c_low  the largest count c with P(Bin(n, bound) <= c) <= alpha (-1 when no count is enough). K <= c_low is
             evidence that it is below.
    The n shots may come from circuits with DIFFERENT success probabilities, the same number of shots each, whose
    average is the success probability of the game. Each test then keeps its error probability alpha provided
    c_up >= n * bound + 1, respectively c_low <= n * bound - 1 (PROOFS.md P11). valid_up and valid_low say whether
    that holds; it fails only for very few shots, when one win or one loss in the whole run would already decide.
    """
    from scipy.stats import binom

    n = int(n)
    c_up = int(binom.isf(alpha, n, bound)) + 1
    while c_up > 0 and binom.sf(c_up - 2, n, bound) <= alpha:
        c_up -= 1
    while c_up <= n and binom.sf(c_up - 1, n, bound) > alpha:
        c_up += 1
    c_low = int(binom.ppf(alpha, n, bound)) - 1
    while c_low < n and binom.cdf(c_low + 1, n, bound) <= alpha:
        c_low += 1
    while c_low >= 0 and binom.cdf(c_low, n, bound) > alpha:
        c_low -= 1
    return c_up, bool(c_up >= n * bound + 1), c_low, bool(c_low <= n * bound - 1)


def pooled_game_verdict(wins, n, bound, alpha=0.025):
    """'holds', 'fails' or 'inconclusive' for the claim that a game's success probability exceeds `bound`, from the
    wins pooled over circuits with equal numbers of shots. A count that would decide is not used when the validity
    condition of the pooled test fails; the verdict then says so."""
    c_up, valid_up, c_low, valid_low = pooled_test_thresholds(n, bound, alpha)
    if wins >= c_up:
        return "holds" if valid_up else "inconclusive (too few shots for the pooled test)"
    if wins <= c_low:
        return "fails" if valid_low else "inconclusive (too few shots for the pooled test)"
    return "inconclusive"


def elementary_threshold(n, bound, alpha=0.025):
    """The smallest integer c with n * bound < c <= n and n * D(c/n || bound) >= ln(1/alpha), where D is the binary
    relative entropy in nats; n + 1 when no such count exists.

    For ANY n independent trials whose success probabilities have a mean of at most `bound`, whatever the individual
    probabilities, P(wins >= c) <= alpha. The proof takes three lines and uses no cited theorem and no condition
    (PROOFS.md P11, remark). The price is a larger count than that of pooled_test_thresholds: about 2.72 standard
    deviations above n * bound at alpha = 2.5%, where the binomial test asks for 1.96.

    Only counts above n * bound are searched. Below n * bound the same inequality between the two numbers can hold
    although the tail probability is close to 1 (n = 100, bound = 1/2: c = 0 satisfies it, and P(wins >= 0) = 1), so
    the restriction is part of the definition (third review).

    With `bound` and `alpha` given as fractions.Fraction the condition is decided exactly, as a comparison of
    integers. With floating-point arguments it is decided in floating point with a margin of 1e-9 on the exponent.
    That errs on the safe side: when the condition holds with exact equality the function may return one count more
    than the smallest (2 instead of 1 for n = 1, bound = alpha = 0.025)."""
    import math
    from fractions import Fraction

    n = int(n)
    if isinstance(bound, Fraction) and isinstance(alpha, Fraction):
        p, q, r, s_ = bound.numerator, bound.denominator, alpha.numerator, alpha.denominator
        if not (0 < p < q and 0 < r < s_):
            raise ValueError("bound and alpha must lie strictly between 0 and 1")

        def enough(c):          # (c / (n bound))^c ((n - c) / (n (1 - bound)))^(n - c) >= 1 / alpha, in integers
            return r * (c * q) ** c * ((n - c) * q) ** (n - c) >= s_ * (n * p) ** c * (n * (q - p)) ** (n - c)

        low = (n * p) // q + 1
    else:
        need = math.log(1 / alpha) + 1e-9          # the margin covers rounding in the floating-point exponent

        def enough(c):
            a = c / n
            if c >= n:
                return n * math.log(1 / bound) >= need
            return n * (a * math.log(a / bound) + (1 - a) * math.log((1 - a) / (1 - bound))) >= need

        low = math.floor(n * bound) + 1

    # the exponent increases with c above n * bound
    if low > n or not enough(n):
        return n + 1
    high = n
    while low < high:
        mid = (low + high) // 2
        if enough(mid):
            high = mid
        else:
            low = mid + 1
    return low


def certified_entropy_upper(errors, n, m, d, alpha=0.025):
    """Upper confidence bound (level 1 - alpha) on H(A | B) from the number of shots outside the predicted sets.

    Valid for independent shots of one fixed circuit and a prediction rule fixed in advance. Summing the bounds of the
    note basis and the Fourier basis, each at alpha = 0.025, gives a 95% upper bound on the witness W (union bound).
    It never estimates an entropy from sparse counts, which is where the plug-in estimate fails.
    """
    return fano_bound(binomial_upper(errors, n, alpha), m, d)


def is_rectangle(M):
    """True iff the allowed set is a product A x B, i.e. neither voice's options depend on the other."""
    M = np.asarray(M) > 0
    rows = M.any(axis=1)
    cols = M.any(axis=0)
    return bool(M[np.ix_(rows, cols)].all())


def options(M, a):
    """Notes left to voice B once voice A has been measured as a."""
    return tuple(int(b) for b in np.flatnonzero(np.asarray(M)[a] > 0))


# ----------------------------------------------------------------------------- a second basis

def fourier_unitary(N):
    """F[k, a] = exp(-2 pi i k a / N) / sqrt(N): the quantum Fourier transform on Z_N (up to convention)."""
    k = np.arange(N)[:, None]
    a = np.arange(N)[None, :]
    return np.exp(-2j * np.pi * k * a / N) / np.sqrt(N)


def change_basis(psi, U_a, U_b):
    """Amplitudes after applying U_a to voice A and U_b to voice B."""
    return U_a @ np.asarray(psi) @ U_b.T


def fourier_distribution(psi):
    """Joint distribution of (k_A, k_B) when both voices are Fourier transformed and then measured."""
    na, nb = np.asarray(psi).shape
    return np.abs(change_basis(psi, fourier_unitary(na), fourier_unitary(nb))) ** 2


def schmidt_from_dft(C, N=12):
    """Proposition 4: the Schmidt probabilities of an interval rule, from the Fourier coefficients of C.

    lambda_k = |C^(k)|^2 / (N |C|),  k in Z_N  (returned in index order k = 0 .. N-1, not sorted).
    """
    C = pcset(C, N)
    return np.abs(dft(C, N)) ** 2 / (N * len(C))


def nonzero_frequency_fourier_entropy(C, N=12):
    """Entropy in bits of the Fourier power of C over the non-zero frequencies, |C^(j)|^2 / (k (N - k)) with k = |C|.

    This is the entropy of the Fourier coefficients of a pitch-class set studied in mathematical music theory
    (Amiot 2020; the normalisation with squared magnitudes and without the zero frequency is the one printed by
    Favali 2020). It is defined for 0 < k < N. The entanglement entropy of the rule state is an affine function of it
    at fixed size:  E(C) = h(k/N) + (1 - k/N) * (this number).  E2 checks the identity on all 4094 proper subsets of Z_12.
    """
    C = pcset(C, N)
    k = len(C)
    if not 0 < k < N:
        return float("nan")
    power = np.abs(dft(C, N)[1:]) ** 2
    return shannon(power / (k * (N - k)))


def renyi2_from_interval_function(C, N=12):
    """Corollary: S_2 = log2( N |C|^2 / sum_d IFUNC(d)^2 ): the Renyi-2 entanglement needs only the interval content.
    (sum_d IFUNC(d)^2 is the additive energy of C.)"""
    C = pcset(C, N)
    r = interval_function(C, N).astype(float)
    return float(np.log2(N * len(C) ** 2 / (r**2).sum()))


# ----------------------------------------------------------------------------- entanglement certificate

def entropic_witness(P_note, P_fourier):
    """Two-basis entanglement witness (Berta et al. 2010).

    W = H(note_A | note_B) + H(k_A | k_B). For any separable state W >= log2(d_A), because the note and
    Fourier bases of voice A are mutually unbiased. W < log2(d_A) therefore certifies entanglement, and
    log2(d_A) - W lower-bounds the coherent information -H(A|B).
    Returns (W, bound).
    """
    d_a = np.asarray(P_note).shape[0]
    return conditional_entropy(P_note) + conditional_entropy(P_fourier), float(np.log2(d_a))


def with_white_noise(P, v):
    """Outcome distribution of v |psi><psi| + (1 - v) I/d in any product basis: the ideal one mixed with uniform."""
    P = np.asarray(P, dtype=float)
    return v * P + (1 - v) / P.size


def witness_threshold(psi, tol=1e-9):
    """Visibility at which the two-basis witness W crosses its bound under white noise; W < bound needs more than this.

    Returns nan ("never") when W is not below the bound even without noise, as for a product state: white noise
    cannot create entanglement, and a margin of the order of rounding error is not a margin.
    """
    Pn, Pf = note_distribution(psi), fourier_distribution(psi)

    def margin(v):
        w, bound = entropic_witness(with_white_noise(Pn, v), with_white_noise(Pf, v))
        return bound - w

    if margin(1.0) <= tol:
        return float("nan")
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if margin(mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def summary(M):
    """One row of numbers for a rule: size, rank, entanglement, note-level dependence, and their gap."""
    psi = rule_state(M)
    P = note_distribution(psi)
    E = entanglement_entropy(psi)
    I = mutual_information(P)
    return {
        "allowed_pairs": int((np.asarray(M) > 0).sum()),
        "rectangle": is_rectangle(M),
        "schmidt_rank": schmidt_rank(psi),
        "matrix_rank": int(np.linalg.matrix_rank(M)),
        "E_ebits": E,
        "S2_ebits": renyi2_entropy(psi),
        "I_note_bits": I,
        "gap_bits": E - I,
    }


# ----------------------------------------------------------------------------- sharp bounds on rule entanglement

def interval_rule_entropy_bounds(N, k):
    """(lower, upper) bounds in ebits on the entanglement entropy of any interval rule C on Z_N with |C| = k.

    lower = log2(N / k), the note dependence I. Each Schmidt probability is at most k/N because |C^(j)| <= k, and an
    entropy is at least minus the log of its largest probability. Equality needs every non-zero probability to equal
    k/N, i.e. |C^(j)| in {0, k}, which holds exactly when C is a coset of a subgroup (pcsets.is_coset).

    upper = h(k/N) + (1 - k/N) log2(N - 1). The probability at j = 0 is always k/N; the entropy of the other N - 1 is
    largest when they are equal, i.e. |C^(j)| is constant for j != 0, which holds exactly when C is a cyclic
    difference set (pcsets.is_difference_set).
    """
    p0 = k / N
    lower = float(np.log2(N / k))
    upper = float(shannon([p0, 1 - p0]) + (1 - p0) * np.log2(N - 1)) if N > 1 else 0.0
    return lower, upper


def is_block_rule(M):
    """True when any two notes of voice A have either the same options or no option in common.

    Equivalently the relation is a union of complete blocks A_i x B_i in which the A_i are pairwise disjoint AND the
    B_i are pairwise disjoint. (Disjoint as sets of pairs is not enough: {a1} x {b1, b2} with {a2} x {b1} is not a block
    rule.) These are exactly the rules for which the measured note dependence I equals the entanglement E.
    """
    M = np.asarray(M) > 0
    rows = [frozenset(np.flatnonzero(r)) for r in M if r.any()]
    return all(a == b or not (a & b) for i, a in enumerate(rows) for b in rows[i + 1:])
