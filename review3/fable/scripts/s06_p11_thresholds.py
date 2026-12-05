"""s06. The remark after P11 (a threshold from the Chernoff bound) and the use of Hoeffding (1956), Theorem 4.

Recomputes the thresholds of the four games, the two-shot example, and tests the statements exhaustively on small
cases in exact rational arithmetic. Third review; nothing is imported from the package under review.
Run:  python -I s06_p11_thresholds.py
"""
import itertools
import math
import pathlib
import sys
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mpmath as mp
import numpy as np

FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def section(t):
    print("\n== " + t + " ==")


mp.mp.dps = 60
ALPHA = mp.mpf(25) / 1000


def to_mp(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, F) else mp.mpf(x)


def binom_upper_tail(n, p, c):
    """P(Bin(n, p) >= c) to about 60 digits: one term from log-gamma, then the ratio recurrence, summed on the side of
    c that does not contain the bulk of the distribution (so that no small term is lost)."""
    if c <= 0:
        return mp.mpf(1)
    if c > n:
        return mp.mpf(0)
    p = to_mp(p)

    def term_at(k):
        return mp.e ** (mp.loggamma(n + 1) - mp.loggamma(k + 1) - mp.loggamma(n - k + 1) + k * mp.log(p) + (n - k) * mp.log(1 - p))

    if c > n * p:                                   # upper side: sum k = c, c + 1, ...
        term, total, k = term_at(c), mp.mpf(0), c
        while k <= n and term > mp.mpf(10) ** -90:
            total += term
            term *= mp.mpf(n - k) / (k + 1) * p / (1 - p)
            k += 1
        return total
    term, total, k = term_at(c - 1), mp.mpf(0), c - 1   # lower side: 1 - P(Bin <= c - 1)
    while k >= 0 and term > mp.mpf(10) ** -90:
        total += term
        term *= mp.mpf(k) / (n - k + 1) * (1 - p) / p
        k -= 1
    return 1 - total


def c_up(n, p, alpha=ALPHA):
    """smallest c with P(Bin(n, p) >= c) <= alpha (bisection: the tail decreases in c)"""
    lo, hi = 0, n + 1
    while lo < hi:
        mid = (lo + hi) // 2
        if binom_upper_tail(n, p, mid) <= to_mp(alpha):
            hi = mid
        else:
            lo = mid + 1
    return lo


def kl_exponent(n, c, p):
    p = to_mp(p)
    if c >= n:
        return n * mp.log(1 / p)
    a = mp.mpf(c) / n
    return n * (a * mp.log(a / p) + (1 - a) * mp.log((1 - a) / (1 - p)))


def c_el(n, p, alpha=ALPHA):
    """smallest count c above n p with n D(c/n || p) >= ln(1/alpha); n + 1 if none"""
    pf = F(p) if not isinstance(p, F) else p
    lo = math.floor(n * pf) + 1
    need = mp.log(1 / to_mp(alpha))
    if lo > n or kl_exponent(n, n, p) < need:
        return n + 1
    hi = n
    while lo < hi:
        mid = (lo + hi) // 2
        if kl_exponent(n, mid, p) >= need:
            hi = mid
        else:
            lo = mid + 1
    return lo


# ------------------------------------------------------------------------------------------------------------
section("1. The thresholds of the four games at 4096 shots per circuit, alpha = 2.5%")
games = [("CHSH", 4, F(3, 4), 12397, 12438), ("magic square", 9, F(8, 9), 32887, 32931),
         ("generic diatonic game", 28, F(23, 28), 94463, 94560), ("exact C major", 27, F(23, 27), 94440, 94529)]
for name, circuits, beta, printed_up, printed_el in games:
    n = 4096 * circuits
    cu, ce = c_up(n, beta), c_el(n, beta)
    sd = math.sqrt(n * float(beta) * (1 - float(beta)))
    cond = cu >= n * beta + 1
    margin = float(kl_exponent(n, ce, beta) - mp.log(40)), float(kl_exponent(n, ce - 1, beta) - mp.log(40))
    print(f"  {name:22s} n = {n:6d}, n beta = {n * beta}: c_up = {cu} ({(cu - n * float(beta)) / sd:.2f} sd; tail there {float(binom_upper_tail(n, beta, cu)):.5f}, one below {float(binom_upper_tail(n, beta, cu - 1)):.5f}); "
          f"condition c_up >= n beta + 1: {cond}; c_el = {ce} ({(ce - n * float(beta)) / sd:.2f} sd; exponent minus ln 40 there {margin[0]:+.4f}, one below {margin[1]:+.4f})")
    check((cu, ce) == (printed_up, printed_el) and cond, f"{name}: c_up = {printed_up} and c_el = {printed_el} as printed in PROOFS.md; the condition of P11 holds")
print(f"  sqrt(2 ln 40) = {math.sqrt(2 * math.log(40)):.4f} standard deviations (normal approximation of the Chernoff threshold); 1.96 for the binomial test")

# ------------------------------------------------------------------------------------------------------------
section("2. The two-shot example: success probabilities 0.0251 and 0, beta = 0.01255")
q = [F(251, 10000), F(0)]
beta = sum(q) / 2
cu, ce = c_up(2, beta), c_el(2, beta)
p_ge1 = 1 - (1 - q[0]) * (1 - q[1])
p_ge2 = q[0] * q[1]
print(f"  c_up = {cu} (binomial tail at 1: {float(binom_upper_tail(2, beta, 1)):.6f}); n beta + 1 = {float(2 * beta + 1)}; P(K >= c_up) = {float(p_ge1)} > 0.025: the test fails there, and its condition is not met")
print(f"  c_el = {ce}; P(K >= c_el) = {float(p_ge2)}")
check(cu == 1 and cu < 2 * beta + 1 and p_ge1 > F(25, 1000), "c_up = 1 < n beta + 1 and P(K >= 1) = 0.0251 > alpha, as PROOFS.md says")
check(ce == 2 and p_ge2 == 0, "c_el = 2, and two wins have probability zero")

# ------------------------------------------------------------------------------------------------------------
section("3. The statements on small cases, in exact rational arithmetic")


def pmf(qs):
    dist = [F(1)]
    for qi in qs:
        new = [F(0)] * (len(dist) + 1)
        for k, v in enumerate(dist):
            new[k] += v * (1 - qi)
            new[k + 1] += v * qi
        dist = new
    return dist


def binom_pmf(n, p):
    return [F(math.comb(n, k)) * p ** k * (1 - p) ** (n - k) for k in range(n + 1)]


def configurations(n, mean, rng, extra=6):
    """Success probabilities with the given mean: Hoeffding's extremal shapes (r zeros, s ones, the rest equal) and random ones."""
    out = []
    for r in range(n + 1):
        for s in range(n + 1 - r):
            rest = n - r - s
            if rest == 0:
                if F(s) == mean * n:
                    out.append([F(0)] * r + [F(1)] * s)
                continue
            a = (mean * n - s) / rest
            if 0 <= a <= 1:
                out.append([F(0)] * r + [F(1)] * s + [a] * rest)
    for _ in range(extra):
        raw = [F(int(rng.integers(0, 1000)), 1000) for _ in range(n)]
        tot = sum(raw)
        if tot == 0:
            continue
        sc = mean * n / tot
        cand = [x * sc for x in raw]
        if all(0 <= x <= 1 for x in cand):
            out.append(cand)
    return out


rng = np.random.default_rng(20261204)
alphas = [F(25, 1000), F(5, 100), F(1, 10), F(1, 4)]
viol_el = viol_p11 = applied_p11 = cond_fail_viol = 0
h26 = h24 = h_between_lo = h_between_hi = 0
tested = 0
for n in range(1, 11):
    for beta in [F(251, 20000), F(1, 50), F(1, 10), F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(3, 4), F(9, 10), F(23, 28)]:   # 251/20000: the reviewers' example
        bp = binom_pmf(n, beta)
        btail = [sum(bp[c:]) for c in range(n + 2)]            # P(Bin >= c)
        bcdf = [sum(bp[:c + 1]) for c in range(n + 1)]
        cfgs = configurations(n, beta, rng)
        # also configurations with a smaller mean (the claims are for 'at most beta')
        lower = configurations(n, beta * F(3, 4), rng, extra=2) + configurations(n, beta / 2, rng, extra=2)
        for qs in cfgs + lower:
            tested += 1
            d = pmf(qs)
            tail = [sum(d[c:]) for c in range(n + 2)]
            exact_mean = sum(qs) / n == beta
            for alpha in alphas:
                cu = next(c for c in range(n + 2) if btail[c] <= alpha)
                ce = c_el(n, beta, alpha)
                if ce <= n and tail[ce] > alpha:
                    viol_el += 1
                if cu >= n * beta + 1:
                    applied_p11 += 1
                    if cu <= n and tail[cu] > alpha:
                        viol_p11 += 1
                elif cu <= n and tail[cu] > alpha:
                    cond_fail_viol += 1
            if exact_mean:
                cdf = [sum(d[:c + 1]) for c in range(n + 1)]
                for c in range(n + 1):
                    if c >= n * beta:
                        h26 += cdf[c] < bcdf[c]                      # (26): P(S <= c) >= binomial
                    elif c <= n * beta - 1:
                        h24 += cdf[c] > bcdf[c]                      # (24): P(S <= c) <= binomial
                    else:
                        h_between_lo += cdf[c] < bcdf[c]
                        h_between_hi += cdf[c] > bcdf[c]
print(f"  {tested} vectors of success probabilities (n = 1..10; extremal shapes and random ones; mean beta, 3 beta/4 or beta/2), four levels alpha")
check(viol_el == 0, "remark after P11: P(K >= c_el) <= alpha in every case, with no condition")
check(viol_p11 == 0 and applied_p11 > 0, f"P11: P(K >= c_up) <= alpha whenever c_up >= n beta + 1 ({applied_p11} cases)")
print(f"  cases in which the condition of P11 fails AND the binomial threshold is exceeded with probability above alpha: {cond_fail_viol} (so the condition is needed)")
check(cond_fail_viol > 0, "the condition of P11 is needed: violations exist when it fails")
check(h26 == 0 and h24 == 0, "Hoeffding's Theorem 4 as PROOFS.md uses it: with mean number of successes n p, P(S <= c) >= binomial for c >= n p, and <= binomial for c <= n p - 1")
print(f"  for n p - 1 < c < n p neither inequality holds in general: P(S <= c) below the binomial value in {h_between_lo} cases, above it in {h_between_hi}")
check(h_between_lo > 0 and h_between_hi > 0, "between n p - 1 and n p the binomial value is neither a lower nor an upper bound (the gap that P11's condition avoids)")

print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
