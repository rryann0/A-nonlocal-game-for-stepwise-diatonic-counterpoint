"""Checks of the finite-sample statistics behind every verdict of hardware/analyze_run.py.

Added after the independent review of December 2026, which showed that the earlier procedure (a bias-corrected entropy
estimate with a bootstrap interval) certified a product state. The verdicts now rest on exact binomial confidence
limits; these tests check the two inequalities they use and their error rates on states that sit exactly on the bound.
The second review (review2/) found that the pooled limit for games was claimed without the condition it needs, that
unequal shot counts fell back to a bootstrap, and that a run with no accepted shot crashed; the tests for those
three points are below.
"""

import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "hardware"))

from qharmony import states as st
from qharmony import suite

RNG = np.random.default_rng(2026)


def test_set_membership_bound_is_above_the_conditional_entropy_and_tight_for_rule_states():
    for _ in range(400):
        d = int(RNG.integers(2, 9))
        m = int(RNG.integers(1, d + 1))
        P = RNG.random((d, d)) ** 3
        P /= P.sum()
        inside = 0.0
        for b in range(d):                                  # an arbitrary set of m predicted outcomes of A for each outcome of B
            inside += P[RNG.choice(d, size=m, replace=False), b].sum()
        assert st.conditional_entropy(P) <= st.fano_bound(1 - inside, m, d) + 1e-12
    # without noise the bound equals the entropy in both bases of every interval rule: log2 |C| and 0
    for N, C in ((4, (1, 3)), (8, (0, 2, 5)), (12, (0, 3, 4, 7, 8, 9))):
        psi = st.rule_state(st.interval_rule(C, N))
        Pn, Pf = st.note_distribution(psi), st.fourier_distribution(psi)
        assert abs(st.conditional_entropy(Pn) - st.fano_bound(0.0, len(C), N)) < 1e-12
        assert abs(st.conditional_entropy(Pf) - st.fano_bound(0.0, 1, N)) < 1e-9
    # the bound is non-decreasing in the error probability, which is what lets a confidence limit on e be used
    for m, d in ((1, 4), (2, 4), (3, 8), (6, 12)):
        values = [st.fano_bound(e, m, d) for e in np.linspace(0, 1, 201)]
        assert all(b >= a - 1e-12 for a, b in zip(values, values[1:]))
        assert abs(values[-1] - np.log2(d)) < 1e-12


def test_binomial_limits_cover_at_the_stated_level():
    for n, p in ((50, 0.03), (400, 0.5), (4096, 0.0), (4096, 0.92)):
        k = RNG.binomial(n, p, size=4000)
        upper = np.array([st.binomial_upper(int(x), n) for x in k])
        lower = np.array([st.binomial_lower(int(x), n) for x in k])
        assert (upper < p).mean() <= 0.025 + 0.008          # 0.008: three standard errors of the simulated rate
        assert (lower > p).mean() <= 0.025 + 0.008
        assert np.all(lower <= upper)
    assert st.binomial_upper(0, 4096) < 1e-3 and st.binomial_upper(10, 10) == 1.0 and st.binomial_lower(0, 10) == 0.0


def test_certificate_error_rate_on_a_product_state_that_sits_exactly_on_the_bound():
    """Voice A on one note, voice B on the note a major third above (Z_4: one step), rule 'parallel thirds'.

    Note basis: the rule's prediction is always right, H(A|B) = 0. Fourier basis: the two outcomes are independent and
    uniform, H(A|B) = log2 4. So W = 2 exactly, the smallest value a product state can have, and the certificate
    (upper bound on W below 2) must fire in at most 5% of experiments.
    """
    d, shots, trials = 4, 4096, 3000
    fourier_errors = RNG.binomial(shots, 1 - 1 / d, size=trials)
    fired = 0
    for e in fourier_errors:
        upper = st.certified_entropy_upper(0, shots, 1, d) + st.certified_entropy_upper(int(e), shots, 1, d)
        fired += upper < np.log2(d)
    assert fired / trials <= 0.05
    # and the review's state: A on one note, B diagonal in the Fourier basis. Both bounds stay at log2 12.
    d, m = 12, 6
    for _ in range(350):
        note_errors = RNG.binomial(shots, 1 - m / d)        # B's note is uniform; A's note fits the rule iff B's is one of 6
        fourier_errors = RNG.binomial(shots, 1 - 1 / d)     # A's Fourier outcome is uniform and independent of B's
        upper = st.certified_entropy_upper(int(note_errors), shots, m, d) + st.certified_entropy_upper(int(fourier_errors), shots, 1, d)
        assert upper >= np.log2(d)


def _wins_distribution(rates, shots):
    """Exact distribution of the total number of wins: `shots` independent shots for each success probability."""
    dist = np.ones(1)
    for p in rates:
        dist = np.convolve(dist, np.array([st_binomial_pmf(shots, k, p) for k in range(shots + 1)]))
    return dist


def test_pooled_test_keeps_its_level_when_circuits_have_different_success_rates():
    """P11. The games pool the wins of circuits with different success probabilities. Exact check, by convolution:
    a way of playing whose average success probability is at the bound, or below it, reaches the upper threshold
    with probability at most 2.5%, and one at or above the bound falls to the lower threshold with at most 2.5%."""
    shots = 40
    for rates in ([23 / 28] * 28,
                  [1.0] * 23 + [0.0] * 5,
                  [1.0] * 14 + [0.5] * 6 + [0.9] * 8,
                  [1.0, 1.0, 0.5, 0.75] * 7,
                  list(np.linspace(0.55, 0.99, 28)),
                  [0.99] * 27 + [0.02]):
        dist = _wins_distribution(rates, shots)
        n = shots * len(rates)
        mean = float(np.mean(rates))
        for bound in (mean, min(mean + 0.03, 0.999)):        # at the bound, and a way of playing below the bound
            c_up, valid_up, _, _ = st.pooled_test_thresholds(n, bound)
            assert valid_up and dist[c_up:].sum() <= 0.025 + 1e-12, (rates[:3], bound)
        for bound in (mean, max(mean - 0.03, 0.001)):
            _, _, c_low, valid_low = st.pooled_test_thresholds(n, bound)
            assert valid_low and dist[: c_low + 1].sum() <= 0.025 + 1e-12, (rates[:3], bound)


def test_the_condition_of_the_pooled_test_is_needed_and_is_checked():
    """The counterexample of the second review: two questions, one shot each, success probabilities 0.0251 and 0.
    The unconditional one-sided Clopper-Pearson limit is wrong there with probability 2.51%, above 2.5%. The pooled
    test reports that its condition fails and gives no verdict."""
    rates, mean = [0.0251, 0.0], 0.01255
    dist = _wins_distribution(rates, 1)
    assert st.binomial_lower(1, 2) > mean and abs(st.binomial_lower(1, 2) - (1 - np.sqrt(0.975))) < 1e-12
    assert dist[1:].sum() > 0.025                            # the old claim fails
    c_up, valid_up, _, _ = st.pooled_test_thresholds(2, mean)
    assert c_up == 1 and not valid_up
    assert st.pooled_game_verdict(1, 2, mean).startswith("inconclusive (too few shots")
    assert st.pooled_game_verdict(0, 2, mean) == "inconclusive"


def test_thresholds_of_the_games_at_4096_shots_per_circuit():
    """The condition of P11 holds by a wide margin for every game of the suite, and the thresholds are the smallest
    counts that a game at the classical bound reaches with probability at most 2.5% (values also found by the review)."""
    from scipy.stats import binom

    for questions, bound, expected in ((4, 3 / 4, 12397), (9, 8 / 9, 32887), (28, 23 / 28, 94463), (27, 23 / 27, 94440)):
        n = 4096 * questions
        c_up, valid_up, c_low, valid_low = st.pooled_test_thresholds(n, bound)
        assert c_up == expected and valid_up and valid_low
        assert binom.sf(c_up - 1, n, bound) <= 0.025 < binom.sf(c_up - 2, n, bound)
        assert binom.cdf(c_low, n, bound) <= 0.025 < binom.cdf(c_low + 1, n, bound)
        assert c_up - n * bound > 100 and n * bound - c_low > 100
        assert st.pooled_game_verdict(c_up, n, bound) == "holds" and st.pooled_game_verdict(c_up - 1, n, bound) == "inconclusive"
        assert st.pooled_game_verdict(c_low, n, bound) == "fails"


def test_a_threshold_that_needs_no_cited_theorem_and_no_condition():
    """Remark after P11. The smallest count c with n D(c/n || bound) >= ln(1/alpha) is reached with probability at
    most alpha by ANY independent trials whose mean success probability is at most the bound; the proof is the
    exponential Markov inequality and the inequality of arithmetic and geometric means, and it has no condition.
    Checked here by exact convolution on unequal success rates, on the two-shot counterexample to the unconditional
    binomial limit, and against the definition; and the values for the four games are the ones printed in PROOFS.md."""
    import math

    def exponent(c, n, bound):
        a = c / n
        return n * math.log(1 / bound) if c == n else n * (a * math.log(a / bound) + (1 - a) * math.log((1 - a) / (1 - bound)))

    # the definition, and the four games at 4096 shots per circuit: always stricter than the binomial threshold
    for questions, bound, expected in ((4, 3 / 4, 12438), (9, 8 / 9, 32931), (28, 23 / 28, 94560), (27, 23 / 27, 94529)):
        n = 4096 * questions
        c = st.elementary_threshold(n, bound)
        assert c == expected
        assert exponent(c, n, bound) >= math.log(40) > exponent(c - 1, n, bound)
        assert c > st.pooled_test_thresholds(n, bound)[0]
        assert 2.69 < (c - n * bound) / math.sqrt(n * bound * (1 - bound)) < 2.73
    # exact check with unequal success rates: at the bound, and below it
    shots = 40
    rng = np.random.default_rng(11)                          # its own generator: the other tests' draws stay as they were
    for rates in ([23 / 28] * 28, [1.0] * 23 + [0.0] * 5, [1.0] * 14 + [0.5] * 6 + [0.9] * 8, [1.0, 1.0, 0.5, 0.75] * 7,
                  list(rng.uniform(0.5, 1.0, size=20)), list(rng.uniform(0.0, 0.2, size=12)), [0.999] * 3 + [0.0] * 9):
        dist = _wins_distribution(rates, shots)
        n, mean = shots * len(rates), float(np.mean(rates))
        for bound in (mean, min(mean + 0.03, 0.999)):
            c = st.elementary_threshold(n, bound)
            assert dist[c:].sum() <= 0.025 + 1e-12, (rates[:3], bound)
    # no condition is needed: the two-shot example that defeats the unconditional binomial limit
    assert st.elementary_threshold(2, 0.01255) == 2 and _wins_distribution([0.0251, 0.0], 1)[2:].sum() == 0.0
    # too few shots for any count to decide
    assert st.elementary_threshold(5, 0.5) == 6 and st.elementary_threshold(6, 0.5) == 6


def test_circuits_with_unequal_shot_counts_get_no_verdict(tmp_path):
    """Second review: with 1, 1, 1 and 2 shots a classical CHSH strategy wins every shot with probability (3/4)^5 = 24%,
    and the earlier fallback (a bootstrap interval) then said that the claim holds. Now there is no verdict."""
    import analyze_run

    items = {it.name: it for it in suite.build_suite()}
    names = [n for n, it in items.items() if it.group == "chsh"]
    counts = {}
    for n, shots in zip(names, (1, 1, 1, 2)):
        p = np.asarray(suite.ideal_distribution(items[n]), dtype=float)
        c = np.zeros(len(p), dtype=int)
        c[int(np.argmax(p))] = shots                         # every shot on the likeliest outcome, which wins
        counts[n] = c.tolist()
    path = tmp_path / "unequal.json"
    path.write_text(json.dumps({"backend": "test", "shots": 1, "counts": counts, "cost": {}, "calibration": {}, "simulated_snapshot": True}))
    claims = analyze_run.analyze(path, B=20, quiet=True)["claims"]
    games = claims[claims.kind == "game"]
    assert len(games) and (games.verdict == "no verdict (circuits with unequal shot counts)").all()
    assert games.ci_low.isna().all() and not (claims.verdict == "holds").any()


def test_a_run_with_no_accepted_shot_certifies_nothing_and_does_not_crash():
    """Second review: one 12-tone shot outside the twelve encoded pitch classes used to divide by zero."""
    item = next(it for it in suite.build_suite() if it.group == "tet12" and it.meta["basis"] == "note")
    dist = np.zeros(len(suite.ideal_distribution(item)))
    dist[-1] = 1.0                                           # both registers outside the code
    out = suite.score(item, dist, shots=1)
    assert out["kept"] == 0 and abs(out["H_upper"] - np.log2(12)) < 1e-12 and abs(out["H_fano"] - np.log2(12)) < 1e-12


def st_binomial_pmf(n, k, p):
    from math import comb
    return comb(n, k) * p**k * (1 - p) ** (n - k)


def test_witness_threshold_is_never_for_a_state_that_is_not_entangled():
    psi = st.rule_state(st.interval_rule(tuple(range(12)), 12))        # no constraint: a product state, W = log2 12 exactly
    assert np.isnan(st.witness_threshold(psi))
    v = st.witness_threshold(st.rule_state(st.interval_rule((0, 3, 4, 7, 8, 9), 12)))
    assert 0 < v < 1
    w, bound = st.entropic_witness(st.with_white_noise(st.note_distribution(st.rule_state(st.interval_rule((7,), 12))), 1.0),
                                   st.fourier_distribution(st.rule_state(st.interval_rule((7,), 12))))
    assert w < 1e-9 and abs(bound - np.log2(12)) < 1e-12


def _fake_record(tmp_path, names, shots=4096, seed=5, noise=0.0):
    items = {it.name: it for it in suite.build_suite()}
    rng = np.random.default_rng(seed)
    counts = {}
    for n in names:
        p = np.asarray(suite.ideal_distribution(items[n]), dtype=float)
        p = (1 - noise) * p + noise / len(p)
        counts[n] = rng.multinomial(shots, p / p.sum()).tolist()
    path = tmp_path / "run.json"
    path.write_text(json.dumps({"backend": "test", "shots": shots, "counts": counts, "cost": {}, "calibration": {}, "simulated_snapshot": True}))
    return path


def test_verdicts_on_sampled_ideal_circuits_and_on_a_decohered_control(tmp_path):
    import analyze_run

    items = suite.build_suite()
    names = [it.name for it in items if it.group in ("z4", "chsh", "step")]
    res = analyze_run.analyze(_fake_record(tmp_path, names), B=20, quiet=True)
    claims = res["claims"].set_index("quantity")
    for q, row in claims.iterrows():
        if row.kind == "game":
            assert row.verdict == "holds", q
            assert row.ci_low <= row.measured <= row.ci_high
        elif "decohered" in q:
            assert row.verdict == "control ok", q           # a separable state is never certified
        else:
            assert row.verdict == "certified", q
    # with heavy white noise nothing is claimed: games are not said to hold, witnesses are not certified
    noisy = analyze_run.analyze(_fake_record(tmp_path, names, noise=0.6), B=20, quiet=True)["claims"]
    assert not (noisy.verdict == "holds").any() and not (noisy.verdict == "certified").any()
