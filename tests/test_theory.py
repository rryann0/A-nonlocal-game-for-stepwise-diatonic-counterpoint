"""Checks of the theory layer (numpy only). Each test is one claim of the paper, verified exactly or exhaustively."""

import itertools
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from qharmony import counterpoint as cp
from qharmony import games
from qharmony import pcsets as pc
from qharmony import states as st

RNG = np.random.default_rng(12345)


# ------------------------------------------------------------------ Propositions 1-3: rules and entanglement

def test_soundness_support_is_the_rule():
    """Prop. 1: the note-basis distribution of a rule state is uniform on the allowed pairs and zero elsewhere."""
    for _ in range(200):
        M = (RNG.random((RNG.integers(2, 9), RNG.integers(2, 9))) < 0.4).astype(float)
        if M.sum() == 0:
            continue
        P = st.note_distribution(st.rule_state(M))
        assert np.allclose(P[M == 0], 0)
        assert np.allclose(P[M == 1], 1 / M.sum())


def test_schmidt_rank_is_matrix_rank_and_rectangles_are_exactly_the_product_states():
    """Prop. 2: Schmidt rank = rank of the relation matrix; E = 0 iff the rule is a rectangle A x B."""
    for trial in range(400):
        m, n = RNG.integers(2, 8, size=2)
        if trial % 4 == 0:  # plant a rectangle
            M = np.outer(RNG.random(m) < 0.6, RNG.random(n) < 0.6).astype(float)
        else:
            M = (RNG.random((m, n)) < 0.5).astype(float)
        if M.sum() == 0:
            continue
        psi = st.rule_state(M)
        assert st.schmidt_rank(psi) == np.linalg.matrix_rank(M)
        assert st.is_rectangle(M) == (st.entanglement_entropy(psi) < 1e-9)


def test_measured_dependence_never_exceeds_entanglement():
    """Prop. 3 (Holevo): the mutual information of the measured notes is at most the entanglement entropy."""
    for _ in range(400):
        M = (RNG.random((RNG.integers(2, 10), RNG.integers(2, 10))) < 0.5).astype(float)
        if M.sum() == 0:
            continue
        psi = st.rule_state(M)
        assert st.mutual_information(st.note_distribution(psi)) <= st.entanglement_entropy(psi) + 1e-9


def test_block_rules_saturate_the_bound():
    """Equality case: for a disjoint union of rectangles the note basis is a Schmidt basis, so I = E."""
    M = np.zeros((7, 9))
    M[0:2, 0:3] = 1
    M[2:5, 3:4] = 1
    M[5:7, 4:9] = 1
    psi = st.rule_state(M)
    assert abs(st.mutual_information(st.note_distribution(psi)) - st.entanglement_entropy(psi)) < 1e-9


# ------------------------------------------------------------------ Proposition 4: the Fourier link

def test_schmidt_spectrum_is_the_dft_power_spectrum_for_every_interval_set():
    """Prop. 4, exhaustively in 12-TET (4095 sets) and in 7-, 8- and 16-tone universes (sampled)."""
    for C in pc.all_pcsets(12):
        svd = np.sort(st.schmidt(st.rule_state(st.interval_rule(C, 12))))
        fourier = np.sort(st.schmidt_from_dft(C, 12))
        assert np.allclose(svd, fourier, atol=1e-10)
    for N in (7, 8, 16):
        for _ in range(300):
            C = tuple(np.flatnonzero(RNG.random(N) < 0.5))
            if not C:
                continue
            svd = np.sort(st.schmidt(st.rule_state(st.interval_rule(C, N))))
            assert np.allclose(svd, np.sort(st.schmidt_from_dft(C, N)), atol=1e-10)


def test_reduced_state_is_the_interval_function():
    """The reduced density matrix of one voice is circulant with entries IFUNC(C, C)(a - a') / (N |C|)."""
    for C in [(0, 3, 4, 7, 8, 9), (0, 1, 4, 6), (0, 7), (2, 5, 11)]:
        rho = st.reduced_state(st.rule_state(st.interval_rule(C, 12)))
        r = pc.interval_function(C, 12)
        expect = np.array([[r[(a - b) % 12] for b in range(12)] for a in range(12)]) / (12 * len(C))
        assert np.allclose(rho, expect)


def test_renyi2_needs_only_the_interval_content():
    for C in pc.all_pcsets(12, sizes=(2, 3, 4, 6)):
        psi = st.rule_state(st.interval_rule(C, 12))
        assert abs(st.renyi2_entropy(psi) - st.renyi2_from_interval_function(C, 12)) < 1e-10


def test_entropy_bounds_are_sharp_and_their_equality_cases_are_cosets_and_difference_sets():
    N = 12
    n_coset = n_diff = 0
    for C in pc.all_pcsets(N):
        E = st.shannon(st.schmidt_from_dft(C, N))
        lo, hi = st.interval_rule_entropy_bounds(N, len(C))
        I = st.mutual_information(st.note_distribution(st.rule_state(st.interval_rule(C, N))))
        assert abs(I - lo) < 1e-9                                  # the note dependence is log2(N / |C|) for every interval rule
        assert lo - 1e-9 <= E <= hi + 1e-9
        assert (abs(E - lo) < 1e-9) == pc.is_coset(C, N) == st.is_block_rule(st.interval_rule(C, N))
        assert (abs(E - hi) < 1e-9) == pc.is_difference_set(C, N)
        n_coset += pc.is_coset(C, N)
        n_diff += pc.is_difference_set(C, N)
        r2 = np.log2(N * len(C) ** 2 / pc.additive_energy(C, N))
        assert abs(st.renyi2_from_interval_function(C, N) - r2) < 1e-9 and r2 <= E + 1e-9
    assert n_coset == 28          # sum over the divisors k of 12 of 12/k cosets: 12 + 6 + 4 + 3 + 2 + 1
    assert n_diff == 25           # only the trivial ones in Z_12: 12 single notes, 12 sets of eleven notes, the full chromatic
    for N, C in ((7, (1, 2, 4)), (13, (0, 1, 3, 9)), (21, (3, 6, 7, 12, 14)), (31, (1, 5, 11, 24, 25, 27)), (11, (1, 3, 4, 5, 9))):
        assert pc.is_difference_set(C, N)
        assert abs(st.shannon(st.schmidt_from_dft(C, N)) - st.interval_rule_entropy_bounds(N, len(C))[1]) < 1e-9
        assert abs(st.entanglement_entropy(st.rule_state(st.interval_rule(C, N))) - st.interval_rule_entropy_bounds(N, len(C))[1]) < 1e-9


def test_nothing_is_hidden_from_the_note_basis_exactly_for_block_rules():
    """I = E exactly when the relation is a disjoint union of rectangles: every 3 x 3 relation and 3000 random 4 x 5 ones."""
    mats = [np.array(bits, dtype=float).reshape(3, 3) for bits in itertools.product((0, 1), repeat=9)]
    mats += [(RNG.random((4, 5)) < RNG.uniform(0.2, 0.8)).astype(float) for _ in range(3000)]
    blocks = 0
    for M in mats:
        if M.sum() == 0:
            continue
        psi = st.rule_state(M)
        gap = st.entanglement_entropy(psi) - st.mutual_information(st.note_distribution(psi))
        assert gap > -1e-9
        assert (gap < 1e-9) == st.is_block_rule(M)
        blocks += st.is_block_rule(M)
    assert blocks > 50


def test_fourier_outcomes_are_perfectly_anticorrelated_and_follow_the_spectrum():
    for C in [(0, 3, 4, 7, 8, 9), (0, 1, 4, 6), (0, 6), (5,)]:
        Pf = st.fourier_distribution(st.rule_state(st.interval_rule(C, 12)))
        lam = st.schmidt_from_dft(C, 12)
        for k in range(12):
            assert abs(Pf[k, (-k) % 12] - lam[k]) < 1e-12
        assert abs(Pf.sum() - sum(Pf[k, (-k) % 12] for k in range(12))) < 1e-12


def test_z_related_sets_are_equally_entangled_and_there_are_23_pairs():
    classes = pc.set_classes(12, inversion=True)
    by_vector = {}
    for rep in classes:
        by_vector.setdefault((len(rep), pc.interval_class_vector(rep, 12)), []).append(rep)
    pairs = 0
    for members in by_vector.values():
        pairs += len(members) * (len(members) - 1) // 2
        spectra = [np.sort(st.schmidt_from_dft(m, 12)) for m in members]
        assert all(np.allclose(spectra[0], s) for s in spectra)
    assert len(classes) == 223 and pairs == 23


def test_hexachord_theorem_a_rule_and_its_negation_are_equally_entangled():
    for C in pc.all_pcsets(12, sizes=(6,)):
        comp = tuple(sorted(set(range(12)) - set(C)))
        e1 = st.shannon(st.schmidt_from_dft(C, 12))
        e2 = st.shannon(st.schmidt_from_dft(comp, 12))
        assert abs(e1 - e2) < 1e-10


def test_limited_transposition_shows_up_as_missing_fourier_components():
    """If C + h = C then lambda_k = 0 unless k h = 0 mod N (Fourier sampling reveals the symmetry)."""
    for C in pc.all_pcsets(12):
        stab = pc.stabilizer(C, 12)
        lam = st.schmidt_from_dft(C, 12)
        for k in range(12):
            if any((k * h) % 12 for h in stab):
                assert lam[k] < 1e-12


# ------------------------------------------------------------------ the entanglement witness is sound

def test_witness_never_fires_on_separable_states():
    """W >= log2 d for classically correlated notes and for random separable states (d = 4, 2000 states)."""
    F = st.fourier_unitary(4)
    for _ in range(2000):
        k = RNG.integers(1, 6)
        p = RNG.dirichlet(np.ones(k))
        Pn, Pf = np.zeros((4, 4)), np.zeros((4, 4))
        for w in p:
            a = RNG.normal(size=4) + 1j * RNG.normal(size=4)
            b = RNG.normal(size=4) + 1j * RNG.normal(size=4)
            a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
            Pn += w * np.outer(np.abs(a) ** 2, np.abs(b) ** 2)
            Pf += w * np.outer(np.abs(F @ a) ** 2, np.abs(F @ b) ** 2)
        W, bound = st.entropic_witness(Pn, Pf)
        assert W >= bound - 1e-9
    # the classical mixture with exactly the note statistics of a rule state
    psi = st.rule_state(st.interval_rule((0, 3, 4, 7, 8, 9), 12))
    Pn = st.note_distribution(psi)
    W, bound = st.entropic_witness(Pn, np.full((12, 12), 1 / 144))
    assert W >= bound


def test_witness_fires_on_every_constrained_interval_rule():
    for C in pc.all_pcsets(12):
        if len(C) == 12:
            continue
        psi = st.rule_state(st.interval_rule(C, 12))
        W, bound = st.entropic_witness(st.note_distribution(psi), st.fourier_distribution(psi))
        assert abs(W - np.log2(len(C))) < 1e-9 and W < bound


# ------------------------------------------------------------------ counterpoint

FS = cp.FirstSpecies(cp.diatonic(60, 72), cp.diatonic(60, 72))


def test_counts_agree_with_brute_force_over_all_note_strings():
    """Independent check: enumerate every note string and count those the stand-alone checker accepts."""
    notes = cp.diatonic(60, 72)
    for L in (1, 2, 3):
        brute = 0
        for lo in itertools.product(notes, repeat=L):
            for up in itertools.product(notes, repeat=L):
                brute += not cp.violations(lo, up)
        assert brute == FS.count(L)


def test_support_of_the_counterpoint_state_is_rule_abiding():
    psi = FS.amplitudes(2)
    notes = cp.diatonic(60, 72)
    idx = np.argwhere(psi > 0)
    assert len(idx) == FS.count(2)
    for l1, u1, l2, u2 in idx:
        assert not cp.violations([notes[l1], notes[l2]], [notes[u1], notes[u2]])
    assert abs((psi**2).sum() - 1) < 1e-12


def test_cut_spectra_agree_with_the_dense_state():
    psi = FS.amplitudes(3)  # axes (l1, u1, l2, u2, l3, u3)
    dense_time = np.linalg.svd(psi.reshape(64, 64 * 64), compute_uv=False) ** 2
    spec = FS.time_cut_spectrum(3, 1)
    assert np.allclose(np.sort(dense_time)[::-1][: len(spec)], np.sort(spec)[::-1], atol=1e-10)
    voice = np.transpose(psi, (0, 2, 4, 1, 3, 5)).reshape(512, 512)
    dense_voice = np.linalg.svd(voice, compute_uv=False) ** 2
    spec_v = FS.voice_cut_spectrum(3)
    assert np.allclose(np.sort(dense_voice)[::-1][: len(spec_v)], np.sort(spec_v)[::-1], atol=1e-10)


def test_sampler_is_exactly_uniform_over_valid_passages():
    L = 3
    n = len(FS.verticals)
    r = [np.ones(n)]
    for _ in range(L - 1):
        r.append(FS.T @ r[-1])
    r = r[::-1]
    Z = FS.count(L)
    for p in FS.passages(L):
        prob = r[0][p[0]] / r[0].sum()
        for t in range(1, L):
            w = FS.T[p[t - 1]] * r[t]
            prob *= w[p[t]] / w.sum()
        assert abs(prob - 1 / Z) < 1e-12


# ------------------------------------------------------------------ games

def test_chsh_values():
    assert games.xor_classical_value(games.CHSH_RULE) == 0.75
    assert abs(games.xor_quantum_value(games.CHSH_RULE) - games.TSIRELSON) < 1e-9
    assert np.allclose(games.chsh_win_probabilities(), games.TSIRELSON)
    assert abs(games.chsh_S(games.chsh_win_probabilities()) - 2 * np.sqrt(2)) < 1e-12
    v = 1 / np.sqrt(2)  # the visibility at which the advantage disappears
    assert abs(games.chsh_win_probabilities(v).mean() - 0.75) < 1e-12


def test_exactly_half_of_the_two_cue_motion_rules_need_entanglement():
    table = games.motion_rule_table()
    hard = [r for r in table if r["classical_value"] < 1]
    assert len(hard) == 8
    for r in hard:
        assert r["classical_value"] == 0.75 and abs(r["quantum_value"] - games.TSIRELSON) < 1e-6
    for r in table:
        if r["classical_value"] == 1:
            assert abs(r["quantum_value"] - 1) < 1e-9


def test_magic_square():
    assert games.square_is_valid()
    assert not games.a_written_score_exists()
    assert abs(games.magic_square_classical_value() - 8 / 9) < 1e-12
    for r in range(3):
        for c in range(3):
            assert abs(games.magic_square_quantum_win(r, c) - 1) < 1e-12
            assert abs(games.magic_square_quantum_win(r, c, 0.5) - 0.75) < 1e-12


# ------------------------------------------------------------------ finite-sample analysis

def test_entropy_correction_moves_the_estimate_toward_the_truth_and_only_upward():
    """Plug-in conditional entropy from samples is biased low; the corrected estimate is larger and closer on average."""
    psi = st.rule_state(st.interval_rule((0, 3, 4, 7, 8, 9), 12))
    P = st.with_white_noise(st.note_distribution(psi), 0.8)
    truth = st.conditional_entropy(P)
    plug, corr = [], []
    for _ in range(300):
        counts = RNG.multinomial(2000, P.ravel()).reshape(P.shape)
        est = counts / counts.sum()
        plug.append(st.conditional_entropy(est))
        corr.append(st.conditional_entropy(est, 2000))
    assert all(c >= p for c, p in zip(corr, plug))
    assert np.mean(plug) < truth
    assert abs(np.mean(corr) - truth) < abs(np.mean(plug) - truth)


# ------------------------------------------------------------------ corrections made after the independent review

def test_block_rule_needs_disjoint_note_sets_on_both_sides():
    """Two rectangles that share a column are disjoint as sets of pairs but are not a block rule: I < E."""
    M = np.array([[1.0, 1.0], [1.0, 0.0]])
    assert not st.is_block_rule(M)
    s = st.summary(M)
    assert abs(s["I_note_bits"] - 0.251629) < 1e-6 and abs(s["E_ebits"] - 0.550048) < 1e-6
    assert st.is_block_rule(np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]))


def test_a_set_has_a_period_exactly_when_its_fourier_support_allows_it():
    """C + t = C if and only if the transform of C vanishes at every k with k t != 0 mod N (both directions, all 4095
    sets). One vanishing coefficient is not enough: {0, 1} has none at k = 6 and no period. An earlier version of this
    test, and of P4, said that the converse fails; the second review corrected that."""
    N = 12
    for C in pc.all_pcsets(N):
        F = st.dft(st.pcset(C, N), N)
        for t in range(1, N):
            periodic = tuple(sorted((c + t) % N for c in C)) == tuple(sorted(C))
            supported = all(abs(F[k]) < 1e-9 for k in range(N) if (k * t) % N != 0)
            assert periodic == supported, (C, t)
    F = st.dft(st.pcset((0, 1), N), N)                       # a vanishing coefficient without any period
    assert abs(F[6]) < 1e-12 and abs(F[1]) > 0.1
    assert all(tuple(sorted((c + t) % N for c in (0, 1))) != (0, 1) for t in range(1, N))


def test_entanglement_entropy_is_an_affine_function_of_the_published_fourier_entropy():
    """E(C) = h(k/N) + (1 - k/N) H_m(C), with H_m the entropy of the non-zero Fourier power of C (Amiot 2020)."""
    N, worst = 12, 0.0
    for C in pc.all_pcsets(N):
        k = len(C)
        if k == N:
            continue
        E = st.shannon(st.schmidt_from_dft(C, N))
        worst = max(worst, abs(E - st.shannon([k / N, 1 - k / N]) - (1 - k / N) * st.nonzero_frequency_fourier_entropy(C, N)))
    assert worst < 1e-12
    assert abs(st.nonzero_frequency_fourier_entropy((0, 3, 4, 7, 8, 9), N) - 2.796089) < 1e-6


def test_voice_cut_of_long_passages_grows_linearly():
    """PROOFS.md P8: a positive lower bound per step, and the trivial upper bound log2(notes per voice)."""
    for lower, upper, expected in ((cp.diatonic(60, 72), cp.diatonic(60, 72), 1.219645), (cp.diatonic(48, 72), cp.diatonic(48, 72), 1.226904)):
        fs = cp.FirstSpecies(lower, upper)
        rate = fs.bulk_conditional_information()
        assert abs(rate - expected) < 1e-6 and 0 < rate < np.log2(len(lower))
    # the per-step increments of the exact entropies at small lengths are already above the bound
    fs = cp.FirstSpecies(cp.diatonic(60, 72), cp.diatonic(60, 72))
    E = [st.shannon(fs.voice_cut_spectrum(L)) for L in (1, 2, 3, 4)]
    assert all(b - a > 1.0 for a, b in zip(E, E[1:]))
