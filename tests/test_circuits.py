"""Checks that the gate-level circuits produce exactly the states and statistics of the theory layer."""

import pathlib
import sys

import numpy as np
from qiskit import QuantumCircuit, QuantumRegister
from qiskit.quantum_info import Operator, Statevector

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from qharmony import audit as au
from qharmony import circuits as qc_
from qharmony import counterpoint as cp
from qharmony import games
from qharmony import states as st

RNG = np.random.default_rng(99)


def test_qft_convention():
    for n in (1, 2, 3, 4):
        c = QuantumCircuit(n)
        qc_.qft(c, list(range(n)), inverse=True)
        assert np.allclose(Operator(c).data, st.fourier_unitary(2**n))


def test_adder_adds():
    for n in (1, 2, 3):
        a, b = QuantumRegister(n, "a"), QuantumRegister(n, "b")
        c = QuantumCircuit(a, b)
        qc_.add_mod_2n(c, list(a), list(b))
        U = Operator(c).data
        N = 2**n
        for x in range(N):
            for y in range(N):
                out = U[:, x + N * y]
                target = x + N * ((x + y) % N)
                assert abs(abs(out[target]) - 1) < 1e-9 and abs(out[target] - 1) < 1e-9


def test_interval_rule_circuits_match_theory_in_both_bases():
    for n in (1, 2, 3):
        N = 2**n
        sets = [tuple(np.flatnonzero(RNG.random(N) < 0.5)) for _ in range(12)] + [(1,), tuple(range(N))]
        for C in sets:
            if not C:
                continue
            psi = st.rule_state(st.interval_rule(C, N))
            Pn = qc_.exact_joint(qc_.interval_rule_circuit(C, n, "note"))
            Pf = qc_.exact_joint(qc_.interval_rule_circuit(C, n, "fourier"))
            assert np.allclose(Pn, st.note_distribution(psi), atol=1e-9)
            assert np.allclose(Pf, st.fourier_distribution(psi), atol=1e-9)


def test_interval_rule_circuit_prepares_the_rule_state_itself():
    """Not only the same statistics: the same state vector, up to a global phase."""
    for n, C in ((2, (1, 3)), (2, (0, 1, 3)), (3, (0, 2, 3, 5, 6))):
        N = 2**n
        sv = Statevector.from_instruction(qc_.interval_rule_circuit(C, n, measure=False)).data
        psi = st.rule_state(st.interval_rule(C, N))  # psi[a, b]; circuit index = a + N b
        target = psi.T.reshape(-1)
        assert abs(abs(np.vdot(target, sv)) - 1) < 1e-9


def test_twelve_tone_circuit_matches_theory_and_does_not_leak():
    for C in [(0, 3, 4, 7, 8, 9), (7,), (0, 1, 4, 6), (0, 2, 4, 6, 8, 10), (3, 4, 8, 9)]:
        psi = st.rule_state(st.interval_rule(C, 12))
        Pn, leak_n = qc_.crt_exact(qc_.crt_rule_circuit(C, "note"), "note")
        Pf, leak_f = qc_.crt_exact(qc_.crt_rule_circuit(C, "fourier"), "fourier")
        assert leak_n < 1e-12 and leak_f < 1e-12
        assert np.allclose(Pn, st.note_distribution(psi), atol=1e-9)
        assert np.allclose(Pf, st.fourier_distribution(psi), atol=1e-9)


def test_relation_circuit_for_the_first_species_vertical_rule():
    fs = cp.FirstSpecies(cp.diatonic(60, 72), cp.diatonic(60, 72))
    M = st.relation(fs.lower, fs.upper, fs.vertical_ok)
    P = qc_.exact_joint(qc_.relation_circuit(M))
    assert np.allclose(P, st.note_distribution(st.rule_state(M)), atol=1e-9)
    assert abs(P[M == 1].sum() - 1) < 1e-9


def test_chsh_circuit_reaches_the_tsirelson_value_in_every_context():
    for x in (0, 1):
        for y in (0, 1):
            P = qc_.exact_joint(qc_.chsh_circuit(x, y))
            same = P[0, 0] + P[1, 1]
            win = same if games.CHSH_RULE[x, y] == 0 else 1 - same
            assert abs(win - games.TSIRELSON) < 1e-12


def test_magic_square_circuit_wins_every_round_and_respects_the_parities():
    for r in range(3):
        for c in range(3):
            P = qc_.exact_joint(qc_.magic_square_circuit(r, c))
            win = 0.0
            for a in range(4):
                for b in range(4):
                    if P[a, b] < 1e-12:
                        continue
                    row, col = qc_.magic_square_answers(r, c, a, b)
                    assert np.prod(row) == games.ROW_PARITY[r] and np.prod(col) == games.COL_PARITY[c]
                    win += P[a, b] * qc_.magic_square_win(r, c, a, b)
            assert abs(win - 1) < 1e-12


def test_magic_square_decoding_matches_the_observables():
    """The signs decoded from each voice's two measured bits are the eigenvalues of the operators in games.SQUARE.

    Checked on random two-qubit states, where the expectation values are not trivially zero.
    """
    from qiskit.quantum_info import random_statevector

    for trial in range(5):
        psi = random_statevector(4, seed=100 + trial)
        for r in range(3):
            basis = QuantumCircuit(2)
            qc_.row_basis_change(basis, [0, 1], r)
            probs = psi.evolve(basis).probabilities()
            for cell in range(3):
                decoded = sum(p * qc_.magic_square_answers(r, 0, val, 0)[0][cell] for val, p in enumerate(probs))
                O = _swap_factors(games.SQUARE[r][cell])
                assert abs(decoded - np.real(np.vdot(psi.data, O @ psi.data))) < 1e-9
        for c in range(3):
            basis = QuantumCircuit(2)
            qc_.col_basis_change(basis, [0, 1], c)
            probs = psi.evolve(basis).probabilities()
            for cell in range(3):
                decoded = sum(p * qc_.magic_square_answers(0, c, 0, val)[1][cell] for val, p in enumerate(probs))
                O = _swap_factors(games.SQUARE[cell][c])
                assert abs(decoded - np.real(np.vdot(psi.data, O @ psi.data))) < 1e-9


def _swap_factors(O):
    """games.SQUARE writes kron(first qubit, second qubit); Qiskit's index puts the second qubit first."""
    S = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=float)
    return S @ O @ S


# ------------------------------------------------------------------ what three common gate patterns do and do not show

def test_hadamards_then_permutation_gates_leave_the_product_state():
    for n in range(2, 9):
        for circ in (au.cnot_chain(n), au.toffoli_layer(n)):
            sv = au.state_of(circ)
            assert max(au.chain_cut_entropies(sv)) < 1e-9
            assert np.allclose(sv.probabilities(), 1 / 2**n)


def test_hadamards_then_permutation_and_diagonal_gates_give_uniform_bits_whatever_the_entanglement():
    for circ in (au.cnot_chain_with_controlled_phases(8), au.line_graph_state(8)):
        assert np.allclose(au.outcome_probabilities(circ), 1 / 256)
    sv = au.state_of(au.cnot_chain_with_controlled_phases(8))
    assert abs(au.concurrence_matrix(sv)[0, 1] - np.sin(np.pi / 8)) < 1e-6  # entangled, yet uniform output
    assert np.allclose(au.chain_cut_entropies(au.state_of(au.line_graph_state(8))), 1.0)
    entangled = 0
    for _ in range(60):
        sv = au.state_of(au.random_pattern_a(5, int(RNG.integers(4, 25)), RNG))
        assert np.allclose(sv.probabilities(), 1 / 32)
        entangled += max(au.chain_cut_entropies(sv)) > 1e-6
    assert entangled > 10


def test_cz_pairs_then_rotations_only_the_cz_pairs_correlate():
    th, ph = RNG.uniform(0, np.pi, 6), RNG.uniform(0, 2 * np.pi, 6)
    full = au.outcome_probabilities(au.cz_pairs_then_rotations(th, ph))
    assert np.allclose(full, au.outcome_probabilities(au.cz_pairs_then_rotations(th, ph, with_cnot_chain=True)))
    nocz = au.outcome_probabilities(au.cz_pairs_then_rotations(th, ph, with_cz=False))
    assert np.allclose(nocz, au.product_of_marginals(nocz))
    mi = au.bit_mutual_information(full)
    for i in range(6):
        for j in range(i + 1, 6):
            if (i, j) not in ((0, 1), (2, 3), (4, 5)):
                assert mi[i, j] < 1e-9


def test_groove_structure_is_a_bayesian_network_until_the_last_layer():
    steps = 2
    prob = {v: RNG.uniform(0.05, 0.95, steps) for v in au.VOICES}
    lock = {k: RNG.uniform(-1.5, 1.5) for k in ("kick_bass", "kick_snare", "snare_hat", "hat_stab", "stab_kick")}
    pq = au.outcome_probabilities(au.groove_like(prob, lock, steps, 1.0, 0.0))
    assert np.allclose(pq, au.groove_bayes_net(prob, lock, steps, 1.0), atol=1e-12)
    assert au.tvd(pq, au.project_onto_dag(pq, au.groove_parents(steps))) < 1e-12
    pi = au.outcome_probabilities(au.groove_like(prob, lock, steps, 1.0, 1.0))
    assert au.tvd(pi, au.groove_bayes_net(prob, lock, steps, 1.0)) > 1e-3


def test_grover_numbers_match_simulation_and_counting():
    from qharmony import grover as gr

    fs = cp.FirstSpecies(cp.diatonic(60, 72), cp.diatonic(60, 72))
    for cantus in ([60, 62], [60, 62, 65]):
        lines = gr.valid_upper_lines(fs, cantus)
        M, _ = gr.count_by_dynamic_programming(fs, cantus)
        assert M == len(lines) > 0
        marked = [sum(v << (3 * t) for t, v in enumerate(line)) for line in lines]
        g = gr.grover_numbers(8 ** len(cantus), M)
        sim = gr.simulated_success(gr.grover_circuit(3 * len(cantus), marked, g["iterations"]), marked)
        assert abs(sim - g["success"]) < 1e-9
