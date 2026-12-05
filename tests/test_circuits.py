"""Checks that the gate-level circuits produce exactly the states and statistics of the theory layer."""

import pathlib
import sys

import numpy as np
from qiskit import QuantumCircuit, QuantumRegister
from qiskit.quantum_info import Operator, Statevector

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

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
