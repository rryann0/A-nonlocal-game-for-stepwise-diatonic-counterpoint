"""Gate-level constructions (Qiskit) of the rule states, the two measurement bases and the games.

Register convention: a register of n qubits holds the integer sum_i bit_i 2^i (qubit 0 is the least
significant bit), which is also how Qiskit indexes statevectors.

Rule state of an interval rule on Z_(2^n)
    voice A:  H on every qubit                      -> uniform superposition over a
    voice B:  prepare |C> = sum_{c in C} |c>         -> the allowed intervals
    add:      b <- b + a  (mod 2^n)                  -> sum_a sum_c |a>|a + c>
12-TET uses the Chinese remainder theorem, Z_12 = Z_4 x Z_3: a pitch class is stored as
(pc mod 4, pc mod 3), i.e. which augmented triad and which diminished-seventh chord it belongs to,
on 2 + 2 qubits, and both addition and the Fourier transform act on the two factors separately.
"""

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit.circuit.library import StatePreparation, UnitaryGate
from qiskit.quantum_info import Statevector

from . import games
from .pcsets import pcset

# ----------------------------------------------------------------------------- building blocks


def qft(qc, qs, inverse=False):
    """Quantum Fourier transform on the little-endian register qs.

    Forward: |j> -> N^(-1/2) sum_k exp(+2 pi i j k / N) |k>.  inverse=True gives the matrix
    states.fourier_unitary(N), exp(-2 pi i j k / N) / sqrt(N), which is the convention used for measurement.
    """
    n = len(qs)
    sub = QuantumCircuit(n)
    for i in reversed(range(n)):
        sub.h(i)
        for j in reversed(range(i)):
            sub.cp(np.pi / 2 ** (i - j), j, i)
    for i in range(n // 2):
        sub.swap(i, n - 1 - i)
    qc.compose(sub.inverse() if inverse else sub, qubits=list(qs), inplace=True)


def add_mod_2n(qc, a, b):
    """In-place addition b <- b + a (mod 2^n) with Draper's Fourier-space adder; no ancilla."""
    n = len(b)
    N = 2**n
    qft(qc, b)
    for i in range(len(a)):
        for j in range(n):
            if i + j < n:
                qc.cp(2 * np.pi * 2 ** (i + j) / N, a[i], b[j])
    qft(qc, b, inverse=True)


def set_amplitudes(C, n):
    """Amplitude vector of |C>, the uniform superposition over an interval set in Z_(2^n)."""
    C = pcset(C, 2**n)
    v = np.zeros(2**n)
    v[list(C)] = 1 / np.sqrt(len(C))
    return v


# ----------------------------------------------------------------------------- rule states on Z_(2^n)

def join(prep, tail):
    """One circuit from a state preparation and a measurement part, with a barrier between them.

    The barrier keeps a compiler from simplifying gates across the boundary, so the preparation is the same
    physical operation whichever measurement follows it.
    """
    qc = QuantumCircuit(*prep.qregs, *tail.cregs)
    qc.compose(prep, inplace=True)
    qc.barrier()
    qc.compose(tail, inplace=True)
    return qc


def _measure_registers(qc, names):
    regs = {r.name: r for r in qc.qregs}
    for name in names:
        c = ClassicalRegister(regs[name].size, "c" + name)
        qc.add_register(c)
        qc.measure(regs[name], c)


def interval_rule_prep(C, n, decohered=False):
    """Preparation of the rule state of interval rule C on Z_(2^n): registers a (voice A) and b (voice B).

    decohered=True copies voice A's note onto n extra qubits (register env). Tracing those out leaves
    sum_a p(a) |a><a| (x) |options of a><options of a|: the same note statistics, no entanglement.
    It is the physical version of 'classically correlated voices'.
    """
    a, b = QuantumRegister(n, "a"), QuantumRegister(n, "b")
    regs = [a, b] + ([QuantumRegister(n, "env")] if decohered else [])
    qc = QuantumCircuit(*regs)
    qc.h(a)
    qc.append(StatePreparation(set_amplitudes(C, n)), b)
    add_mod_2n(qc, list(a), list(b))
    if decohered:
        for i in range(n):
            qc.cx(a[i], regs[2][i])
    return qc


def two_voice_tail(prep, basis="note", measure=True):
    """Measurement part for registers a and b: nothing (note basis) or a Fourier transform on each, then measurement."""
    qc = QuantumCircuit(*prep.qregs)
    regs = {r.name: r for r in qc.qregs}
    if basis == "fourier":
        qft(qc, list(regs["a"]), inverse=True)
        qft(qc, list(regs["b"]), inverse=True)
    elif basis != "note":
        raise ValueError("basis must be 'note' or 'fourier'")
    if measure:
        _measure_registers(qc, ["a", "b"])
    return qc


def interval_rule_parts(C, n, basis="note", decohered=False):
    """(preparation, measurement part) of a rule-state experiment on Z_(2^n)."""
    prep = interval_rule_prep(C, n, decohered)
    return prep, two_voice_tail(prep, basis)


def interval_rule_circuit(C, n, basis="note", measure=True, decohered=False):
    """Rule state of the interval rule C on Z_(2^n), measured in the note basis or the Fourier basis.

    Registers: a (voice A), b (voice B); classical registers ca, cb.
    """
    prep = interval_rule_prep(C, n, decohered)
    if not measure:
        return prep.compose(two_voice_tail(prep, basis, measure=False))
    return join(prep, two_voice_tail(prep, basis))


def relation_circuit(M, measure=True):
    """Rule state of an arbitrary relation matrix M (rows: voice A, columns: voice B), by direct state preparation.

    Used for rules that are not transposition invariant, such as the diatonic first-species vertical rule.
    Dimensions are padded to powers of two; padded basis states get zero amplitude.
    """
    M = np.asarray(M, dtype=float)
    na = int(np.ceil(np.log2(M.shape[0])))
    nb = int(np.ceil(np.log2(M.shape[1])))
    amp = np.zeros((2**nb, 2**na))  # index = a + 2^na * b
    amp[: M.shape[1], : M.shape[0]] = M.T
    amp = amp.reshape(-1) / np.linalg.norm(amp)
    a, b = QuantumRegister(na, "a"), QuantumRegister(nb, "b")
    qc = QuantumCircuit(a, b)
    qc.append(StatePreparation(amp), list(a) + list(b))
    if measure:
        ca, cb = ClassicalRegister(na, "ca"), ClassicalRegister(nb, "cb")
        qc.add_register(ca, cb)
        qc.measure(a, ca)
        qc.measure(b, cb)
    return qc


def exact_joint(qc):
    """Exact joint distribution P[a, b] of the registers named a and b, from the statevector (measurements ignored)."""
    bare = qc.remove_final_measurements(inplace=False)
    regs = {r.name: r for r in bare.qregs}
    qa = [bare.find_bit(q).index for q in regs["a"]]
    qb = [bare.find_bit(q).index for q in regs["b"]]
    p = Statevector.from_instruction(bare).probabilities(qa + qb)
    return p.reshape(2 ** len(qb), 2 ** len(qa)).T


# ----------------------------------------------------------------------------- 12-TET through Z_4 x Z_3

def crt_decode(v4, v3):
    """The pitch class in Z_12 that is v4 mod 4 and v3 mod 3."""
    return (9 * v4 + 4 * v3) % 12


def uniform_trit(qc, t):
    """Prepare (|0> + |1> + |2>) / sqrt 3 on the two qubits t = [t0, t1] holding the value t0 + 2 t1."""
    qc.ry(2 * np.arcsin(np.sqrt(1 / 3)), t[1])
    qc.x(t[1])
    qc.ch(t[1], t[0])
    qc.x(t[1])


def _shift_trit(qc, ctrl, t, k):
    """If ctrl is 1, add k (1 or 2) mod 3 to the trit held in t = [t0, t1]; the unused value 3 is left alone."""
    def swap01():  # exchange values 0 and 1: flip t0 when t1 = 0
        qc.x(t[1]); qc.ccx(ctrl, t[1], t[0]); qc.x(t[1])

    def swap02():  # exchange values 0 and 2: flip t1 when t0 = 0
        qc.x(t[0]); qc.ccx(ctrl, t[0], t[1]); qc.x(t[0])

    if k == 1:
        swap01(); swap02()
    else:
        swap02(); swap01()


def add_mod_3(qc, a3, b3):
    """In-place addition of trits, b <- b + a (mod 3)."""
    _shift_trit(qc, a3[0], b3, 1)
    _shift_trit(qc, a3[1], b3, 2)


def f3_gate():
    """The Fourier transform on Z_3, exp(-2 pi i k a / 3) / sqrt 3, embedded in two qubits (value 3 is fixed)."""
    U = np.eye(4, dtype=complex)
    k = np.arange(3)
    U[:3, :3] = np.exp(-2j * np.pi * np.outer(k, k) / 3) / np.sqrt(3)
    return UnitaryGate(U, label="F3")


def crt_rule_prep(C):
    """Preparation of the rule state of interval rule C on Z_12, on 8 qubits: registers a4, a3 (voice A) and b4, b3."""
    C = pcset(C, 12)
    a4, a3 = QuantumRegister(2, "a4"), QuantumRegister(2, "a3")
    b4, b3 = QuantumRegister(2, "b4"), QuantumRegister(2, "b3")
    qc = QuantumCircuit(a4, a3, b4, b3)
    qc.h(a4)
    uniform_trit(qc, list(a3))
    amp = np.zeros(16)
    for c in C:
        amp[(c % 4) + 4 * (c % 3)] = 1 / np.sqrt(len(C))
    qc.append(StatePreparation(amp), list(b4) + list(b3))
    add_mod_2n(qc, list(a4), list(b4))
    add_mod_3(qc, list(a3), list(b3))
    return qc


def crt_tail(prep, basis="note", measure=True):
    """Measurement part for the 12-TET registers: Fourier transform on Z_12 = F_4 (x) F_3 if asked, then measurement."""
    qc = QuantumCircuit(*prep.qregs)
    regs = {r.name: r for r in qc.qregs}
    if basis == "fourier":
        qft(qc, list(regs["a4"]), inverse=True)
        qft(qc, list(regs["b4"]), inverse=True)
        qc.append(f3_gate(), list(regs["a3"]))
        qc.append(f3_gate(), list(regs["b3"]))
    elif basis != "note":
        raise ValueError("basis must be 'note' or 'fourier'")
    if measure:
        _measure_registers(qc, ["a4", "a3", "b4", "b3"])
    return qc


def crt_rule_parts(C, basis="note"):
    prep = crt_rule_prep(C)
    return prep, crt_tail(prep, basis)


def crt_rule_circuit(C, basis="note", measure=True):
    """Rule state of an interval rule C on Z_12, on 8 qubits.

    Registers a4, a3 (voice A mod 4 and mod 3) and b4, b3 (voice B); classical registers ca4, ca3, cb4, cb3.
    """
    prep = crt_rule_prep(C)
    if not measure:
        return prep.compose(crt_tail(prep, basis, measure=False))
    return join(prep, crt_tail(prep, basis))


def crt_joint_from_probabilities(p256, basis="note"):
    """Turn the 256 outcome probabilities of crt_rule_circuit into P[x, y] on Z_12 x Z_12 plus the leaked mass.

    p256 is indexed by the 8-bit integer with bits (a4, a3, b4, b3) from least to most significant.
    In the Fourier basis the measured pair (m4, m3) stands for k = 3 m4 mod 4 and k = m3 mod 3.
    Outcomes with a trit equal to 3 are impossible for the ideal state; their total probability is returned as leakage.
    """
    P = np.zeros((12, 12))
    leak = 0.0
    for idx, p in enumerate(p256):
        va4, va3, vb4, vb3 = idx & 3, (idx >> 2) & 3, (idx >> 4) & 3, (idx >> 6) & 3
        if va3 == 3 or vb3 == 3:
            leak += p
            continue
        if basis == "fourier":
            va4, vb4 = (3 * va4) % 4, (3 * vb4) % 4
        P[crt_decode(va4, va3), crt_decode(vb4, vb3)] += p
    return P, leak


def crt_exact(qc, basis="note"):
    """Exact P[x, y] on Z_12 for a crt_rule_circuit (measurements ignored)."""
    bare = qc.remove_final_measurements(inplace=False)
    return crt_joint_from_probabilities(Statevector.from_instruction(bare).probabilities(), basis)


# ----------------------------------------------------------------------------- games

def chsh_parts(x, y):
    """(Bell-pair preparation, measurement part for cues x and y). Register a is voice A, register b is voice B."""
    a, b = QuantumRegister(1, "a"), QuantumRegister(1, "b")
    prep = QuantumCircuit(a, b)
    prep.h(a[0])
    prep.cx(a[0], b[0])
    tail = QuantumCircuit(a, b)
    tail.ry(-games.CHSH_ANGLES_A[x], a[0])
    tail.ry(-games.CHSH_ANGLES_B[y], b[0])
    _measure_registers(tail, ["a", "b"])
    return prep, tail


def chsh_circuit(x, y, measure=True):
    """One round of the CHSH counterpoint game for cues (x, y)."""
    prep, tail = chsh_parts(x, y)
    full = join(prep, tail)
    return full if measure else full.remove_final_measurements(inplace=False)


def magic_square_parts(r, c):
    """(two Bell pairs, measurement part): voice A is asked for row r, voice B for column c.

    Qubits a = [A1, A2], b = [B1, B2]; the pairs (A1, B1) and (A2, B2) are Bell pairs. Each voice rotates its
    two qubits so that two Z measurements read out two cells of its row or column; the third cell is their product.
    """
    a, b = QuantumRegister(2, "a"), QuantumRegister(2, "b")
    prep = QuantumCircuit(a, b)
    for i in range(2):
        prep.h(a[i])
        prep.cx(a[i], b[i])
    tail = QuantumCircuit(a, b)
    row_basis_change(tail, list(a), r)
    col_basis_change(tail, list(b), c)
    _measure_registers(tail, ["a", "b"])
    return prep, tail


def magic_square_circuit(r, c, measure=True):
    """One round of the magic-square game."""
    prep, tail = magic_square_parts(r, c)
    full = join(prep, tail)
    return full if measure else full.remove_final_measurements(inplace=False)


def row_basis_change(qc, q, r):
    """Rotate two qubits so that Z measurements read two commuting cells of row r of games.SQUARE."""
    if r == 0:      # X.I, I.X, X.X
        qc.h(q[0]); qc.h(q[1])
    elif r == 2:    # X.Z, Z.X, Y.Y  (the stabilisers of a two-qubit graph state)
        qc.cz(q[0], q[1]); qc.h(q[0]); qc.h(q[1])
    # r == 1:         I.Z, Z.I, Z.Z need no rotation


def col_basis_change(qc, q, c):
    """Rotate two qubits so that Z measurements read two commuting cells of column c of games.SQUARE."""
    if c == 0:      # X.I, I.Z, X.Z
        qc.h(q[0])
    elif c == 1:    # I.X, Z.I, Z.X
        qc.h(q[1])
    else:           # X.X, Z.Z, Y.Y  (a Bell measurement)
        qc.cx(q[0], q[1]); qc.h(q[0])


def magic_square_answers(r, c, a_val, b_val):
    """Decode measured register values (m1 + 2 m2) into the three signs each voice announces.

    Returns (row signs of voice A indexed by column, column signs of voice B indexed by row).
    """
    a1, a2 = 1 - 2 * (a_val & 1), 1 - 2 * ((a_val >> 1) & 1)
    b1, b2 = 1 - 2 * (b_val & 1), 1 - 2 * ((b_val >> 1) & 1)
    row = {0: (a1, a2, a1 * a2), 1: (a2, a1, a1 * a2), 2: (a1, a2, a1 * a2)}[r]
    col = {0: (b1, b2, b1 * b2), 1: (b2, b1, b1 * b2), 2: (b1, b2, -b1 * b2)}[c]
    return row, col


def magic_square_win(r, c, a_val, b_val):
    """True when the voices agree on the cell where row r and column c cross."""
    row, col = magic_square_answers(r, c, a_val, b_val)
    return row[c] == col[r]


# ----------------------------------------------------------------------------- cost

def compiled_cost(qc, basis_gates=("cx", "rz", "sx", "x"), coupling_map=None, optimization_level=3, seed=11):
    """Two-qubit gate count and depth after compilation (all-to-all connectivity unless a coupling map is given)."""
    t = transpile(qc.remove_final_measurements(inplace=False), basis_gates=list(basis_gates), coupling_map=coupling_map,
                  optimization_level=optimization_level, seed_transpiler=seed)
    ops = t.count_ops()
    two = sum(v for k, v in ops.items() if k in ("cx", "cz", "ecr"))
    return {"two_qubit_gates": int(two), "depth": int(t.depth()), "two_qubit_depth": int(t.depth(lambda i: i.operation.num_qubits == 2))}


# ----------------------------------------------------------------------------- two-qubit strategies for rule games

def planar_strategy(state_angle, angles_a, angles_b):
    """A real two-qubit strategy: cos(s)|00> + sin(s)|11>, each voice measuring cos(t) Z + sin(t) X.

    Answer 0 is the +1 outcome. An angle of None means that the voice gives its only useful answer without measuring.
    Returned in the format used by rulegame (psi, E, F, d), plus the angles.
    """
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def povm(t):
        if t is None:
            return [I2]
        obs = np.cos(t) * Z + np.sin(t) * X
        return [(I2 + obs) / 2, (I2 - obs) / 2]

    psi = np.array([[np.cos(state_angle), 0], [0, np.sin(state_angle)]], dtype=complex)
    return {"psi": psi, "E": [povm(t) for t in angles_a], "F": [povm(t) for t in angles_b], "d": 2,
            "state_angle": float(state_angle), "angles_A": list(angles_a), "angles_B": list(angles_b)}


def planar_strategy_parts(strategy, x, y):
    """(preparation, measurement part) of one round of a planar strategy for the questions x and y.

    Preparation: RY(2 s) on voice A's qubit and one CNOT give cos(s)|00> + sin(s)|11>. Measurement: RY(-t) and a
    Z measurement on each qubit; bit 0 is answer 0. A voice with a forced answer is still measured, and its bit ignored.
    """
    a, b = QuantumRegister(1, "a"), QuantumRegister(1, "b")
    prep = QuantumCircuit(a, b)
    prep.ry(2 * strategy["state_angle"], a[0])
    prep.cx(a[0], b[0])
    tail = QuantumCircuit(a, b)
    if strategy["angles_A"][x] is not None:
        tail.ry(-strategy["angles_A"][x], a[0])
    if strategy["angles_B"][y] is not None:
        tail.ry(-strategy["angles_B"][y], b[0])
    _measure_registers(tail, ["a", "b"])
    return prep, tail
