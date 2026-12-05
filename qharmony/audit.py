"""Entanglement audit of a circuit: is there entanglement, where, and does the measured output show it?

Three separate questions that are easy to run together:
  1. Is the state entangled?            cut entropies, pairwise concurrence          (a property of the state)
  2. Are the measured bits correlated?  covariance and mutual information of bits    (a property of one distribution)
  3. Is the correlation caused by the entangling gates?  remove them and compare    (a property of the circuit)
A yes to 2 and 3 still does not make the output non-classical: one fixed measurement basis always
yields an ordinary joint distribution. See states.entropic_witness and games.py for tests that do.

Qubit i is bit i of the outcome integer (Qiskit's little-endian order).
"""

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, Statevector, concurrence, partial_trace


# ----------------------------------------------------------------------------- generic tools

def state_of(circ):
    """Final statevector of a circuit, ignoring its measurements."""
    return Statevector.from_instruction(circ.remove_final_measurements(inplace=False))


def outcome_probabilities(circ):
    """Exact computational-basis distribution, indexed by the outcome integer."""
    return state_of(circ).probabilities()


def schmidt_probabilities(sv, part):
    """Schmidt probabilities of a pure state across the cut (qubits in `part`) | (all other qubits)."""
    n = sv.num_qubits
    part = list(part)
    rest = [q for q in range(n) if q not in set(part)]
    psi = np.asarray(sv.data).reshape([2] * n)  # axis n-1-q belongs to qubit q
    axes = [n - 1 - q for q in part] + [n - 1 - q for q in rest]
    mat = np.transpose(psi, axes).reshape(2 ** len(part), -1)
    return np.linalg.svd(mat, compute_uv=False) ** 2


def cut_entropy(sv, part):
    """Entanglement entropy (ebits) between the qubits in `part` and all the others."""
    part = list(part)
    if not part or len(part) == sv.num_qubits:
        return 0.0
    p = schmidt_probabilities(sv, part)
    p = p[p > 1e-15]
    return float(-(p * np.log2(p)).sum())


def chain_cut_entropies(sv):
    """Entropy across each contiguous cut {0..k-1} | {k..n-1} of the qubit line.

    Only these n - 1 cuts. Other ways of splitting the qubits can give more: the 8-qubit line graph state has 1 ebit
    across every contiguous cut and 4 ebits between its even and odd qubits.
    """
    n = sv.num_qubits
    return [cut_entropy(sv, list(range(k))) for k in range(1, n)]


def single_qubit_entropies(sv):
    return [cut_entropy(sv, [q]) for q in range(sv.num_qubits)]


def concurrence_matrix(sv):
    """Wootters concurrence of every two-qubit reduced state (0 = that pair is unentangled)."""
    n = sv.num_qubits
    C = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            rho = partial_trace(sv, [q for q in range(n) if q not in (i, j)])
            C[i, j] = C[j, i] = float(concurrence(DensityMatrix(rho)))
    return C


def bits_table(n):
    """Array of shape (2^n, n): bit i of every outcome integer."""
    return (np.arange(2**n)[:, None] >> np.arange(n)[None, :]) & 1


def bit_covariance(probs):
    """Covariance matrix of the measured bits."""
    n = int(np.log2(len(probs)))
    b = bits_table(n).astype(float)
    mean = probs @ b
    return (b * probs[:, None]).T @ b - np.outer(mean, mean)


def bit_mutual_information(probs):
    """Pairwise mutual information (bits) between measured bits."""
    n = int(np.log2(len(probs)))
    b = bits_table(n)
    I = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            P = np.zeros((2, 2))
            np.add.at(P, (b[:, i], b[:, j]), probs)
            px, py = P.sum(1), P.sum(0)
            mask = P > 1e-15
            I[i, j] = I[j, i] = float((P[mask] * np.log2(P[mask] / np.outer(px, py)[mask])).sum())
    return I


def tvd(p, q):
    """Total variation distance between two distributions on the same outcomes."""
    return 0.5 * float(np.abs(np.asarray(p) - np.asarray(q)).sum())


def product_of_marginals(probs):
    """The distribution with the same single-bit marginals and no correlations."""
    n = int(np.log2(len(probs)))
    b = bits_table(n)
    p1 = probs @ b
    return np.prod(np.where(b == 1, p1[None, :], 1 - p1[None, :]), axis=1)


def without_gates(circ, names):
    """Copy of the circuit with every gate whose name is in `names` deleted (the ablation control)."""
    out = QuantumCircuit(*circ.qregs, *circ.cregs)
    for inst in circ.data:
        if inst.operation.name not in names:
            out.append(inst.operation, inst.qubits, inst.clbits)
    return out


def audit(circ, label=""):
    """Summary numbers for the three questions above."""
    sv = state_of(circ)
    probs = sv.probabilities()
    n = sv.num_qubits
    C = concurrence_matrix(sv)
    cov = bit_covariance(probs)
    np.fill_diagonal(cov, 0.0)
    mi = bit_mutual_information(probs)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if C[i, j] > 1e-6]  # 1e-6: above the sqrt(eps) noise of the concurrence
    return {
        "circuit": label,
        "qubits": n,
        "two_qubit_gates": int(sum(1 for inst in circ.data if inst.operation.num_qubits >= 2 and inst.operation.name != "barrier")),
        "max_chain_cut_entropy_ebits": float(max(chain_cut_entropies(sv))),
        "sum_single_qubit_entropy_ebits": float(sum(single_qubit_entropies(sv))),
        "entangled_pairs": pairs,
        "max_pair_concurrence": float(C.max()),
        "output_tvd_from_uniform": tvd(probs, np.full_like(probs, 1 / len(probs))),
        "output_tvd_from_product_of_marginals": tvd(probs, product_of_marginals(probs)),
        "max_abs_bit_covariance": float(np.abs(cov).max()),
        "max_bit_mutual_information": float(mi.max()),
    }


# ----------------------------------------------------------------------------- three common gate patterns, built from scratch
#
# Pattern A  a Hadamard on every qubit, then any mix of permutation gates (X, CX, CCX, SWAP) and diagonal gates
#            (Z, P, RZ, CZ, CP, CRZ). Every amplitude keeps the magnitude 2^(-n/2), so the measured bits are exactly
#            uniform and independent whatever the entanglement is. With permutation gates only, the state stays |+>^n.
# Pattern B  a Hadamard on every qubit, CZ on disjoint pairs, then a local rotation on every qubit. Each CZ pair is
#            maximally entangled; measured bits correlate inside a pair and nowhere else.
# Pattern C  rotations and controlled rotations in which no qubit is rotated after it has acted as a control
#            (below: the controlled-rotation network). The output is a classical Bayesian network.

PERMUTATION_GATES = ("x", "cx", "ccx", "swap")
DIAGONAL_GATES = ("z", "p", "rz", "cz", "cp", "crz")


def hadamards_then(n, ops):
    """A Hadamard on every qubit, then the listed gates: (name, qubits) or (name, angle, qubits)."""
    qc = QuantumCircuit(n)
    for i in range(n):
        qc.h(i)
    for op in ops:
        name, args = op[0], op[1:]
        if name not in PERMUTATION_GATES + DIAGONAL_GATES:
            raise ValueError(f"{name} is neither a permutation gate nor a diagonal gate")
        if len(args) == 2:
            getattr(qc, name)(args[0], *args[1])
        else:
            getattr(qc, name)(*args[0])
    return qc


def cnot_chain(n):
    """Pattern A with permutation gates only: H on every qubit, then CNOT(i, i+1) along the line."""
    return hadamards_then(n, [("cx", (i, i + 1)) for i in range(n - 1)])


def toffoli_layer(n):
    """Pattern A with permutation gates only: H on every qubit, then a Toffoli on each consecutive triple."""
    return hadamards_then(n, [("ccx", (i, i + 1, i + 2)) for i in range(0, n - 2, 3)])


def cnot_chain_with_controlled_phases(n, angle=np.pi / 4):
    """Pattern A: H on every qubit, a CNOT chain, then CRZ(angle) on disjoint pairs. Entangled, uniform output."""
    return hadamards_then(n, [("cx", (i, i + 1)) for i in range(n - 1)] + [("crz", angle, (i, i + 1)) for i in range(0, n - 1, 2)])


def line_graph_state(n):
    """Pattern A: H on every qubit, then CZ(i, i+1) along the line. One ebit across every cut, uniform output."""
    return hadamards_then(n, [("cz", (i, i + 1)) for i in range(n - 1)])


def random_pattern_a(n, depth, rng):
    """A random member of pattern A: `depth` gates drawn from the permutation and diagonal sets on random qubits."""
    ops = []
    for _ in range(depth):
        name = (PERMUTATION_GATES + DIAGONAL_GATES)[rng.integers(0, len(PERMUTATION_GATES + DIAGONAL_GATES))]
        k = {"x": 1, "z": 1, "p": 1, "rz": 1, "ccx": 3}.get(name, 2)
        qubits = tuple(int(q) for q in rng.choice(n, size=k, replace=False))
        ops.append((name, float(rng.uniform(0, 2 * np.pi)), qubits) if name in ("p", "rz", "cp", "crz") else (name, qubits))
    return hadamards_then(n, ops)


def cz_pairs_then_rotations(thetas, phis=None, pairs=None, with_cz=True, with_cnot_chain=False):
    """Pattern B: H on every qubit, [a CNOT chain], CZ on disjoint pairs, then P(phi) and RY(theta) on every qubit.

    `with_cz=False` is the ablation control. `with_cnot_chain=True` inserts a CNOT chain right after the Hadamards,
    where it does nothing (pattern A, permutation gates only).
    """
    n = len(thetas)
    phis = [0.0] * n if phis is None else phis
    pairs = [(i, i + 1) for i in range(0, n - 1, 2)] if pairs is None else pairs
    qc = QuantumCircuit(n)
    for i in range(n):
        qc.h(i)
    if with_cnot_chain:
        for i in range(n - 1):
            qc.cx(i, i + 1)
    if with_cz:
        for a, b in pairs:
            qc.cz(a, b)
    for i in range(n):
        qc.p(phis[i], i)
        qc.ry(thetas[i], i)
    return qc


# ----------------------------------------------------------------------------- pattern C: a controlled-rotation network

VOICES = ["bass", "kick", "snare", "hat", "stab"]


def groove_like(prob, lock, steps, entanglement=1.0, interference=0.0, mix=None):
    """Pattern C on five voices per time step (the layout of a drum-and-bass groove generator such as QSound's).

    prob[voice][step] are the single-qubit probabilities, lock[...] the controlled-rotation angles.
    Layer 1: RY on every qubit. Layer 2: controlled-RY kick->bass, kick->snare, snare->hat, hat->stab within a
    step and stab->bass of the next step. Layer 3 (only if interference > 0): RZ then RY on every qubit.
    """
    mix = mix or {"kick": 0.24, "snare": 0.24, "bass": 0.42, "hat": 0.6, "stab": 0.55}
    nv = len(VOICES)
    qc = QuantumCircuit(steps * nv)

    def q(step, voice):
        return step * nv + VOICES.index(voice)

    def angle(p):
        return 2 * np.arcsin(np.sqrt(min(1.0, max(0.0, p))))

    for s in range(steps):
        for v in VOICES:
            qc.ry(angle(prob[v][s]), q(s, v))
    for s in range(steps):
        qc.cry(entanglement * lock["kick_bass"], q(s, "kick"), q(s, "bass"))
        qc.cry(entanglement * lock["kick_snare"], q(s, "kick"), q(s, "snare"))
        qc.cry(entanglement * lock["snare_hat"], q(s, "snare"), q(s, "hat"))
        qc.cry(entanglement * lock["hat_stab"], q(s, "hat"), q(s, "stab"))
        if s < steps - 1:
            qc.cry(entanglement * lock["stab_kick"], q(s, "stab"), q(s + 1, "bass"))
    if interference > 0:
        turns = 2 + 6 * interference
        for s in range(steps):
            for v in VOICES:
                qc.rz(2 * np.pi * turns * s / 16, q(s, v))
                qc.ry(interference * mix[v], q(s, v))
    return qc


def groove_bayes_net(prob, lock, steps, entanglement=1.0):
    """The same distribution computed as ordinary conditional coin flips, with no quantum state anywhere.

    Each qubit's probability of 1 is sin^2((a0 + sum of the angles of its controls that came up 1) / 2).
    Valid for the two-layer circuit (interference = 0) because no qubit is rotated after it has acted as a control.
    """
    nv = len(VOICES)
    n = steps * nv
    b = bits_table(n)
    P = np.ones(2**n)

    def q(step, voice):
        return step * nv + VOICES.index(voice)

    def angle(p):
        return 2 * np.arcsin(np.sqrt(min(1.0, max(0.0, p))))

    parents = {
        "bass": [("kick", 0, "kick_bass"), ("stab", -1, "stab_kick")],
        "kick": [],
        "snare": [("kick", 0, "kick_snare")],
        "hat": [("snare", 0, "snare_hat")],
        "stab": [("hat", 0, "hat_stab")],
    }
    for s in range(steps):
        for v in VOICES:
            a = np.full(2**n, angle(prob[v][s]))
            for pv, ds, key in parents[v]:
                if 0 <= s + ds < steps:
                    a = a + entanglement * lock[key] * b[:, q(s + ds, pv)]
            p1 = np.sin(a / 2) ** 2
            P *= np.where(b[:, q(s, v)] == 1, p1, 1 - p1)
    return P


def groove_parents(steps):
    """Parent sets of the groove circuit's dependency graph, as qubit indices: {child: [parents]}."""
    nv = len(VOICES)

    def q(step, voice):
        return step * nv + VOICES.index(voice)

    pa = {}
    for s in range(steps):
        pa[q(s, "kick")] = []
        pa[q(s, "bass")] = [q(s, "kick")] + ([q(s - 1, "stab")] if s > 0 else [])
        pa[q(s, "snare")] = [q(s, "kick")]
        pa[q(s, "hat")] = [q(s, "snare")]
        pa[q(s, "stab")] = [q(s, "hat")]
    return pa


def project_onto_dag(probs, parents):
    """The Bayesian network with the given graph that fits P best in the maximum-likelihood sense (minimum
    KL(P || Q)): the product of the distribution's own conditionals P(x_i | parents).

    It equals P whenever some network on this graph does, so tvd(P, projection) > 0 means that no assignment of
    conditional probabilities on this graph reproduces P exactly. It is NOT the network closest to P in total
    variation distance; the distances reported from it are upper bounds on that smallest distance.
    """
    n = int(np.log2(len(probs)))
    b = bits_table(n)
    Q = np.ones(len(probs))
    for child, pa in parents.items():
        keys = [child] + list(pa)
        idx = tuple(b[:, k] for k in keys)
        joint = np.zeros((2,) * len(keys))
        np.add.at(joint, idx, probs)
        marg = joint.sum(axis=0, keepdims=True)
        cond = np.divide(joint, marg, out=np.zeros_like(joint), where=marg > 0)
        Q *= cond[idx]
    return Q


def kl_bits(p, q):
    """Kullback-Leibler divergence KL(p || q) in bits."""
    p, q = np.asarray(p), np.asarray(q)
    m = p > 1e-300
    return float((p[m] * np.log2(p[m] / q[m])).sum())
