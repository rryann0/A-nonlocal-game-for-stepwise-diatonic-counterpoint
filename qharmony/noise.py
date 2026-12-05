"""Noise: exact noisy output distributions, readout error, and thresholds.

Error rates are quoted the way device calibrations quote them, as average gate infidelity e.
A depolarizing channel rho -> (1 - lam) rho + lam I/d has average infidelity lam (d - 1) / d, so the
simulator is given lam = e d / (d - 1): lam = 4e/3 for two-qubit gates and 2e for one-qubit gates.
RZ gates are virtual on superconducting hardware and are left noiseless.
"""

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error

BASIS = ("cx", "rz", "sx", "x")


def depolarizing_model(e2, e1=None):
    """Depolarizing noise after every CX (infidelity e2) and every SX or X (infidelity e1, default e2 / 10)."""
    e1 = e2 / 10 if e1 is None else e1
    model = NoiseModel()
    if e2 > 0:
        model.add_all_qubit_quantum_error(depolarizing_error(min(1.0, 4 * e2 / 3), 2), ["cx"])
    if e1 > 0:
        model.add_all_qubit_quantum_error(depolarizing_error(min(1.0, 2 * e1), 1), ["sx", "x"])
    return model


def compile_with_measurement_map(circ, seed=11):
    """Compile a circuit that ends in measurements; return (gates-only circuit, {clbit index: qubit index}).

    The measurements stay in during compilation so that any qubit permutation the compiler introduces
    (for example by dropping the swaps at the end of a Fourier transform) is carried into the map.
    """
    t = transpile(circ, basis_gates=list(BASIS), optimization_level=3, seed_transpiler=seed)
    work = QuantumCircuit(t.num_qubits)
    meas = {}
    for inst in t.data:
        name = inst.operation.name
        qs = [t.find_bit(q).index for q in inst.qubits]
        if name == "measure":
            if qs[0] in meas.values():
                raise ValueError("a qubit is measured twice")
            meas[t.find_bit(inst.clbits[0]).index] = qs[0]
        elif name != "barrier":
            if any(q in meas.values() for q in qs):
                raise ValueError("gate after a measurement: only terminal measurements are supported")
            work.append(inst.operation, qs)
    return work, meas


def qubit_to_clbit_distribution(probs, meas, n_clbits):
    """Distribution over the classical bits (index = sum_c bit_c 2^c) from a distribution over qubits."""
    idx = np.arange(len(probs))
    out_index = np.zeros(len(probs), dtype=np.int64)
    for c, q in meas.items():
        out_index |= ((idx >> q) & 1) << c
    dist = np.zeros(2**n_clbits)
    np.add.at(dist, out_index, probs)
    return dist


def exact_distribution(circ, e2=0.0, e1=None, readout=0.0, seed=11, compiled=None):
    """Exact distribution over the classical bits of `circ` (no shot noise).

    Gate noise: depolarizing with average infidelity e2 per CX and e1 (default e2 / 10) per SX or X.
    Readout: every reported bit flips with probability `readout`.
    Pass `compiled` (the result of compile_with_measurement_map) to avoid recompiling in a sweep.
    """
    work, meas = compiled if compiled is not None else compile_with_measurement_map(circ, seed)
    run = work.copy()
    run.save_probabilities()
    if e2 > 0 or (e1 or 0) > 0:
        sim = AerSimulator(method="density_matrix", noise_model=depolarizing_model(e2, e1))
    else:
        sim = AerSimulator(method="statevector")
    res = sim.run(run, shots=1).result()
    probs = np.asarray(res.data(0)["probabilities"], dtype=float)
    dist = qubit_to_clbit_distribution(probs, meas, circ.num_clbits)
    return apply_readout_flip(dist, readout)


def apply_readout_flip(dist, r):
    """Each reported bit is wrong with probability r, independently."""
    if r <= 0:
        return dist
    n = int(np.log2(len(dist)))
    p = dist.reshape([2] * n)
    for ax in range(n):
        p = (1 - r) * p + r * np.flip(p, axis=ax)
    return p.reshape(-1)


def two_qubit_gate_count(compiled):
    work = compiled[0] if isinstance(compiled, tuple) else compiled
    return int(sum(1 for inst in work.data if inst.operation.num_qubits == 2))


def rule_satisfaction(P, M):
    """Probability that a measured pair of notes obeys the rule."""
    return float((np.asarray(P) * (np.asarray(M) > 0)).sum())


def tvd(P, Q):
    return 0.5 * float(np.abs(np.asarray(P) - np.asarray(Q)).sum())


def threshold(margin, lo=0.0, hi=0.3, iters=40):
    """Largest error rate at which margin(e) > 0, for a margin that decreases with e (bisection)."""
    if margin(lo) <= 0:
        return 0.0
    if margin(hi) > 0:
        return hi
    for _ in range(iters):
        mid = (lo + hi) / 2
        if margin(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo
