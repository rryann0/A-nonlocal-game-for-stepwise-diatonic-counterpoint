"""Optional analysis task: find a counterpoint line that satisfies every rule, by Grover search, with honest accounting.

The task: given a fixed lower line (cantus firmus) of length L, find an upper line over K candidate notes per step
such that every first-species rule holds. The unstructured search space has N = K^L candidates, M of them valid.

Three ways to solve it
  classical, unstructured   test random candidates: N / M tests on average
  Grover                    about (pi / 4) sqrt(N / M) oracle calls, success probability sin^2((2k + 1) theta)
  classical, structured     dynamic programming over time steps: about L K^2 rule checks, and it returns ALL solutions

The rules only couple neighbouring time steps, so the structured classical method is exponentially cheaper than
either unstructured method. Grover's quadratic speed-up is relative to unstructured search only; no speed-up over
the best classical method is claimed or exists here.
"""

from itertools import product

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import DiagonalGate
from qiskit.quantum_info import Statevector


def valid_upper_lines(fs, cantus):
    """Brute force: every upper line (tuple of indices into fs.upper) valid against the fixed lower line."""
    L, K = len(cantus), len(fs.upper)
    out = []
    for line in product(range(K), repeat=L):
        ok = all(fs.vertical_ok(cantus[t], fs.upper[line[t]]) for t in range(L))
        ok = ok and all(fs.transition_ok((cantus[t], fs.upper[line[t]]), (cantus[t + 1], fs.upper[line[t + 1]])) for t in range(L - 1))
        if ok:
            out.append(line)
    return out


def count_by_dynamic_programming(fs, cantus):
    """Number of valid upper lines, and the number of rule checks used (the classical structured cost)."""
    L, K = len(cantus), len(fs.upper)
    checks = K
    ways = np.array([1 if fs.vertical_ok(cantus[0], u) else 0 for u in fs.upper], dtype=object)
    for t in range(1, L):
        new = np.zeros(K, dtype=object)
        for j, u2 in enumerate(fs.upper):
            checks += 1
            if not fs.vertical_ok(cantus[t], u2):
                continue
            for i, u1 in enumerate(fs.upper):
                if ways[i]:
                    checks += 1
                    if fs.transition_ok((cantus[t - 1], u1), (cantus[t], u2)):
                        new[j] += ways[i]
        ways = new
    return int(ways.sum()), int(checks)


def grover_numbers(N, M):
    """Optimal iteration count and success probability for M marked items among N."""
    if M == 0:
        return {"iterations": 0, "success": 0.0}
    theta = np.arcsin(np.sqrt(M / N))
    k = int(np.floor(np.pi / (4 * theta)))
    return {"iterations": k, "success": float(np.sin((2 * k + 1) * theta) ** 2)}


def grover_circuit(n, marked, iterations):
    """Textbook Grover circuit on n qubits with a truth-table phase oracle for the marked basis states."""
    phases = np.ones(2**n)
    phases[list(marked)] = -1
    zero = np.ones(2**n)
    zero[0] = -1
    qc = QuantumCircuit(n)
    qc.h(range(n))
    for _ in range(iterations):
        qc.append(DiagonalGate(phases.tolist()), range(n))  # oracle: flip the sign of valid lines
        qc.h(range(n))
        qc.append(DiagonalGate(zero.tolist()), range(n))    # reflection about the uniform superposition
        qc.h(range(n))
    return qc


def simulated_success(qc, marked):
    p = Statevector.from_instruction(qc).probabilities()
    return float(p[list(marked)].sum())


def cx_count(qc, seed=11):
    t = transpile(qc, basis_gates=["cx", "rz", "sx", "x"], optimization_level=1, seed_transpiler=seed)
    return int(t.count_ops().get("cx", 0))
