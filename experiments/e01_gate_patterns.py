"""E1. Three common gate patterns: where is the entanglement, and does the measured output show it?

Every circuit here is built from scratch in qharmony/audit.py.

Part A  Hadamards, then permutation and diagonal gates: the output is exactly uniform whatever the entanglement
Part B  Hadamards, CZ on pairs, local rotations: correlations inside the pairs only, with the CZ-removed control
Part C  a controlled-rotation network: equal to a classical Bayesian network, and how far a final rotation layer
        moves the distribution away from it

Writes results/e01_patterns.csv, results/e01_pattern_a.json, results/e01_pattern_b.json, results/e01_pattern_c.json
"""

import json
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

from qiskit import QuantumCircuit  # noqa: E402
from qiskit.quantum_info import Statevector, state_fidelity  # noqa: E402

from qharmony import audit as au  # noqa: E402

pd.set_option("display.width", 250, "display.max_columns", 30, "display.float_format", lambda x: f"{x:.4g}")
rng = np.random.default_rng(7)

# ------------------------------------------------------------------------------------------ Part A
rows = []
for label, circ in [
    ("A: H, CNOT chain", au.cnot_chain(8)),
    ("A: H, Toffoli on triples", au.toffoli_layer(8)),
    ("A: H, CNOT chain, CRZ(pi/4) on pairs", au.cnot_chain_with_controlled_phases(8)),
    ("A: H, CZ chain (line graph state)", au.line_graph_state(8)),
]:
    rows.append(au.audit(circ, label))
partA = pd.DataFrame(rows)
print("== Part A: Hadamards, then permutation and diagonal gates (8 qubits) ==")
print(partA.drop(columns=["entangled_pairs"]).to_string(index=False))

# permutation gates only: the state stays |+>^n
plus_fidelity = []
for n in range(2, 11):
    ref = QuantumCircuit(n)
    ref.h(range(n))
    for circ in (au.cnot_chain(n), au.toffoli_layer(n)):
        plus_fidelity.append(float(state_fidelity(Statevector.from_instruction(ref), au.state_of(circ))))

# random members of the pattern: uniform output every time, entanglement anywhere from none to a lot
rand = []
for _ in range(300):
    circ = au.random_pattern_a(6, int(rng.integers(4, 30)), rng)
    sv = au.state_of(circ)
    p = sv.probabilities()
    rand.append((au.tvd(p, np.full_like(p, 1 / len(p))), max(au.chain_cut_entropies(sv))))
rand = np.array(rand)
pattern_a = {
    "min_fidelity_with_plus_state_permutation_gates_only_n_2_to_10": min(plus_fidelity),
    "random_circuits": int(len(rand)), "qubits": 6,
    "max_tvd_from_uniform": float(rand[:, 0].max()),
    "largest_cut_entropy_ebits_min_median_max": [float(rand[:, 1].min()), float(np.median(rand[:, 1])), float(rand[:, 1].max())],
    "fraction_entangled": float((rand[:, 1] > 1e-9).mean()),
}
print("\n" + json.dumps(pattern_a, indent=2))

# ------------------------------------------------------------------------------------------ Part B
thetas = rng.uniform(0, np.pi, 6)
phis = rng.uniform(0, 2 * np.pi, 6)
PAIRS = ((0, 1), (2, 3), (4, 5))
variants = {
    "B: H, CZ pairs, P and RY": au.cz_pairs_then_rotations(thetas, phis),
    "B: the same with a CNOT chain after the Hadamards": au.cz_pairs_then_rotations(thetas, phis, with_cnot_chain=True),
    "B: CZ removed (control)": au.cz_pairs_then_rotations(thetas, phis, with_cz=False),
    "B: no phases (P = 0)": au.cz_pairs_then_rotations(thetas, None),
}
rowsB = [au.audit(c, k) for k, c in variants.items()]
partB = pd.DataFrame(rowsB)
print("\n== Part B: six qubits, random angles (seed 7) ==")
print(partB.drop(columns=["entangled_pairs"]).to_string(index=False))
for r in rowsB:
    print(f"  entangled pairs in '{r['circuit']}': {r['entangled_pairs']}")

p_full = au.outcome_probabilities(variants["B: H, CZ pairs, P and RY"])
p_chain = au.outcome_probabilities(variants["B: the same with a CNOT chain after the Hadamards"])
p_nocz = au.outcome_probabilities(variants["B: CZ removed (control)"])
sv = au.state_of(variants["B: H, CZ pairs, P and RY"])
cuts = au.chain_cut_entropies(sv)
conc = au.concurrence_matrix(sv)
mi = au.bit_mutual_information(p_full)
others = [(i, j) for i in range(6) for j in range(i + 1, 6) if (i, j) not in PAIRS]

# closed form without phases: <z_i z_j> = -sin(theta_i + theta_j) inside a pair, every single bit uniform
max_formula_err = 0.0
for _ in range(200):
    th = rng.uniform(-np.pi, np.pi, 6)
    p = au.outcome_probabilities(au.cz_pairs_then_rotations(th, None))
    b = 1 - 2 * au.bits_table(6)  # bit 0 -> +1, bit 1 -> -1
    for i, j in PAIRS:
        max_formula_err = max(max_formula_err, abs(float(p @ (b[:, i] * b[:, j])) + np.sin(th[i] + th[j])))
    assert np.abs(p @ b).max() < 1e-12
pattern_b = {
    "angles_theta": thetas.round(6).tolist(),
    "angles_phi": phis.round(6).tolist(),
    "tvd_with_vs_without_cnot_chain": au.tvd(p_full, p_chain),
    "tvd_with_vs_without_cz": au.tvd(p_full, p_nocz),
    "control_tvd_from_independent_bits": au.tvd(p_nocz, au.product_of_marginals(p_nocz)),
    "chain_cut_entropies_ebits": [round(x, 9) for x in cuts],
    "concurrence_of_cz_pairs": [round(float(conc[i, j]), 9) for i, j in PAIRS],
    "max_concurrence_of_any_other_pair": float(max(conc[i, j] for i, j in others)),
    "bit_mutual_information_within_cz_pairs": [round(float(mi[i, j]), 6) for i, j in PAIRS],
    "max_bit_mutual_information_across_pairs": float(max(mi[i, j] for i, j in others)),
    "zz_correlation_formula_minus_sin_sum_max_error_over_200_random_angle_sets": max_formula_err,
}
print("\n" + json.dumps(pattern_b, indent=2))

# ------------------------------------------------------------------------------------------ Part C
steps = 3
parents = au.groove_parents(steps)
maxdev_bn = 0.0
trials = []
for trial in range(20):
    prob = {v: rng.uniform(0.05, 0.95, steps) for v in au.VOICES}
    lock = {k: rng.uniform(-1.5, 1.5) for k in ("kick_bass", "kick_snare", "snare_hat", "hat_stab", "stab_kick")}
    pq = au.outcome_probabilities(au.groove_like(prob, lock, steps, 1.0, 0.0))
    pb = au.groove_bayes_net(prob, lock, steps, 1.0)
    maxdev_bn = max(maxdev_bn, float(np.abs(pq - pb).max()))
    row = {"trial": trial, "projection_error_no_final_layer": au.tvd(pq, au.project_onto_dag(pq, parents))}
    for x in (0.25, 0.5, 1.0):
        pi = au.outcome_probabilities(au.groove_like(prob, lock, steps, 1.0, x))
        row[f"tvd_{x}"] = au.tvd(pi, pb)
        proj = au.project_onto_dag(pi, parents)
        row[f"tvd_best_{x}"] = au.tvd(pi, proj)
        row[f"kl_best_{x}"] = au.kl_bits(pi, proj)
    row["max_cut_entropy"] = max(au.chain_cut_entropies(au.state_of(au.groove_like(prob, lock, steps, 1.0, 0.0))))
    trials.append(row)
tv = pd.DataFrame(trials)
pattern_c = {
    "qubits": steps * 5, "random_parameter_sets": 20,
    "max_abs_probability_difference_circuit_vs_bayes_net_no_final_layer": maxdev_bn,
    "mean_max_cut_entropy_ebits_no_final_layer": float(tv["max_cut_entropy"].mean()),
    "tvd_from_bayes_net_at_final_layer_0.25_mean": float(tv["tvd_0.25"].mean()),
    "tvd_from_bayes_net_at_final_layer_0.5_mean": float(tv["tvd_0.5"].mean()),
    "tvd_from_bayes_net_at_final_layer_1.0_mean": float(tv["tvd_1.0"].mean()),
    "same_graph_projection_tvd_no_final_layer_max": float(tv["projection_error_no_final_layer"].max()),
    "same_graph_projection_tvd_at_0.25_mean": float(tv["tvd_best_0.25"].mean()),
    "same_graph_projection_tvd_at_0.5_mean": float(tv["tvd_best_0.5"].mean()),
    "same_graph_projection_tvd_at_1.0_mean": float(tv["tvd_best_1.0"].mean()),
    "same_graph_projection_tvd_at_1.0_min_max": [float(tv["tvd_best_1.0"].min()), float(tv["tvd_best_1.0"].max())],
    "same_graph_projection_kl_bits_at_1.0_mean": float(tv["kl_best_1.0"].mean()),
}
print("\n== Part C: controlled-rotation network, 3 steps (15 qubits), 20 random parameter sets ==")
print(json.dumps(pattern_c, indent=2))

for df in (partA, partB):
    df["entangled_pairs"] = df["entangled_pairs"].map(str)
pd.concat([partA, partB]).to_csv(OUT / "e01_patterns.csv", index=False)
(OUT / "e01_pattern_a.json").write_text(json.dumps(pattern_a, indent=2))
(OUT / "e01_pattern_b.json").write_text(json.dumps(pattern_b, indent=2))
(OUT / "e01_pattern_c.json").write_text(json.dumps(pattern_c, indent=2))
