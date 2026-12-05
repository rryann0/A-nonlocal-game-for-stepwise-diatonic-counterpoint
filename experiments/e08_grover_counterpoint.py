"""E8 (optional). Grover search for a rule-abiding counterpoint line: exact numbers, and why they show no speed-up.

The table sets Grover oracle calls beside the rule checks of dynamic programming. These are different units: one
oracle call evaluates every rule of a whole line, coherently. Dynamic programming counts all valid lines (it returns
the count and its number of rule checks; a line, or a uniformly random one, follows from the same table with
back-pointers, and listing all M lines takes output proportional to L M). The gate-level oracle below is a truth
table built from the already computed list of valid lines, and the iteration count uses the known M. So this is the
cost of unstructured search over this encoding, next to a structured classical method that is exponentially cheaper;
no end-to-end quantum speed-up is shown or claimed, and nothing here bounds a structured quantum algorithm.

Writes results/e08_grover.csv, results/e08_grover_circuits.json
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

from qharmony import counterpoint as cp  # noqa: E402
from qharmony import grover as gr  # noqa: E402

fs = cp.FirstSpecies(cp.diatonic(60, 72), cp.diatonic(60, 72))
CANTUS = [60, 62, 65, 64, 62, 60, 62, 60]  # C D F E D C D C: steps and thirds only, low enough to leave room above
K = len(fs.upper)

rows = []
for L in range(2, len(CANTUS) + 1):
    cantus = CANTUS[:L]
    M, checks = gr.count_by_dynamic_programming(fs, cantus)
    N = K**L
    g = gr.grover_numbers(N, M)
    row = {"L": L, "qubits": 3 * L, "N_candidates": N, "M_valid": M,
           "classical_random_tests_mean": N / M if M else np.inf,
           "grover_oracle_calls": g["iterations"], "grover_success": g["success"],
           "dynamic_programming_rule_checks": checks}
    if L <= 5:
        row["M_valid_brute_force"] = len(gr.valid_upper_lines(fs, cantus))
    rows.append(row)
table = pd.DataFrame(rows)
table.to_csv(OUT / "e08_grover.csv", index=False)
pd.set_option("display.width", 220, "display.max_columns", 20, "display.float_format", lambda x: f"{x:.4g}")
print("== Finding an upper line above the cantus C D F E D C D C (8 candidate notes per step) ==")
print(table.to_string(index=False))
assert all(r["M_valid"] == r["M_valid_brute_force"] for r in rows if "M_valid_brute_force" in r)

# gate-level check for the two smallest instances: simulated success equals the formula; cost of a truth-table oracle
circuits = {}
for L in (2, 3):
    cantus = CANTUS[:L]
    lines = gr.valid_upper_lines(fs, cantus)
    marked = [sum(v << (3 * t) for t, v in enumerate(line)) for line in lines]
    g = gr.grover_numbers(K**L, len(marked))
    qc = gr.grover_circuit(3 * L, marked, g["iterations"])
    one = gr.grover_circuit(3 * L, marked, 1)
    circuits[f"L={L}"] = {
        "qubits": 3 * L, "valid_lines": len(marked), "iterations": g["iterations"],
        "success_formula": g["success"], "success_simulated": gr.simulated_success(qc, marked),
        "cx_per_iteration_truth_table_oracle": gr.cx_count(one),
        "cx_total": gr.cx_count(qc),
    }
(OUT / "e08_grover_circuits.json").write_text(json.dumps(circuits, indent=2))
print("\n== Gate-level instances (statevector simulation; CX counts for all-to-all connectivity) ==")
print(json.dumps(circuits, indent=2))
