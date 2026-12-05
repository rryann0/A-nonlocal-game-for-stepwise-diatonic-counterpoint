"""E4. The hardware-ready suite in exact (noiseless) simulation: what each circuit should return, and what it costs.

Writes results/e04_suite.csv, results/e04_summary_ideal.json, results/e04_pcset_spectra.csv, results/e04_entangled_vs_decohered.csv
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

from qharmony import noise, suite  # noqa: E402
from qharmony import states as st  # noqa: E402

pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200, "display.float_format", lambda x: f"{x:.4f}")

items = suite.build_suite()
ideal = {it.name: suite.ideal_distribution(it) for it in items}
summary, scores = suite.summarize(items, ideal)

rows = []
for it in items:
    compiled = noise.compile_with_measurement_map(it.circuit)
    key = {k: v for k, v in scores[it.name].items() if k != "p_k"}
    rows.append({
        "circuit": it.name, "group": it.group, "qubits": it.circuit.num_qubits,
        "cx_all_to_all": noise.two_qubit_gate_count(compiled), "depth": compiled[0].depth(),
        "ideal": "  ".join(f"{k}={v:.4f}" for k, v in key.items()),
    })
table = pd.DataFrame(rows)
table.to_csv(OUT / "e04_suite.csv", index=False)
print(f"== Suite: {len(items)} circuits ==")
print(table.to_string(index=False))

# ---- entangled voices against decohered voices: same notes, different Fourier statistics
rows = []
for rule, C in suite.Z4_RULES.items():
    n_ent, n_dec = ideal[f"z4_{rule}_note"], ideal[f"z4_{rule}_note_decohered"]
    f_ent, f_dec = ideal[f"z4_{rule}_fourier"], ideal[f"z4_{rule}_fourier_decohered"]
    psi = st.rule_state(st.interval_rule(C, 4))
    rows.append({
        "rule": rule, "intervals": C,
        "E_ebits": st.entanglement_entropy(psi),
        "I_note_bits": st.mutual_information(st.note_distribution(psi)),
        "tvd_note_statistics_entangled_vs_decohered": 0.5 * np.abs(n_ent - n_dec).sum(),
        "tvd_fourier_statistics_entangled_vs_decohered": 0.5 * np.abs(f_ent - f_dec).sum(),
        "W_entangled": summary[f"z4_{rule}_witness_W"],
        "W_decohered": summary[f"z4_{rule}_decohered_witness_W"],
        "W_bound_for_separable": 2.0,
    })
evd = pd.DataFrame(rows)
evd.to_csv(OUT / "e04_entangled_vs_decohered.csv", index=False)
print("\n== Entangled voices vs decohered voices on Z_4 (ideal) ==")
print(evd.to_string(index=False))

# ---- Fourier sampling of pitch-class sets: the measured histogram is the DFT power spectrum
rows = []
for name, C in suite.PCSETS.items():
    lam = st.schmidt_from_dft(C, 12)
    pk = scores[f"pcset_{name}"]["p_k"]
    rows.append({"set": name, "pcs": " ".join(map(str, C)), **{f"k{k}": pk[k] for k in range(12)},
                 "max_abs_diff_from_dft": float(np.abs(np.array(pk) - lam).max())})
spec = pd.DataFrame(rows)
spec.to_csv(OUT / "e04_pcset_spectra.csv", index=False)
print("\n== Fourier sampling of 12-TET pitch-class sets: P(k), k = 0..6 (k and 12-k are equal) ==")
print(spec[["set", "pcs"] + [f"k{k}" for k in range(7)] + ["max_abs_diff_from_dft"]].to_string(index=False))
z15 = np.array(scores["pcset_tetrachord_4Z15"]["p_k"])
z29 = np.array(scores["pcset_tetrachord_4Z29"]["p_k"])
print(f"\nZ-related tetrachords 4-Z15 and 4-Z29: max difference between their measured spectra = {np.abs(z15 - z29).max():.2e}")

(OUT / "e04_summary_ideal.json").write_text(json.dumps(summary, indent=2))
