"""E6. Effect of noise: exact noisy distributions for the whole suite, and the error rate each claim survives.

Two one-parameter noise families, both indexed by the two-qubit gate error e2 (average infidelity per CX):
  gates only     depolarizing e2 on CX, e2/10 on SX and X, perfect readout
  device-like    the same, plus every reported bit flipped with probability 5 * e2
                 (readout error is about four to five times the two-qubit error on the Heron snapshots)
Circuits are compiled to CX/RZ/SX/X with all-to-all connectivity, so these are best-case gate counts;
E7 repeats the suite with real device layouts.

Every number is a crossing along one of these two lines through a larger space of noise models: at the tabulated
error rate the quantity equals its bound, and the claim needs an error rate below it. They are properties of these
compiled circuits under this model, not of any device.

For the entanglement witness two crossings are given. The certificate that hardware/analyze_run.py issues bounds each
conditional entropy by the fraction of shots outside the outcomes the rule predicts (states.fano_bound); with unlimited
shots it succeeds up to the first crossing ("certificate"). The conditional entropies themselves cross the bound
later ("entropies"): between the two, the state still violates the entropic inequality, but this certificate cannot
show it.

Writes results/e06_noise_sweep.csv, results/e06_thresholds.csv
"""

import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

from qharmony import noise, suite  # noqa: E402

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200, "display.float_format", lambda x: f"{x:.4f}")

items = suite.build_suite()
by_name = {it.name: it for it in items}
compiled = {it.name: noise.compile_with_measurement_map(it.circuit) for it in items}
cx = {name: noise.two_qubit_gate_count(c) for name, c in compiled.items()}
FAMILIES = {"gates only": 0.0, "device-like": 5.0}  # readout error as a multiple of e2
GRID = [0.0, 0.0005, 0.001, 0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05]


def summary_at(e2, ratio, names=None):
    names = list(by_name) if names is None else names
    dists = {n: noise.exact_distribution(by_name[n].circuit, e2=e2, readout=min(0.5, ratio * e2), compiled=compiled[n]) for n in names}
    sub = [by_name[n] for n in names]
    return suite.summarize(sub, dists)[0]


t0 = time.time()
rows = []
for fam, ratio in FAMILIES.items():
    for e2 in GRID:
        s = summary_at(e2, ratio)
        rows.append({"family": fam, "e2": e2, "readout": ratio * e2, **s})
sweep = pd.DataFrame(rows)
sweep.to_csv(OUT / "e06_noise_sweep.csv", index=False)
print(f"sweep: {len(sweep)} noise settings x {len(items)} circuits in {time.time() - t0:.0f} s")

show = ["family", "e2", "chsh_S", "magic_mean_win", "step_generic_win", "step_cmajor_inherited_win", "step_cmajor_win", "z4_imperfect_rule_satisfaction",
        "z4_imperfect_witness_W", "z4_imperfect_witness_fano", "z8_third_or_sixth_or_unison_witness_fano", "tet12_consonances_rule_satisfaction",
        "tet12_consonances_witness_W_postselected", "tet12_consonances_witness_fano_postselected", "species_rule_satisfaction"]
short = sweep[show].rename(columns={
    "chsh_S": "CHSH S", "magic_mean_win": "magic win", "step_generic_win": "step generic", "step_cmajor_inherited_win": "C major (inherited)",
    "step_cmajor_win": "C major (optimised)", "z4_imperfect_rule_satisfaction": "Z4 imp. rule",
    "z4_imperfect_witness_W": "Z4 imp. W(<2)", "z4_imperfect_witness_fano": "Z4 imp. cert.(<2)",
    "z8_third_or_sixth_or_unison_witness_fano": "Z8 cert.(<3)", "tet12_consonances_rule_satisfaction": "12T cons. rule",
    "tet12_consonances_witness_W_postselected": "12T W(<3.585)", "tet12_consonances_witness_fano_postselected": "12T cert.(<3.585)",
    "species_rule_satisfaction": "species rule"})
print(short.to_string(index=False))

# ---------------------------------------------------------------- thresholds by bisection
CLAIMS = []  # (label, circuit names, margin function of the summary, second margin function or None)
CLAIMS.append(("CHSH game beats the classical bound (S > 2)", [n for n in by_name if n.startswith("chsh")], lambda s: s["chsh_S"] - 2, None))
CLAIMS.append(("magic square beats the classical bound (win > 8/9)", [n for n in by_name if n.startswith("magic")], lambda s: s["magic_mean_win"] - 8 / 9, None))
for game, label in (("generic", "generic intervals"), ("cmajor", "C major, optimised measurements")):
    names = [n for n in by_name if n.startswith(f"step_{game}_")]
    bound = by_name[names[0]].meta["classical_bound"]
    CLAIMS.append((f"stepwise counterpoint game, {label}, beats the classical bound (win > {round(bound * len(names))}/{len(names)})", names,
                   lambda s, k=f"step_{game}_win", b=bound: s[k] - b, None))
    if game == "generic":
        CLAIMS.append(("stepwise counterpoint game, C major, measurements of the generic game, beats the classical bound (win > 23/27)", names,
                       lambda s: s["step_cmajor_inherited_win"] - 23 / 27, None))
for prefix, rules, n in (("z4", suite.Z4_RULES, 2), ("z8", suite.Z8_RULES, 3)):
    for rule in rules:
        names = [f"{prefix}_{rule}_note", f"{prefix}_{rule}_fourier"]
        CLAIMS.append((f"{prefix} {rule}: witness certifies entanglement (W < {n})", names,
                       lambda s, k=f"{prefix}_{rule}_witness_fano", b=n: b - s[k], lambda s, k=f"{prefix}_{rule}_witness_W", b=n: b - s[k]))
for rule in suite.TET12_RULES:
    names = [f"tet12_{rule}_note", f"tet12_{rule}_fourier"]
    CLAIMS.append((f"tet12 {rule}: witness certifies entanglement (W < log2 12, post-selected, common-filter assumption)", names,
                   lambda s, k=f"tet12_{rule}_witness_fano_postselected": np.log2(12) - s[k],
                   lambda s, k=f"tet12_{rule}_witness_W_postselected": np.log2(12) - s[k]))

t0 = time.time()
trows = []
for label, names, margin, entropy_margin in CLAIMS:
    row = {"claim": label, "circuits": len(names), "max_cx": max(cx[n] for n in names)}
    for fam, ratio in FAMILIES.items():
        hi = 0.3 if ratio == 0 else 0.5 / ratio  # in the device-like family the readout flip probability reaches 1/2 at e2 = 0.1
        row[f"max_e2_{fam.replace(' ', '_')}"] = noise.threshold(lambda e: margin(summary_at(e, ratio, names)), 0.0, hi, iters=22)
    for fam, ratio in FAMILIES.items():
        hi = 0.3 if ratio == 0 else 0.5 / ratio
        row[f"entropy_crossing_{fam.replace(' ', '_')}"] = (
            noise.threshold(lambda e: entropy_margin(summary_at(e, ratio, names)), 0.0, hi, iters=22) if entropy_margin else float("nan"))
    trows.append(row)
thr = pd.DataFrame(trows)
thr.to_csv(OUT / "e06_thresholds.csv", index=False)
print(f"\n== Two-qubit error rate at which each quantity crosses its bound; the claim needs less ({time.time() - t0:.0f} s) ==")
pd.set_option("display.float_format", lambda x: f"{x:.5f}", "display.max_colwidth", 90)
print(thr.to_string(index=False))

# the decohered controls must never certify, at any noise level
worst = min(sweep[f"z4_{rule}_decohered_witness_W"].min() for rule in suite.Z4_RULES)
worst_cert = min(sweep[f"z4_{rule}_decohered_witness_fano"].min() for rule in suite.Z4_RULES)
print(f"\nsmallest value of any decohered control over the whole sweep: entropies {worst:.4f}, certificate statistic {worst_cert:.4f} "
      f"(bound for separable states: 2)")
(OUT / "e06_meta.json").write_text(json.dumps({"grid": GRID, "families": FAMILIES, "cx_counts": cx,
                                               "min_decohered_witness": float(worst), "min_decohered_certificate_statistic": float(worst_cert)}, indent=2))
