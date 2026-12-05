"""E3. First-species counterpoint as a rule state: exact counts, rule satisfaction, entanglement across cuts.

Writes results/e03_counts.csv, results/e03_cuts.csv, results/e03_checks.json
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
from qharmony import states as st  # noqa: E402

CONFIGS = {
    "compact (C4-C5, 8 notes per voice, 3 qubits per note)": (cp.diatonic(60, 72), cp.diatonic(60, 72)),
    "wide (C3-C5, 15 notes per voice, 4 qubits per note)": (cp.diatonic(48, 72), cp.diatonic(48, 72)),
}
INTERVAL_NAMES = {0: "octave", 3: "minor third", 4: "major third", 7: "fifth", 8: "minor sixth", 9: "major sixth"}

count_rows, cut_rows, checks = [], [], {}
for name, (lower, upper) in CONFIGS.items():
    fs = cp.FirstSpecies(lower, upper)
    n = len(fs.verticals)
    kinds = {}
    for l, u in fs.verticals:
        kinds[INTERVAL_NAMES[(u - l) % 12]] = kinds.get(INTERVAL_NAMES[(u - l) % 12], 0) + 1
    print(f"\n=== {name} ===")
    print(f"valid verticals: {n} of {len(lower) * len(upper)} pairs   {kinds}")
    print(f"allowed transitions: {int(fs.T.sum())} of {n * n}   growth rate per step: {fs.growth_rate():.4f}")

    # ---- vertical rule alone (L = 1): the harmonic relation between the voices
    M = st.relation(lower, upper, fs.vertical_ok)
    s1 = st.summary(M)
    print(f"vertical rule state: rank {s1['schmidt_rank']}, E = {s1['E_ebits']:.4f} ebits, "
          f"I_note = {s1['I_note_bits']:.4f} bits, rectangle = {s1['rectangle']}")

    # ---- counts
    for L in range(1, 11):
        Z = fs.count(L)
        count_rows.append({"config": name.split(" (")[0], "L": L, "valid_passages": Z,
                           "fraction_of_all_note_strings": cp.all_pairs_fraction(fs, L)})

    # ---- voice | voice cut (whole lower line against whole upper line)
    max_L = 4 if n < 20 else 3
    for L in range(1, max_L + 1):
        spec = fs.voice_cut_spectrum(L)
        E = st.shannon(spec)
        I = fs.line_mutual_information(L)
        cut_rows.append({"config": name.split(" (")[0], "cut": "voice|voice", "L": L, "position": "",
                         "schmidt_rank": int((spec > 1e-12).sum()), "E_ebits": E, "I_measured_bits": I, "gap_bits": E - I})

    # ---- time cut in the middle of the passage
    for L in (2, 4, 8, 16, 32):
        spec = fs.time_cut_spectrum(L, L // 2)
        cut_rows.append({"config": name.split(" (")[0], "cut": "past|future", "L": L, "position": L // 2,
                         "schmidt_rank": int((spec > 1e-12).sum()), "E_ebits": st.shannon(spec),
                         "I_measured_bits": np.nan, "gap_bits": np.nan})

    # ---- rule satisfaction: exact over the whole support, and by sampling a longer passage
    key = name.split(" (")[0]
    L_exact = 4 if n < 20 else 3
    n_support = n_bad = 0
    for p in fs.passages(L_exact):
        lo = [fs.verticals[i][0] for i in p]
        up = [fs.verticals[i][1] for i in p]
        n_support += 1
        n_bad += bool(cp.violations(lo, up))
    rng = np.random.default_rng(20261203)
    samples = fs.sample(8, rng, size=20000)
    bad_samples = sum(bool(cp.violations([fs.verticals[i][0] for i in p], [fs.verticals[i][1] for i in p])) for p in samples)
    # control: uniformly random note strings almost never satisfy the rules
    rand_ok = 0
    for _ in range(20000):
        lo = rng.choice(lower, 8).tolist()
        up = rng.choice(upper, 8).tolist()
        rand_ok += not cp.violations(lo, up)

    # ---- the note-basis statistics are those of a classical Markov chain whose transition probabilities depend on the
    #      number of steps left (backward counting): exact comparison at L = 3
    L3 = 3
    r = [np.ones(n)]
    for _ in range(L3 - 1):
        r.append(fs.T @ r[-1])
    r = r[::-1]
    Z3 = fs.count(L3)
    tvd = 0.0
    for p in fs.passages(L3):
        pm = r[0][p[0]] / r[0].sum()
        for t in range(1, L3):
            w = fs.T[p[t - 1]] * r[t]
            pm *= w[p[t]] / w.sum()
        tvd += abs(pm - 1.0 / Z3)
    checks[key] = {
        "verticals": n, "transitions": int(fs.T.sum()), "growth_rate": fs.growth_rate(),
        f"support_size_L{L_exact}": n_support, f"support_violations_L{L_exact}": n_bad,
        "sampled_passages_L8": len(samples), "sampled_violations_L8": int(bad_samples),
        "random_note_strings_L8_valid_of_20000": int(rand_ok),
        "markov_chain_vs_rule_state_TVD_L3": tvd / 2,
        "voice_cut_growth_lower_bound_bits_per_step": fs.bulk_conditional_information(),
        "voice_cut_growth_upper_bound_bits_per_step": float(np.log2(len(lower))),
        "vertical_rule": {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in s1.items()},
    }

counts = pd.DataFrame(count_rows)
cuts = pd.DataFrame(cut_rows)
counts.to_csv(OUT / "e03_counts.csv", index=False)
cuts.round(6).to_csv(OUT / "e03_cuts.csv", index=False)
(OUT / "e03_checks.json").write_text(json.dumps(checks, indent=2, default=str))

pd.set_option("display.width", 220, "display.max_columns", 20, "display.float_format", lambda x: f"{x:.6g}")
print("\n== Number of valid passages ==")
print(counts.pivot(index="L", columns="config", values="valid_passages").to_string())
print("\n== Fraction of all note strings that are valid ==")
print(counts.pivot(index="L", columns="config", values="fraction_of_all_note_strings").to_string())
print("\n== Entanglement across cuts ==")
print(cuts.to_string(index=False))
print("\n== Checks ==")
print(json.dumps(checks, indent=2, default=str))
