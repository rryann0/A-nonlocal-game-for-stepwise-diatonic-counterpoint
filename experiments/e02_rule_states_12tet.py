"""E2. Interval rules in 12-TET as entangled states: exact tables and exhaustive checks.

Writes results/e02_rules_12tet.csv, results/e02_all_interval_sets.csv, results/e02_checks.json
"""

import json
import pathlib
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

from qharmony import pcsets as pc  # noqa: E402
from qharmony import states as st  # noqa: E402

N = 12

# ---------------------------------------------------------------- 1. named rules
rows = []
for name, C in pc.RULES_12TET.items():
    M = st.interval_rule(C, N)
    s = st.summary(M)
    psi = st.rule_state(M)
    lam = st.schmidt_from_dft(C, N)
    rows.append({
        "rule": name,
        "intervals": " ".join(map(str, C)),
        "size": len(C),
        "ic_vector": "".join(map(str, pc.interval_class_vector(C, N))),
        "schmidt_rank": s["schmidt_rank"],
        "E_ebits": round(s["E_ebits"], 4),
        "S2_ebits": round(s["S2_ebits"], 4),
        "I_note_bits": round(s["I_note_bits"], 4),
        "gap_bits": round(s["gap_bits"], 4),
        "fourier_entropy_nonzero_frequencies_bits": round(st.nonzero_frequency_fourier_entropy(C, N), 6),
        # visibility at which W crosses its bound; the certificate needs more. nan: W never goes below the bound.
        "witness_min_visibility": round(st.witness_threshold(psi), 4),
        "fourier_spectrum_k0_to_6": " ".join(f"{x:.3f}" for x in lam[:7]),
    })
named = pd.DataFrame(rows)
named.to_csv(OUT / "e02_rules_12tet.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 20, "display.max_colwidth", 60)
print("== Named 12-TET interval rules ==")
print(named.drop(columns=["fourier_spectrum_k0_to_6"]).to_string(index=False))
print()
print(named[["rule", "fourier_spectrum_k0_to_6"]].to_string(index=False))

# ---------------------------------------------------------------- 2. exhaustive checks over all 4095 interval sets
max_dft_err = max_r2_err = max_anticorr_err = max_note_dependence_err = max_fourier_entropy_identity_err = 0.0
n_proper = 0
rank_mismatch = holevo_violations = bound_violations = 0
lower_equality_mismatch = upper_equality_mismatch = 0
n_cosets = n_difference_sets = 0
product_sets, maximal_sets = [], []
records = []
for C in pc.all_pcsets(N):
    M = st.interval_rule(C, N)
    psi = st.rule_state(M)
    lam_svd = np.sort(st.schmidt(psi))[::-1]
    lam_dft = np.sort(st.schmidt_from_dft(C, N))[::-1]
    max_dft_err = max(max_dft_err, float(np.abs(lam_svd - lam_dft).max()))
    max_r2_err = max(max_r2_err, abs(st.renyi2_entropy(psi) - st.renyi2_from_interval_function(C, N)))
    if st.schmidt_rank(psi) != np.linalg.matrix_rank(M):
        rank_mismatch += 1
    E = st.shannon(lam_dft)
    if 0 < len(C) < N:      # E as an affine function of the published Fourier entropy of the set (Amiot 2020)
        p_dc = len(C) / N
        identity = st.shannon([p_dc, 1 - p_dc]) + (1 - p_dc) * st.nonzero_frequency_fourier_entropy(C, N)
        max_fourier_entropy_identity_err = max(max_fourier_entropy_identity_err, abs(E - identity))
        n_proper += 1
    I = st.mutual_information(st.note_distribution(psi))
    if I > E + 1e-9:
        holevo_violations += 1
    lo, hi = st.interval_rule_entropy_bounds(N, len(C))
    max_note_dependence_err = max(max_note_dependence_err, abs(I - lo))
    bound_violations += not (lo - 1e-9 <= E <= hi + 1e-9)
    lower_equality_mismatch += (abs(E - lo) < 1e-9) != pc.is_coset(C, N)
    upper_equality_mismatch += (abs(E - hi) < 1e-9) != pc.is_difference_set(C, N)
    n_cosets += pc.is_coset(C, N)
    n_difference_sets += pc.is_difference_set(C, N)
    Pf = st.fourier_distribution(psi)
    anti = sum(Pf[k, (-k) % N] for k in range(N))
    max_anticorr_err = max(max_anticorr_err, abs(1 - anti))
    if E < 1e-9:
        product_sets.append(C)
    if abs(E - np.log2(N)) < 1e-9:
        maximal_sets.append(C)
    records.append({"C": C, "size": len(C), "E": E, "I": I, "icv": pc.interval_class_vector(C, N),
                    "ti_class": pc.set_class(C, N, True), "spectrum": tuple(np.round(lam_dft, 9))})
allsets = pd.DataFrame(records)

# ---------------------------------------------------------------- 3. set classes, Z-relation, LU classes
classes = allsets.groupby("ti_class").first().reset_index()
by_icv = defaultdict(list)
for _, r in classes.iterrows():
    by_icv[(r["size"], r["icv"])].append(r["ti_class"])
z_groups = {k: v for k, v in by_icv.items() if len(v) > 1}
z_pairs_by_size = defaultdict(int)
z_spectrum_equal = True
for (size, icv), members in z_groups.items():
    z_pairs_by_size[size] += len(members) * (len(members) - 1) // 2
    spectra = {classes.loc[classes.ti_class == m, "spectrum"].iloc[0] for m in members}
    z_spectrum_equal &= len(spectra) == 1
n_ti = len(classes)
n_icv = len(by_icv)
n_lu = classes["spectrum"].nunique()

# classes that share a sorted spectrum without sharing an interval vector (e.g. related by M5)
by_spec = defaultdict(set)
for _, r in classes.iterrows():
    by_spec[r["spectrum"]].add((r["size"], r["icv"]))
lu_merges_beyond_icv = sum(1 for v in by_spec.values() if len(v) > 1)
m5_explains = 0
for spec, group in by_spec.items():
    if len(group) > 1:
        reps = [classes.loc[(classes["spectrum"] == spec)].ti_class.tolist()]
        reps = reps[0]
        m5 = {pc.set_class(pc.multiply(r, 5, N), N, True) for r in reps}
        if m5 & set(reps) and all(pc.set_class(pc.multiply(r, 5, N), N, True) in reps for r in reps):
            m5_explains += 1

# ---------------------------------------------------------------- 4. extremes per cardinality
ext_rows = []
for size, g in classes.groupby("size"):
    hi, lo = g.loc[g.E.idxmax()], g.loc[g.E.idxmin()]
    ext_rows.append({
        "size": size, "n_classes": len(g),
        "max_E": round(hi.E, 4), "argmax": " ".join(map(str, hi.ti_class)), "argmax_icv": "".join(map(str, hi.icv)),
        "n_at_max": int((np.abs(g.E - hi.E) < 1e-9).sum()),
        "min_E": round(lo.E, 4), "argmin": " ".join(map(str, lo.ti_class)),
        "I_note": round(float(np.log2(N / size)), 4),
        "upper_bound": round(st.interval_rule_entropy_bounds(N, size)[1], 4),
    })
extremes = pd.DataFrame(ext_rows)
print("\n== Extremes of entanglement entropy by cardinality (T/I set classes) ==")
print(extremes.to_string(index=False))

out = allsets.copy()
out["C"] = out["C"].map(lambda c: " ".join(map(str, c)))
out["icv"] = out["icv"].map(lambda v: "".join(map(str, v)))
out["ti_class"] = out["ti_class"].map(lambda c: " ".join(map(str, c)))
out.drop(columns=["spectrum"]).round(6).to_csv(OUT / "e02_all_interval_sets.csv", index=False)
extremes.to_csv(OUT / "e02_extremes_by_cardinality.csv", index=False)

# ---------------------------------------------------------------- 5. the upper bound is reached in other equal temperaments
other = []
for n_tet, D in ((7, (1, 2, 4)), (13, (0, 1, 3, 9)), (19, (1, 4, 5, 6, 7, 9, 11, 16, 17)), (31, (1, 5, 11, 24, 25, 27))):
    E_D = st.entanglement_entropy(st.rule_state(st.interval_rule(D, n_tet)))
    other.append({"N": n_tet, "interval_set": " ".join(map(str, D)), "is_difference_set": pc.is_difference_set(D, n_tet),
                  "E_ebits": round(E_D, 6), "upper_bound": round(st.interval_rule_entropy_bounds(n_tet, len(D))[1], 6),
                  "lower_bound_I": round(st.interval_rule_entropy_bounds(n_tet, len(D))[0], 6)})
other = pd.DataFrame(other)
other.to_csv(OUT / "e02_difference_sets_other_temperaments.csv", index=False)
print("\n== Difference sets in other equal temperaments reach the upper bound ==")
print(other.to_string(index=False))

checks = {
    "n_interval_sets_checked": len(allsets),
    "note_dependence_is_log2_N_over_size_max_error": max_note_dependence_err,
    "entropy_outside_the_two_bounds": int(bound_violations),
    "lower_bound_reached_exactly_by_cosets_mismatches": int(lower_equality_mismatch),
    "upper_bound_reached_exactly_by_difference_sets_mismatches": int(upper_equality_mismatch),
    "n_cosets_of_subgroups": int(n_cosets),
    "n_difference_sets": int(n_difference_sets),
    "prop4_max_abs_error_schmidt_vs_dft": max_dft_err,
    "n_proper_subsets_checked_against_fourier_entropy": n_proper,
    "E_equals_h_plus_scaled_fourier_entropy_max_abs_error": max_fourier_entropy_identity_err,
    "renyi2_formula_max_abs_error": max_r2_err,
    "schmidt_rank_vs_matrix_rank_mismatches": rank_mismatch,
    "holevo_violations_I_gt_E": holevo_violations,
    "fourier_anticorrelation_max_error": max_anticorr_err,
    "product_state_sets": [list(c) for c in product_sets],
    "n_maximally_entangled_sets": len(maximal_sets),
    "maximally_entangled_sizes": sorted({len(c) for c in maximal_sets}),
    "n_TI_set_classes": n_ti,
    "n_distinct_interval_class_vectors": n_icv,
    "z_related_pairs_by_cardinality": dict(sorted(z_pairs_by_size.items())),
    "z_related_pairs_total": int(sum(z_pairs_by_size.values())),
    "z_related_classes_have_equal_schmidt_spectra": bool(z_spectrum_equal),
    "n_distinct_sorted_schmidt_spectra": int(n_lu),
    "spectra_shared_by_different_interval_vectors": int(lu_merges_beyond_icv),
    "of_which_closed_under_M5": int(m5_explains),
}
(OUT / "e02_checks.json").write_text(json.dumps(checks, indent=2))
print("\n== Exhaustive checks ==")
print(json.dumps(checks, indent=2))
