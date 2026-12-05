"""Analyse one saved run (hardware or snapshot): every claim with its interval or certified bound and its verdict.

    python hardware/analyze_run.py <file>.json
    python hardware/analyze_run.py <file>.json --alpha 0.0167   # three game claims judged jointly

<file>.json is a file written by hardware/run_hardware.py or one of the simulated snapshots in results/snapshots/.
No hardware run exists in this repository.

Two kinds of claim, both decided by exact binomial calculations; no verdict uses a bootstrap.
  Games (success rates, CHSH S): the wins of all circuits of a game are pooled. The claim "holds" when the pooled
      count reaches the smallest count that a game at the classical bound reaches with probability at most alpha/2,
      "fails" when it is at or below the corresponding lower count (states.pooled_test_thresholds, PROOFS.md P11:
      valid although the circuits have different success probabilities, under a condition that is checked and that
      holds whenever the run has more than a handful of shots). The interval shown is the ordinary two-sided
      Clopper-Pearson interval at level 1 - alpha, for information. A game whose circuits were run with different
      numbers of shots gets no verdict: pooling is then not justified. The column above_elementary_threshold says
      whether the count also reaches a stricter threshold whose proof is three lines long and cites no theorem
      (states.elementary_threshold, the remark after P11).
  Entanglement witness W: a certified 95% upper bound, from the number of shots that fall outside the outcomes the
      rule predicts (states.certified_entropy_upper). "certified" only when that bound is below log2 d. The plug-in
      entropy estimate is printed for information and decides nothing.
Each verdict is at the 95% level for that one claim. A statement about several claims at once (several games, several
devices) needs a correction for the number of claims: --alpha sets the error probability of the game intervals
(0.05 by default; 0.05 divided by the number of game claims for a joint statement). The witness bounds stay at 95%.
Assumptions for a real device: independent shots of each circuit; the two measurement settings of a witness act on the
same state; for the 12-tone circuits, the discarded outcomes are discarded by the same filter in both settings; for
the games, no communication between the two qubits after the questions are chosen (one chip is not a Bell test).
"""

import json
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qharmony import states as st  # noqa: E402
from qharmony import suite  # noqa: E402

# games: (key in the summary, description, classical bound)
GAMES = [
    ("chsh_S", "CHSH counterpoint game, S", 2.0),
    ("chsh_mean_win", "CHSH counterpoint game, success rate", 0.75),
    ("magic_mean_win", "magic-square game, success rate", 8 / 9),
    ("step_generic_win", "stepwise counterpoint game, generic intervals: success rate", 23 / 28),
    ("step_cmajor_inherited_win", "stepwise counterpoint game, C major, same measurements as the generic game: success rate", 23 / 27),
    ("step_cmajor_win", "stepwise counterpoint game, C major, optimised measurements: success rate", 23 / 27),
]
# witnesses: (key stem, description, bound for unentangled states, suffix, is it the decohered control)
WITNESSES = []
for prefix, rules, n in (("z4", suite.Z4_RULES, 2), ("z8", suite.Z8_RULES, 3)):
    for rule in rules:
        WITNESSES.append((f"{prefix}_{rule}", f"{prefix} {rule}: entanglement witness W", float(n), "", False))
        if prefix == "z4":
            WITNESSES.append((f"{prefix}_{rule}_decohered", f"{prefix} {rule}, decohered control: W", float(n), "", True))
for rule in suite.TET12_RULES:
    WITNESSES.append((f"tet12_{rule}", f"12-TET {rule}: witness W (post-selected, common-filter assumption)", float(np.log2(12)), "_postselected", False))
B_DEFAULT = 300   # bootstrap resamples, the same everywhere


def analyze(path, B=B_DEFAULT, quiet=False, alpha=0.05):
    record = json.loads(pathlib.Path(path).read_text())
    items = suite.build_suite()
    counts = {k: np.array(v) for k, v in record["counts"].items()}
    items = [it for it in items if it.name in counts]
    summary, _ = suite.summarize_counts(items, counts)
    ci = suite.bootstrap(items, counts, B=B, seed=0)
    ideal, _ = suite.summarize(items, {it.name: suite.ideal_distribution(it) for it in items})

    rows = []
    for key, label, thr in GAMES:
        if key not in summary:
            continue
        pooled = "chsh_mean_win" if key == "chsh_S" else key
        if pooled + "_shots" in summary:      # equal shots per circuit: exact test and interval from the pooled counts
            w, n = summary[pooled + "_wins"], summary[pooled + "_shots"]
            bound = (thr + 4) / 8 if key == "chsh_S" else thr        # S = 8 * (success rate) - 4
            verdict = st.pooled_game_verdict(w, n, bound, alpha / 2)
            elementary = "yes" if w >= st.elementary_threshold(n, bound, alpha / 2) else "no"
            lo, hi = st.binomial_lower(w, n, alpha / 2), st.binomial_upper(w, n, alpha / 2)
            if key == "chsh_S":
                lo, hi = 8 * lo - 4, 8 * hi - 4
        else:                                 # unequal shot counts: pooling is not justified, so no interval and no verdict
            lo, hi, verdict, elementary = float("nan"), float("nan"), "no verdict (circuits with unequal shot counts)", ""
        rows.append({"quantity": label, "kind": "game", "measured": summary[key], "ci_low": lo, "ci_high": hi, "ideal": ideal[key],
                     "threshold": thr, "claim_holds_when": "pooled test: significantly above", "verdict": verdict,
                     "above_elementary_threshold": elementary})
    for stem, label, thr, suffix, control in WITNESSES:
        up = f"{stem}_witness_upper95{suffix}"
        if up not in summary:
            continue
        certified = summary[up] < thr
        if control:   # an unentangled pair must never be certified
            verdict = "control violated" if certified else "control ok"
        else:
            verdict = "certified" if certified else "not certified"
        rows.append({"quantity": label, "kind": "witness", "measured": summary[f"{stem}_witness_W{suffix}"], "ci_low": float("nan"),
                     "ci_high": summary[up], "ideal": ideal[f"{stem}_witness_W{suffix}"], "threshold": thr,
                     "claim_holds_when": "certified upper bound below", "verdict": verdict, "above_elementary_threshold": ""})
    claims = pd.DataFrame(rows)

    rows = []
    for key in summary:
        if key.endswith(("rule_satisfaction", "fourier_anticorrelation", "tvd_from_dft_spectrum", "leakage", "tvd_from_ideal",
                         "kept_fraction_note", "kept_fraction_fourier")):
            lo, hi = ci[key]
            rows.append({"quantity": key, "measured": summary[key], "ci_low": lo, "ci_high": hi, "ideal": ideal[key]})
    stats = pd.DataFrame(rows)

    cost = pd.DataFrame([{"circuit": k, **{a: b for a, b in v.items() if a not in ("physical_qubits", "shared_preparation")}}
                         for k, v in record["cost"].items()])
    # runs made with --rounds: the success rate of every game in each round, to see drift (the verdicts use the pooled counts)
    rounds = pd.DataFrame()
    if record.get("counts_by_round"):
        per = []
        for r_ in range(record["rounds"]):
            s_r = suite.summarize_counts(items, {k: np.array(v[r_]) for k, v in record["counts_by_round"].items() if k in counts})[0]
            per.append({"round": r_ + 1, **{label: s_r[key] for key, label, _ in GAMES if key in s_r and key != "chsh_S"}})
        rounds = pd.DataFrame(per)
    if not quiet:
        pd.set_option("display.width", 220, "display.max_columns", 20, "display.max_rows", 200,
                      "display.float_format", lambda x: f"{x:.4f}", "display.max_colwidth", 70)
        kind = "device snapshot simulated locally" if record.get("simulated_snapshot") else "real device"
        print(f"\n=== {record['backend']} ({kind}), {record['shots']} shots per circuit, {len(items)} circuits ===")
        print("calibration medians:", {k: round(v, 5) if isinstance(v, float) else v for k, v in record["calibration"].items()})
        print(f"two-qubit gates after compilation: median {int(cost.two_qubit_gates.median())}, max {int(cost.two_qubit_gates.max())}")
        print("\n-- claims --")
        print(claims.to_string(index=False))
        if len(stats):
            print("\n-- statistics --")
            print(stats.to_string(index=False))
        if len(rounds):
            print("\n-- success rate of each game by round (drift check; verdicts use all rounds together) --")
            print(rounds.T.to_string(header=False))
    return {"record": record, "summary": summary, "ci": ci, "claims": claims, "stats": stats, "cost": cost, "rounds": rounds}


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="JSON files written by run_hardware.py")
    ap.add_argument("--alpha", type=float, default=0.05, help="error probability of each game interval (two-sided)")
    args = ap.parse_args()
    for p in args.runs:
        analyze(p, alpha=args.alpha)
