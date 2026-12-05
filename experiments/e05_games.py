"""E5. Counterpoint without communication: classical bounds by enumeration, quantum values, noise tolerance.

Writes results/e05_motion_rules.csv, results/e05_games.json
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

from qharmony import circuits as qc_  # noqa: E402
from qharmony import games  # noqa: E402

pd.set_option("display.width", 200, "display.max_columns", 20, "display.float_format", lambda x: f"{x:.6f}")

# ---- every two-cue rule about relative motion
table = pd.DataFrame(games.motion_rule_table())
# computed from the classical value alone. The eight rules without a perfect plan are relabelings of CHSH: entangled
# voices do better on them (0.8536 against 0.75) but cannot win them with certainty either.
table["no_perfect_classical_plan"] = table["classical_value"] < 1 - 1e-9
table.to_csv(OUT / "e05_motion_rules.csv", index=False)
print("== All 16 two-cue relative-motion rules (cues uniform) ==")
print(table.to_string(index=False))

# ---- the CHSH counterpoint rule in detail
win = games.chsh_win_probabilities()
exact_circuit = np.zeros((2, 2))
for x in (0, 1):
    for y in (0, 1):
        P = qc_.exact_joint(qc_.chsh_circuit(x, y))
        same = P[0, 0] + P[1, 1]
        exact_circuit[x, y] = same if games.CHSH_RULE[x, y] == 0 else 1 - same

# ---- three-cue rules: how common is a quantum advantage?
# q is the score of a strategy found by an alternating optimiser over Tsirelson vectors: an achieved value. q > c proves
# that an advantage exists; q is not proven to be the largest entangled value (that would need a matching upper bound).
rng = np.random.default_rng(3)
n3 = adv3 = 0
gaps = []
for bits in np.ndindex(*(2,) * 9):
    f = np.array(bits).reshape(3, 3)
    c = games.xor_classical_value(f)
    if c < 1 - 1e-9:
        q = games.xor_quantum_value(f, restarts=8, iters=300, seed=1)
        adv3 += q > c + 1e-6
        gaps.append(q - c)
    n3 += 1

# ---- magic square
ms_win = np.array([[games.magic_square_quantum_win(r, c) for c in range(3)] for r in range(3)])
ms_circuit = np.zeros((3, 3))
for r in range(3):
    for c in range(3):
        P = qc_.exact_joint(qc_.magic_square_circuit(r, c))
        ms_circuit[r, c] = sum(P[a, b] for a in range(4) for b in range(4) if qc_.magic_square_win(r, c, a, b))

out = {
    "chsh_rule": "similar motion unless both voices are cued; then contrary motion",
    "chsh_classical_value_by_enumeration": games.xor_classical_value(games.CHSH_RULE),
    "chsh_quantum_value_tsirelson": float(games.TSIRELSON),
    "chsh_quantum_value_numerical": games.xor_quantum_value(games.CHSH_RULE),
    "chsh_win_by_cue_pair_formula": win.tolist(),
    "chsh_win_by_cue_pair_circuit": exact_circuit.tolist(),
    "chsh_S_ideal": games.chsh_S(win),
    "chsh_min_visibility_for_advantage": float(1 / np.sqrt(2)),
    "two_cue_rules_total": 16,
    "two_cue_rules_without_a_perfect_classical_plan": int(table["no_perfect_classical_plan"].sum()),
    "three_cue_rules_total": n3,
    "three_cue_rules_not_classically_winnable": len(gaps),
    "three_cue_rules_with_quantum_advantage": int(adv3),
    "three_cue_largest_achieved_minus_classical": float(max(gaps)),
    "three_cue_smallest_achieved_minus_classical": float(min(gaps)),
    "magic_square_algebra_valid": games.square_is_valid(),
    "magic_square_a_written_score_exists": games.a_written_score_exists(),
    "magic_square_classical_value_by_enumeration": games.magic_square_classical_value(),
    "magic_square_quantum_win_formula_min": float(ms_win.min()),
    "magic_square_quantum_win_circuit_min": float(ms_circuit.min()),
    "magic_square_min_visibility_for_advantage": 7 / 9,
    "magic_square_win_at_visibility_0.9": games.magic_square_quantum_win(0, 0, 0.9),
}
(OUT / "e05_games.json").write_text(json.dumps(out, indent=2))
print("\n" + json.dumps(out, indent=2))
