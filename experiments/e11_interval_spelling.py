"""E11. Does it matter that intervals of non-diatonic scales were judged by their size in semitones alone?

Added after the independent review, which pointed out that E9 Part B counts A flat to B in C harmonic minor (three
semitones, but an augmented second) as a consonance. Here the stepwise game on the seven-note scales of E9 Part B is
played again with the stricter reading: an interval is consonant only if it has the right size in semitones AND the
right spelling (a third spans two scale steps, a fifth four, a sixth five).

Writes results/e11_interval_spelling.csv
"""

import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

from qharmony import rulegame as rg  # noqa: E402

SCALES = {
    "major (every diatonic mode)": rg.MAJOR_SCALE,
    "melodic minor": (0, 2, 3, 5, 7, 9, 11),
    "harmonic minor": (0, 2, 3, 5, 7, 8, 11),
    "harmonic major": (0, 2, 4, 5, 7, 8, 11),
}
rows = []
for name, scale in SCALES.items():
    for repeats in (False, True):
        row = {"scale": name, "rules": "stepwise, repeats allowed" if repeats else "stepwise"}
        games = {"by semitones": rg.circle_game(scale, repeats=repeats), "spelled": rg.circle_game(scale, repeats=repeats, spelled=True)}
        exact_gap = {}
        for label, g in games.items():
            V = g.labels["verticals"]
            c = rg.classical_value(g)[0]
            wins = int(round(c * V))
            assert abs(c * V - wins) < 1e-9
            ns = rg.no_signalling_wins_upper_exact(g) if wins < V else V          # an exactly checked upper bound, in wins
            exact_gap[label] = ns - wins
            row.update({f"verticals ({label})": V, f"classical wins ({label})": wins, f"no-signalling wins ({label})": float(ns)})
        same = np.array_equal(games["by semitones"].pi > 0, games["spelled"].pi > 0) and np.array_equal(games["by semitones"].win, games["spelled"].win)
        row["same game"] = bool(same)
        row["advantage possible when spelled"] = "as in E9 (same game)" if same else ("no: no-signalling value = classical value (exact)" if exact_gap["spelled"] == 0 else "possible")
        rows.append(row)
table = pd.DataFrame(rows)
table.to_csv(OUT / "e11_interval_spelling.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 20, "display.max_colwidth", 50)
print(table.to_string(index=False))
