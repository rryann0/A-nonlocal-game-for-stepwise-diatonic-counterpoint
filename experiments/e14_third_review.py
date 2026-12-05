"""E14. Checks made in answer to the two third reviews (review3/), each with code of this package.

Nothing here was run on a quantum computer. Every part reproduces or sharpens a point that a reviewer raised; the
reviewers' own scripts are in review3/ and are not used.

Part A  The rule on similar motion (rule R3 of the draft, T3 of counterpoint.py) never decides a move in the stepwise
        games on a circle of interval classes, in exact C major, or in the 630 ranged games of E10: similar motion by
        one step keeps the generic interval, and repeating a perfect consonance is forbidden already. It does decide
        moves in the other collections of the survey. The tables are rebuilt here from the rule text.
Part B  How many different games the 210 placements of E10 hold. The package used to say 120; that is the number of
        mirror classes. Both reviewers found classes that are the same game. Their two counts are reproduced, and a
        name-free signature (rulegame.ordered_signature) that covers both gives the count used from now on.
Part C  Exactness. Classical values recounted in integers for every game that can be enumerated; the games whose
        classical value comes from an integer program are listed. Every stored strategy is replaced by a strategy
        with rational entries and scored in exact fractions (rulegame.exact_strategy_value), so every "yes" and the
        lead of the three leaders of the search rest on exact numbers.
Part D  Exact C major: exact scores of the two planar strategies, a tighter exact bound for unbiased strategies, and
        how often the best strategy known goes up on each note.
Part E  A referee who asks fifths more often than sixths (5, 5, 7, 3 twentieths for octave, third, fifth, sixth):
        written plans win 17/20 and no quantum strategy wins more, by an exactly checked first-level bound.
Part F  The forced correlations: how far each can be from its forced value when the game value is within 0.001 of
        the optimum, by interval; and the systems in which only the quarter frequency is dominant, the case that
        C12.3 left out (C12.3', found by the third review).
Part G  The entangled optimum in the terms of the odd cycle game.
Part H  Two boundary cases of the threshold of the remark after P11.
Part I  The census of E12 against Proposition 1 of the draft as printed: how many of the 797,138 systems it decides.

Writes results/e14_third_review.json, e14_same_games.csv, e14_exact_scores.csv, e14_deviation_by_interval.csv
Needs the results of E9, E10, E12 and E13. About two minutes.
"""

import collections
import csv
import itertools
import json
import math
import pathlib
import sys
import time
import warnings
from fractions import Fraction

import numpy as np

warnings.filterwarnings("ignore")   # solver accuracy warnings: no number below rests on a solver's accuracy unless it says so
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"

from qharmony import counterpoint as cp  # noqa: E402
from qharmony import rulegame as rg  # noqa: E402
from qharmony import states  # noqa: E402

t0 = time.time()
out = {}
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
STEP = rg.RULE_VARIANTS["stepwise (both move by step)"]
LIMITS = {"none": None, "perfect twelfth": 19, "major tenth": 16}
CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}
SCALES = {
    "diatonic, generic intervals": (rg.MAJOR_SCALE, True),
    "major (every diatonic mode)": (rg.MAJOR_SCALE, False),
    "melodic minor": ((0, 2, 3, 5, 7, 9, 11), False),
    "harmonic minor": ((0, 2, 3, 5, 7, 8, 11), False),
    "harmonic major": ((0, 2, 4, 5, 7, 8, 11), False),
    "pentatonic": ((0, 2, 4, 7, 9), False),
    "whole tone": ((0, 2, 4, 6, 8, 10), False),
    "octatonic": ((0, 1, 3, 4, 6, 7, 9, 10), False),
    "chromatic": (tuple(range(12)), False),
}


def nn(m):
    return f"{NOTE[m % 12]}{m // 12 - 1}"


def span(notes):
    return f"{nn(notes[0])}-{nn(notes[-1])}"


def rows_of(name):
    with open(OUT / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# the placements of E10
scale = [m for m in range(36, 110) if m % 12 in cp.MAJOR]
first, AXIS = scale.index(48), scale.index(62)


def placement(size, s, off):
    return scale[first + s: first + s + size], scale[first + s + off: first + s + off + size]


def mirror(size, s, off):
    return size, (2 * (AXIS - first) - s - off - size + 1) % 7, off


games = {}
for size in (8, 10):
    for s in range(7):
        for off in range(15):
            low, high = placement(size, s, off)
            for name, cap in LIMITS.items():
                g = rg.private_note_game(low, high, STEP, max_span=cap)
                if g.labels["verticals"]:
                    games[size, s, off, name] = g
search = {(int(r["notes per voice"]), r["lower voice"], r["upper voice"], r["limit"]): r for r in rows_of("e10_placement_search.csv")}


def stored(key):
    size, s, off, name = key
    low, high = placement(size, s, off)
    return search[size, span(low), span(high), name]


# =========================================================================================== Part A
print("== Part A: where the rule on similar motion decides a move ==")


def cyclic_wins(n, C, P, d, a, b, r3=True):
    d2 = (d + b - a) % n
    return d2 in C and not (d in P and d2 == d) and not (r3 and d2 in P and a == b)


systems = changed = 0
for n in range(3, 9):
    for labels in itertools.product((0, 1, 2), repeat=n):
        C = {d for d in range(n) if labels[d]}
        P = {d for d in range(n) if labels[d] == 2}
        if C:
            systems += 1
            changed += any(cyclic_wins(n, C, P, d, a, b) != cyclic_wins(n, C, P, d, a, b, r3=False) for d in C for a in (1, -1) for b in (1, -1))
print(f"  circle of interval classes, 3 to 8 degrees: {systems} systems; R3 changes a winning move in {changed}")


def circle_moves(sc, generic, r3=True):
    n = len(sc)

    def interval(lo, up):
        return rg.GENERIC_SEVEN.get((up - lo) % n, 1) if generic else (sc[up % n] - sc[lo % n]) % 12

    table = {}
    for lo in range(n):
        for up in range(n):
            before = interval(lo, up)
            if before in CONS:
                for dl in (1, -1):
                    for du in (1, -1):
                        after = interval(lo + dl, up + du)
                        table[lo, up, dl, du] = after in CONS and not (before in PERF and after == before) and not (r3 and after in PERF and dl == du)
    return table


by_scale = {}
for name, (sc, generic) in SCALES.items():
    with_r3, without = circle_moves(sc, generic), circle_moves(sc, generic, r3=False)
    g = rg.circle_game(sc, generic=generic)
    assert int((g.pi > 0).sum()) == len(with_r3) // 4
    assert all(bool(g.win[lo, up, 0 if dl == 1 else 1, 0 if du == 1 else 1]) == ok for (lo, up, dl, du), ok in with_r3.items()), name
    by_scale[name] = {"verticals": len(with_r3) // 4, "moves that R3 forbids and R1, R2 allow": sum(without[k] and not with_r3[k] for k in with_r3)}
    print(f"  {name:30s} {by_scale[name]}")


def ranged_moves(low, high, cap, r3=True):
    def vertical_ok(lo, up):
        return lo < up and (cap is None or up - lo <= cap) and (up - lo) % 12 in CONS

    table = {}
    for i, lo in enumerate(low):
        for j, up in enumerate(high):
            if vertical_ok(lo, up):
                for di in (1, -1):
                    for dj in (1, -1):
                        if not (0 <= i + di < len(low) and 0 <= j + dj < len(high)):
                            table[lo, up, di, dj] = False
                            continue
                        lo2, up2 = low[i + di], high[j + dj]
                        before, after = (up - lo) % 12, (up2 - lo2) % 12
                        table[lo, up, di, dj] = vertical_ok(lo2, up2) and not (before in PERF and after == before) and not (r3 and after in PERF and di == dj)
    return table


ranged_changed = 0
for (size, s, off, name), g in games.items():
    low, high = placement(size, s, off)
    w, wo = ranged_moves(low, high, LIMITS[name]), ranged_moves(low, high, LIMITS[name], r3=False)
    ranged_changed += w != wo
    xs, ys, la, lb = g.labels["x"], g.labels["y"], list(g.labels["a"]), list(g.labels["b"])
    assert {(lo, up) for (lo, up, _, _) in w} == {(xs[i], ys[j]) for i in range(g.nx) for j in range(g.ny) if g.pi[i, j] > 0}
    for (lo, up, di, dj), ok in w.items():
        i, j = low.index(lo) + di, high.index(up) + dj
        if 0 <= i < len(low) and 0 <= j < len(high):
            assert bool(g.win[xs.index(lo), ys.index(up), la.index(low[i]), lb.index(high[j])]) == ok
print(f"  ranged stepwise games of E10: {len(games)} rebuilt from the rule text (all equal to the package's tables); R3 changes a winning move in {ranged_changed}")
out["A_rule_on_similar_motion"] = {"cyclic_systems_3_to_8_degrees": systems, "cyclic_systems_in_which_it_changes_a_move": changed,
                                   "ranged_games": len(games), "ranged_games_in_which_it_changes_a_move": ranged_changed, "pitch_class_circles": by_scale}
assert changed == 0 and ranged_changed == 0 and by_scale["major (every diatonic mode)"]["moves that R3 forbids and R1, R2 allow"] == 0

# =========================================================================================== Part B
print("\n== Part B: how many different games the 210 placements hold ==")


class Merge(dict):
    def find(self, k):
        self.setdefault(k, k)
        while self[k] != k:
            self[k] = self[self[k]]
            k = self[k]
        return k

    def union(self, a, b):
        self[self.find(a)] = self.find(b)


def pitch_signature(g):
    """The first reviewer's sense of 'the same game': the asked verticals as distances in semitones from the lowest
    asked note, each with its winning pairs of directions. Placements that are transpositions of one another, or
    differ only in notes that are never asked, get the same signature."""
    xs, ys, la, lb = g.labels["x"], g.labels["y"], list(g.labels["a"]), list(g.labels["b"])
    asked = [(i, j) for i in range(g.nx) for j in range(g.ny) if g.pi[i, j] > 0]
    base = min(xs[i] for i, _ in asked)
    return frozenset((xs[i] - base, ys[j] - base, frozenset((int(np.sign(la[a] - xs[i])), int(np.sign(lb[b] - ys[j])))
                                                             for a in range(g.na) for b in range(g.nb) if g.win[i, j, a, b] > 0))
                     for i, j in asked)


def index_table(g):
    """The table indexed by position in the two ranges (the second reviewer's comparison)."""
    xs, ys, la, lb = g.labels["x"], g.labels["y"], list(g.labels["a"]), list(g.labels["b"])
    return (len(la), frozenset((la.index(xs[i]), lb.index(ys[j]), frozenset((a, b) for a in range(g.na) for b in range(g.nb) if g.win[i, j, a, b] > 0))
                               for i in range(g.nx) for j in range(g.ny) if g.pi[i, j] > 0))


counts, same_rows = {}, []
for name in LIMITS:
    keys = [k for k in games if k[3] == name]
    rep = {k: min(k, (*mirror(*k[:3]), name)) for k in keys}
    merge, by_pitch = Merge(), collections.defaultdict(list)
    for k in keys:
        merge.union(k, rep[k])
        by_pitch[pitch_signature(games[k])].append(k)
    for group in by_pitch.values():
        for k in group[1:]:
            merge.union(group[0], k)
    by_sig = collections.defaultdict(list)
    for k in keys:
        by_sig[min(rg.ordered_signature(games[k]))].append(k)
    shared = [grp for grp in by_sig.values() if len({rep[k] for k in grp}) > 1]
    positive = [grp for grp in by_sig.values() if stored(grp[0])["advantage"] == "yes"]
    for grp in by_sig.values():                               # one game, one verdict and one classical value
        assert len({(stored(k)["advantage"], stored(k)["verticals"], stored(k)["classical wins"]) for k in grp}) == 1
    invariants = {(int(stored(grp[0])["verticals"]), int(stored(grp[0])["classical wins"])) for grp in positive}
    counts[name] = {"placements": len(keys), "mirror classes": len(set(rep.values())),
                    "first reviewer's identification (same distances in semitones, same winning directions, or mirror images)": len({merge.find(k) for k in keys}),
                    "second reviewer's identification (literal tables of the mirror representatives)": len({index_table(games[k]) for k in set(rep.values())}),
                    "different games at most (ordered signature)": len(by_sig),
                    "signatures shared by several mirror classes": len(shared),
                    "verdicts of the shared signatures": sorted({stored(grp[0])["advantage"] for grp in shared}),
                    "signatures with an advantage": len(positive), "placements with an advantage": sum(len(grp) for grp in positive),
                    "pairs (verticals, classical wins) among the signatures with an advantage": len(invariants)}
    print(f"  {name}: {json.dumps(counts[name])}")
    for n_group, grp in enumerate(sorted(shared, key=lambda grp_: sorted(grp_))):
        for k in sorted(grp):
            low, high = placement(*k[:3])
            same_rows.append({"limit": name, "group": n_group + 1, "notes per voice": k[0], "lower voice": span(low), "upper voice": span(high),
                              "verticals": stored(k)["verticals"], "classical wins": stored(k)["classical wins"], "advantage": stored(k)["advantage"]})
with open(OUT / "e14_same_games.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(same_rows[0]))
    w.writeheader()
    w.writerows(same_rows)
out["B_different_games"] = counts
twelfth = counts["perfect twelfth"]
assert twelfth["signatures with an advantage"] == twelfth["pairs (verticals, classical wins) among the signatures with an advantage"]
print("  under a twelfth the games with an advantage differ pairwise in the number of verticals or in the classical value, so they are different games")

# =========================================================================================== Part C
print("\n== Part C: exact counts and exact scores ==")
recount_differences = 0
for k, g in games.items():
    wins, V = rg.classical_wins_exact(g)[:2]
    recount_differences += wins != int(stored(k)["classical wins"]) or V != int(stored(k)["verticals"])
print(f"  the {len(games)} games of the search recounted in integers: differences from the stored table {recount_differences}")

survey, by_program = [], []
for space, (lo, up) in rg.PITCH_SPACES.items():
    for variant, melodic in rg.RULE_VARIANTS.items():
        survey.append((f"{space} | {variant}", "none", rg.private_note_game(lo, up, melodic), ("e09_declared_family.csv", space, variant, None)))
        for name, cap in LIMITS.items():
            if cap:
                survey.append((f"{space} | {variant}", name, rg.private_note_game(lo, up, melodic, max_span=cap), ("e10_declared_family_by_limit.csv", space, variant, name)))
for name, (sc, generic) in SCALES.items():
    for repeats in (False, True):
        survey.append((f"pitch-class circle, {name} | {'stepwise, repeats allowed' if repeats else 'stepwise'}", "none",
                       rg.circle_game(sc, generic=generic, repeats=repeats), ("e09_circle_family.csv", name, "stepwise, repeats allowed" if repeats else "stepwise", None)))
declared = {(r["pitch space"], r["rules"]): r for r in rows_of("e09_declared_family.csv")}
limited = {(r["pitch space"], r["rules"], r["limit"]): r for r in rows_of("e10_declared_family_by_limit.csv")}
circles = {(r["scale"], r["rules"]): r for r in rows_of("e09_circle_family.csv")}
survey_differences = recounted = 0
for label, limit, g, (file, a, b, c) in survey:
    V = int((g.pi > 0).sum())
    row = declared[a, b] if file == "e09_declared_family.csv" else limited[a, b, c] if c else circles[a, b]
    stored_wins = float(row.get("classical wins") or row["classical x verticals"])
    verdict = {"True": "yes", "False": "no", "": "undecided"}.get(row["advantage"], row["advantage"])
    try:
        wins = rg.classical_wins_exact(g)[0]
        recounted += 1
        survey_differences += abs(wins - stored_wins) > 1e-4
    except ValueError:
        # too many plans to enumerate: the package's classical_value falls back on an integer program. The plan it
        # returns is scored here in integers; whether that plan is the best one is the solver's word.
        _, f, h, method = rg.classical_value(g)
        plan_wins = sum(int(g.win[x, y, f[x], h[y]]) for x in range(g.nx) for y in range(g.ny) if g.pi[x, y] > 0)
        assert method != "enumeration" and abs(plan_wins - stored_wins) < 1e-4
        if plan_wins == V:
            proof = "the plan itself: it wins every vertical, so there is no advantage"
        elif row["decided by"].startswith("no-signalling value = classical value"):
            proof = "the plan together with the exact no-signalling bound, which equals its score"
        else:
            proof = "nothing: that no written plan does better is the solver's word, and the game is reported as undecided"
            assert verdict == "undecided"
        by_program.append({"game": label, "limit": limit, "verticals": V, "the plan found wins": plan_wins, "verdict reported": verdict, "what proves the verdict": proof})
print(f"  survey games (E9 and E10 Part B): {recounted} recounted in integers, differences from the stored tables {survey_differences}; "
      f"{len(by_program)} too large to enumerate, where the best written plan comes from an integer program:")
for r in by_program:
    print(f"     {r}")
assert all(r["verdict reported"] in ("no", "undecided") for r in by_program)


def best_exact(game, strategy):
    """exact_strategy_value with the smallest shift for which its exact positivity tests pass (Part D: tight brackets)."""
    for shrink in (11, 10, 9, 8):
        try:
            return rg.exact_strategy_value(game, strategy, digits=12, shrink_digits=shrink)
        except ValueError:
            continue
    raise ValueError("no valid strategy with rational entries found next to this one")


key_of_file = {}
for k in games:
    low, high = placement(*k[:3])
    key_of_file[f"results/e10_strategies/{k[3].replace(' ', '-')}_{k[0]}_{span(low)}_{span(high)}.json"] = k
score_rows = []
for f in sorted({r["strategy file"] for r in search.values() if r["strategy file"]}):
    k = key_of_file[f]
    g = games[k]
    exact = rg.exact_strategy_value(g, rg.strategy_from_file(g, ROOT / f, name=nn))      # the call of E10: the numbers agree with its summary
    wins, V = rg.classical_wins_exact(g)[:2]
    low, high = placement(*k[:3])
    score_rows.append({"game": f"{k[3]}: {span(low)} / {span(high)} ({k[0]} notes)", "strategy file": f, "verticals": V, "classical wins": wins,
                       "exact score x verticals": float(exact * V), "exact gain (percentage points)": float(100 * (exact - Fraction(wins, V))),
                       "exact score": f"{exact.numerator}/{exact.denominator}" if len(str(exact.denominator)) < 60 else "a fraction with a long denominator"})
    assert exact > Fraction(wins, V) + Fraction(1, 10**6), f
smallest = min(r["exact gain (percentage points)"] for r in score_rows)
print(f"  {len(score_rows)} stored strategies of the search: each has a neighbour with rational entries whose exact score beats the classical value; "
      f"smallest exact gain {smallest / 100:.3e} of a win")

summary10 = json.loads((OUT / "e10_summary.json").read_text())
leaders = {}
for name in LIMITS:
    b = summary10["best_by_limit"][name]
    k = next(k for k in games if k[3] == name and span(placement(*k[:3])[0]) == b["lower_voice"] and span(placement(*k[:3])[1]) == b["upper_voice"])
    g = games[k]
    exact = rg.exact_strategy_value(g, rg.strategy_from_file(g, ROOT / stored(k)["strategy file"], name=nn))
    wins, V = rg.classical_wins_exact(g)[:2]
    gain = exact - Fraction(wins, V)
    rival = Fraction(b["largest_gain_of_the_search"]["largest_upper_bound_on_a_rival_gain_exact"])
    assert gain == Fraction(b["largest_gain_of_the_search"]["leader_gain_exact_lower_bound"])       # the number E10 stored
    leaders[name] = {"leader": f"{b['lower_voice']} / {b['upper_voice']}", "classical": f"{wins}/{V}", "exact_gain_at_least_percentage_points": float(100 * gain),
                     "upper_bound_on_every_other_mirror_class_percentage_points": float(100 * rival), "upper_bound_exact": str(rival),
                     "margin_percentage_points": float(100 * (gain - rival)), "leads_exactly": gain > rival}
    print(f"  {name:16s} leader {leaders[name]['leader']}: exact gain at least {leaders[name]['exact_gain_at_least_percentage_points']:.7f} points; "
          f"every other mirror class at most {leaders[name]['upper_bound_on_every_other_mirror_class_percentage_points']:.7f} ({rival})")
    assert gain > rival

quoted = {}
adj = rg.private_note_game(*rg.PITCH_SPACES["separate octaves C3-C4 / C4-C5"], STEP)
for label, g, path in (("declared placement C3-C4 / C4-C5, no limit", adj, OUT / "e09_adjacent_octaves_strategy.json"),
                       ("E3-E4 / C4-C5 under a twelfth", rg.private_note_game(*placement(8, 2, 5), STEP, max_span=19), OUT / "e10_best_under_twelfth_strategy.json")):
    st = rg.strategy_from_file(g, path, name=nn)
    exact = best_exact(g, st)
    wins, V = rg.classical_wins_exact(g)[:2]
    quoted[label] = {"classical": f"{wins}/{V}", "stored_score": st["value"], "exact_score_of_a_rational_neighbour": float(exact),
                     "exact_gain_percentage_points": float(100 * (exact - Fraction(wins, V)))}
    print(f"  {label}: classical {wins}/{V}; stored score {st['value']:.10f}; exact score of a rational neighbour {float(exact):.10f}; "
          f"exact gain {quoted[label]['exact_gain_percentage_points']:.5f} points")
with open(OUT / "e14_exact_scores.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(score_rows[0]))
    w.writeheader()
    w.writerows(score_rows)
assert abs(smallest / 100 - summary10["smallest_exact_gain_of_a_stored_strategy"]) < 1e-15
out["C_exactness"] = {"search_games_recounted": len(games), "search_recount_differences": recount_differences,
                      "survey_games_recounted": recounted, "survey_recount_differences": survey_differences,
                      "classical_value_from_an_integer_program": by_program,
                      "stored_strategies_with_an_exact_score": len(score_rows), "smallest_exact_gain": smallest / 100,
                      "leaders": leaders, "quoted_ranged_games": quoted}
assert recount_differences == 0 and survey_differences == 0

# =========================================================================================== Part D
print("\n== Part D: exact C major ==")
Z = np.array([[1, 0], [0, -1]], dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def planar_strategy(game, s, ta, tb):
    """cos(s)|00> + sin(s)|11> with observables cos(t) Z + sin(t) X, in the format of seesaw_lower_bound (answer 0 = up = outcome +1)."""
    ax, by = rg._useful_answers(game)

    def ops(t, answers):
        obs = math.cos(t) * Z + math.sin(t) * X
        return [(I2 + obs) / 2 if int(a) == 0 else (I2 - obs) / 2 for a in answers]

    return {"psi": np.array([[math.cos(s), 0], [0, math.sin(s)]], dtype=complex), "E": [ops(t, ax[x]) for x, t in enumerate(ta)],
            "F": [ops(t, by[y]) for y, t in enumerate(tb)], "d": 2}


cm = rg.circle_game(rg.MAJOR_SCALE)
wins_cm, V_cm = rg.classical_wins_exact(cm)[:2]
assert (wins_cm, V_cm) == (23, 27)
best = json.loads((ROOT / "qharmony" / "data" / "cmajor_planar_strategy.json").read_text())
exact_best = best_exact(cm, planar_strategy(cm, best["state_angle"], best["angles_A"], best["angles_B"]))
un = json.loads((OUT / "e13_cmajor_unbiased_strategy.json").read_text())
exact_un = best_exact(cm, planar_strategy(cm, math.pi / 4, un["angles_lower_voice"], un["angles_upper_voice"]))
gen = rg.circle_game(generic=True)
exact_gen = best_exact(gen, rg.fourier_strategy(gen))
closed = 5 / 8 + math.sqrt(1 / 8 + math.cos(math.pi / 7) ** 4) / 4
const, M, mA, mB = rg.xor_form(cm)
N = np.rint(4 * 27 * M).astype(int)                             # wins = 17 + (1/4) sum N a b + single-voice terms
bound10 = (17 + rg.correlation_bound_exact(N, digits=10)[0] / 4) / 27
certified = json.loads((OUT / "e09_cmajor.json").read_text())["certified_upper_bound"]
ns_cmajor = rg.no_signalling_wins_upper_exact(cm)               # exact upper bounds on what a no-signalling behaviour wins
twelfth_game = rg.private_note_game(*placement(8, 2, 5), STEP, max_span=19)
ns_twelfth = rg.no_signalling_wins_upper_exact(twelfth_game)
names = "CDEFGAB"
up_lower = {names[i]: (1 + math.cos(2 * best["state_angle"]) * math.cos(t)) / 2 for i, t in enumerate(best["angles_A"])}
up_upper = {names[i]: (1 + math.cos(2 * best["state_angle"]) * math.cos(t)) / 2 for i, t in enumerate(best["angles_B"])}
most = max(max(abs(v - 0.5) for v in up_lower.values()), max(abs(v - 0.5) for v in up_upper.values()))
paid = ((2 * up_lower["C"] - 1) - (2 * up_lower["B"] - 1) + (2 * up_upper["F"] - 1) - (2 * up_upper["E"] - 1)) / 4 / 27
out["D_exact_c_major"] = {
    "generic_game_exact_score_of_the_rational_strategy": float(exact_gen), "generic_game_closed_form": closed,
    "best_strategy_exact_score_of_a_rational_neighbour": float(exact_best), "certified_upper_bound_all_quantum_strategies": certified,
    "unbiased_strategy_exact_score_of_a_rational_neighbour": float(exact_un), "unbiased_upper_bound_ten_digits": float(bound10),
    "unbiased_upper_bound_ten_digits_exact": str(bound10), "width_of_the_unbiased_bracket": float(bound10 - exact_un),
    "probability_of_going_up_lower_voice": up_lower, "probability_of_going_up_upper_voice": up_upper,
    "largest_bias_percentage_points": 100 * most, "collected_from_the_single_voice_terms": paid,
    "no_signalling_wins_at_most": {"exact C major": f"{ns_cmajor}/27", "E3-E4 / C4-C5 under a twelfth": f"{ns_twelfth}/31"}}
print(f"  generic game: exact score of the rational strategy {float(exact_gen):.12f} (closed form {closed:.12f})")
print(f"  best strategy known: exact score of a rational neighbour {float(exact_best):.12f}; no quantum strategy exceeds {certified:.10f}")
print(f"  unbiased strategies: at least {float(exact_un):.12f}, at most {float(bound10):.12f} (bracket {float(bound10 - exact_un):.2e})")
print("  probability of going up, lower voice:", {k: round(v, 4) for k, v in up_lower.items()})
print("  probability of going up, upper voice:", {k: round(v, 4) for k, v in up_upper.items()})
print(f"  largest bias {100 * most:.2f} points; collected from the single-voice terms {paid:.6f}")
print(f"  a behaviour without signalling wins at most {ns_cmajor}/27 = {float(ns_cmajor) / 27:.6f} in exact C major and {ns_twelfth}/31 = "
      f"{float(ns_twelfth) / 31:.6f} in E3-E4 / C4-C5 under a twelfth: both above the quantum bounds, which is why the draft must say 'no quantum strategy'")
assert float(ns_cmajor) / 27 > certified and int((twelfth_game.pi > 0).sum()) == 31
assert exact_un <= bound10 and float(bound10 - exact_un) < 1e-9 and abs(float(exact_gen) - closed) < 1e-9 and float(exact_best) <= certified

# the six games of the survey with an advantage (E9). Each verdict is an exact score above an integer count. Where a
# note may be repeated the strategy of the same game without repeats is used: checked here that the two games ask the
# same verticals, agree on every pair of moves in which both voices step, and have the same classical value
REPEATS = rg.RULE_VARIANTS["stepwise, repeats allowed"]
six = {}
for label, binary, with_stay, exact in (
        ("diatonic, generic intervals", gen, rg.circle_game(generic=True, repeats=True), exact_gen),
        ("exact C major", cm, rg.circle_game(rg.MAJOR_SCALE, repeats=True), exact_best)):
    assert np.array_equal(binary.pi > 0, with_stay.pi > 0) and np.array_equal(binary.win, with_stay.win[:, :, :2, :2])
    wins2, V2 = rg.classical_wins_exact(binary)[:2]
    wins3 = rg.classical_wins_exact(with_stay)[0]
    assert wins2 == wins3 and exact > Fraction(wins2, V2)
    six[label] = six[label + ", repeats allowed"] = {"classical": f"{wins2}/{V2}", "exact_score_of_a_rational_strategy": float(exact)}
adj_stay = rg.private_note_game(*rg.PITCH_SPACES["separate octaves C3-C4 / C4-C5"], REPEATS)
xs, ys, la, lb = adj.labels["x"], adj.labels["y"], list(adj.labels["a"]), list(adj.labels["b"])
la3, lb3 = list(adj_stay.labels["a"]), list(adj_stay.labels["b"])
assert adj_stay.labels["x"] == xs and adj_stay.labels["y"] == ys and np.array_equal(adj.pi > 0, adj_stay.pi > 0)
for i in range(adj.nx):
    for j in range(adj.ny):
        if adj.pi[i, j] > 0:
            for a in range(adj.na):
                for b in range(adj.nb):
                    if la[a] != xs[i] and lb[b] != ys[j]:      # both voices leave their note
                        assert adj.win[i, j, a, b] == adj_stay.win[i, j, la3.index(la[a]), lb3.index(lb[b])]
adj_exact = best_exact(adj, rg.strategy_from_file(adj, OUT / "e09_adjacent_octaves_strategy.json", name=nn))
wins2, V2 = rg.classical_wins_exact(adj)[:2]
assert wins2 == rg.classical_wins_exact(adj_stay)[0] and adj_exact > Fraction(wins2, V2)
six["ranges C3-C4 / C4-C5, no limit"] = six["ranges C3-C4 / C4-C5, no limit, repeats allowed"] = {
    "classical": f"{wins2}/{V2}", "exact_score_of_a_rational_strategy": float(adj_exact)}
out["D_exact_c_major"]["the_six_games_of_the_survey_with_an_advantage"] = six
print("  the six games of the survey with an advantage: each has an exact score above an integer count")
for k, v in six.items():
    print(f"     {k:50s} classical {v['classical']:6s} exact score {v['exact_score_of_a_rational_strategy']:.10f}")

# =========================================================================================== Part E
print("\n== Part E: a referee who asks fifths more often than sixths ==")
n7, C7, P7 = 7, (0, 2, 4, 5), {0, 4}
weight = {0: Fraction(5, 20), 2: Fraction(5, 20), 4: Fraction(7, 20), 5: Fraction(3, 20)}
best_plan = Fraction(0)
for a in itertools.product((1, -1), repeat=7):                  # every plan of the lower voice, best reply of the upper voice
    total = sum(max(sum(weight[d] * cyclic_wins(7, set(C7), P7, d, a[(u - d) % 7], b) for d in C7) for b in (1, -1)) for u in range(7))
    best_plan = max(best_plan, Fraction(total, 7))
kappa = {0: Fraction(-1, 2), 2: Fraction(0), 4: Fraction(-1, 4), 5: Fraction(1, 4)}
inward = {d: int((d - 2) % 7 in C7) for d in C7}
outward = {d: int((d + 2) % 7 in C7) for d in C7}
for d in C7:                                                    # Lemma 1 from the rule text: wins = c_d + kappa_d a b + (in - out)(a - b)/4
    for a in (1, -1):
        for b in (1, -1):
            lemma = Fraction(0 if d in P7 else 1, 2) + Fraction(inward[d] + outward[d], 4) + kappa[d] * a * b + Fraction((inward[d] - outward[d]) * (a - b), 4)
            assert lemma == int(cyclic_wins(7, set(C7), P7, d, a, b))
c0 = sum(weight[d] * (Fraction(0 if d in P7 else 1, 2) + Fraction(inward[d] + outward[d], 4)) for d in C7)
B = sum(weight[d] * (inward[d] - outward[d]) for d in C7)
# 560 x (success probability - c0) = sum_l sum_d w_d E(l, l + d) + 20 B (sum_l <a_l> - sum_u <b_u>)
w_d = {d: 80 * weight[d] * kappa[d] for d in C7}
W = [[Fraction(0)] * 15 for _ in range(15)]                     # vectors: the state, then the lower voice's 7 observables, then the upper voice's
for lo in range(7):
    for d in C7:
        i, j = 1 + lo, 8 + (lo + d) % 7
        W[i][j] += w_d[d] / 2
        W[j][i] += w_d[d] / 2
    W[0][1 + lo] = W[1 + lo][0] = 20 * B / 2
    W[0][8 + lo] = W[8 + lo][0] = -20 * B / 2
y = [28] + [9] * 14
holds = rg.unit_gram_bound_holds(W, y)
quantum_bound = c0 + Fraction(sum(y), 560)
closed_form_misapplied = float(c0) + max(abs(sum(float(weight[d] * kappa[d]) * np.exp(2j * np.pi * k * d / 7) for d in C7)) for k in range(7))
out["E_unbalanced_referee"] = {"probabilities_octave_third_fifth_sixth": [str(weight[d]) for d in C7], "B": str(B), "c0": str(c0),
                               "best_written_plan": str(best_plan), "multipliers": y, "multipliers_exactly_feasible": bool(holds),
                               "upper_bound_for_every_quantum_strategy": str(quantum_bound),
                               "closed_form_of_the_balanced_case_wrongly_applied": closed_form_misapplied}
print(f"  octave, third, fifth, sixth asked with probabilities {[str(weight[d]) for d in C7]}: B = {B}, c0 = {c0}")
print(f"  best written plan {best_plan}; exactly checked bound for every quantum strategy {quantum_bound} (multipliers {y[0]} and {y[1]}, feasible: {holds})")
print(f"  the closed form of the balanced case, wrongly applied, would give {closed_form_misapplied:.4f}")
assert holds and quantum_bound == best_plan == Fraction(17, 20)

# =========================================================================================== Part F
print("\n== Part F: forced correlations ==")
import cvxpy as cvx  # noqa: E402

kap = np.zeros(7)
kap[0], kap[4], kap[5] = -0.5, -0.25, 0.25
K7 = np.array([[kap[(u - lo) % 7] for u in range(7)] for lo in range(7)])
khat = np.array([sum(kap[d] * np.exp(2j * np.pi * k * d / 7) for d in range(7)) for k in range(7)])
L, phi = abs(khat[2]), -np.angle(khat[2])
slack = 0.001
G = cvx.Variable((14, 14), PSD=True)
near = [cvx.diag(G) == 1, cvx.sum(cvx.multiply(K7, G[:7, 7:])) >= 7 * L - 28 * slack]
INTERVAL = ["octave", "second", "third", "fourth", "fifth", "sixth", "seventh"]
dev_rows = []
for d in range(7):
    forced = math.cos(4 * math.pi * d / 7 + phi)
    dev = 0.0
    for sign in (1, -1):
        p = cvx.Problem(cvx.Maximize(sign * G[0, 7 + d]), near)
        p.solve(solver="CLARABEL")
        dev = max(dev, abs(sign * p.value - forced))
    dev_rows.append({"upper note above the lower": INTERVAL[d], "asked by the referee": "yes" if d in C7 else "no", "forced correlation": round(forced, 6),
                     "largest deviation within 0.001 of the optimum (solver value)": round(dev, 4)})
    print(f"  {INTERVAL[d]:8s} ({'asked' if d in C7 else 'not asked'}): forced {forced:+.4f}; can be off by {dev:.4f}")
with open(OUT / "e14_deviation_by_interval.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(dev_rows[0]))
    w.writeheader()
    w.writerows(dev_rows)
asked_max = max(r["largest deviation within 0.001 of the optimum (solver value)"] for r in dev_rows if r["asked by the referee"] == "yes")
all_max = max(r["largest deviation within 0.001 of the optimum (solver value)"] for r in dev_rows)

# the quarter frequency: systems on 8 and 12 degrees whose only dominant pair is {n/4, 3n/4}
quarter = {}
for n in (8, 12):
    on_axis = off_axis = 0
    w8 = np.exp(2j * np.pi * np.outer(np.arange(n), np.arange(n)) / n)
    lab = ((np.arange(1, 3 ** n)[:, None] // 3 ** np.arange(n)) % 3).astype(np.int8)     # every labelling except "all absent"
    present = lab > 0
    k4 = 2 * (lab == 1).astype(int) - np.roll(present, 2, axis=1).astype(int) - np.roll(present, -2, axis=1).astype(int)   # 4 kappa_d, an integer
    k4 = np.where(present, k4, 0)
    spec = k4 @ w8.T                                             # 4 kappa^(k)
    size = np.abs(spec)
    top = size.max(axis=1)
    dominant = size >= top[:, None] - 1e-9
    only_quarter = dominant[:, n // 4] & (dominant.sum(axis=1) == 2) & (top > 1e-9)
    q = spec[only_quarter, n // 4]
    axis = (np.abs(q.real) < 1e-9) | (np.abs(q.imag) < 1e-9)
    quarter[n] = {"systems whose only dominant pair is the quarter frequency": int(only_quarter.sum()), "on an axis (no advantage, C12.2 (iv))": int(axis.sum()),
                  "off the axes (an advantage; correlations forced by C12.3')": int((~axis).sum())}
    print(f"  {n} degrees: {quarter[n]}")
extra = sum(v["off the axes (an advantage; correlations forced by C12.3')"] for v in quarter.values())
checks12 = json.loads((OUT / "e12_checks.json").read_text())


def forced_gap(n, C, P):
    """Largest distance of a correlation from cos(2 pi k (u - l)/n - arg kappa^(k)) over Gram matrices within 1e-9 of the optimum (a solver's value)."""
    from qharmony import cyclic
    kp = np.array([float(v) for v in cyclic.coefficients(n, C, P)[0]])
    Kn = np.array([[kp[(u - lo) % n] for u in range(n)] for lo in range(n)])
    hat = np.array([sum(kp[d] * np.exp(2j * np.pi * k * d / n) for d in range(n)) for k in range(n)])
    k = n // 4
    Gn = cvx.Variable((2 * n, 2 * n), PSD=True)
    opt = [cvx.diag(Gn) == 1, cvx.sum(cvx.multiply(Kn, Gn[:n, n:])) >= n * abs(hat[k]) - 1e-9]
    worst = 0.0
    for d in range(n):
        target = math.cos(2 * math.pi * k * d / n - np.angle(hat[k]))
        for sign in (1, -1):
            p = cvx.Problem(cvx.Maximize(sign * Gn[0, n + d]), opt)
            p.solve(solver="CLARABEL")
            worst = max(worst, abs(sign * p.value - target))
    return worst, hat[k]


examples = {}
for label, (n, C, P) in {"largest gain of the census (8 degrees)": (8, (0, 1, 2, 4, 5), (2,)), "quarter coefficient on an axis (8 degrees)": (8, (5, 7), (7,))}.items():
    gap, q = forced_gap(n, C, P)
    examples[label] = {"consonant": list(C), "perfect": list(P), "quarter_coefficient": [round(float(q.real), 6), round(float(q.imag), 6)],
                       "largest_distance_from_the_forced_values_at_the_optimum": round(gap, 5)}
    print(f"  {label}: kappa^(n/4) = {q:.3f}; correlations at the optimum can differ from the forced values by {gap:.5f}")
out["F_forced_correlations"] = {"within_0.001_of_the_optimum": {"largest_deviation": all_max, "largest_deviation_on_an_asked_interval": asked_max, "by_interval": dev_rows},
                                "quarter_frequency": quarter, "systems_added_by_C12_3_prime": extra,
                                "systems_under_C12_3": checks12["systems_under_the_hypothesis_of_C12_3"],
                                "systems_with_forced_correlations_in_all": checks12["systems_under_the_hypothesis_of_C12_3"] + extra,
                                "examples_at_the_quarter_frequency": examples}
assert examples["largest gain of the census (8 degrees)"]["largest_distance_from_the_forced_values_at_the_optimum"] < 1e-3
assert examples["quarter coefficient on an axis (8 degrees)"]["largest_distance_from_the_forced_values_at_the_optimum"] > 0.5

# =========================================================================================== Part G
print("\n== Part G: the entangled optimum in the terms of the odd cycle game ==")
e_oct, e_fifth, e_sixth = (math.cos(4 * math.pi * d / 7 + phi) for d in (0, 4, 5))
omega = 0.5 + (e_sixth - e_fifth) / 4
out["G_optimum_and_odd_cycle"] = {"correlation_on_an_octave": e_oct, "odd_cycle_success_probability": omega, "value_from_the_identity": 0.5 + omega / 4 - e_oct / 8,
                                  "odd_cycle_success_of_the_optimal_written_plans": 11 / 14, "odd_cycle_classical_value": 13 / 14,
                                  "odd_cycle_entangled_value": math.cos(math.pi / 28) ** 2}
print(f"  at the entangled optimum e = {e_oct:.4f} and omega = {omega:.4f} (written plans: e = -1 and 11/14 = {11 / 14:.4f}; the odd cycle game alone allows {math.cos(math.pi / 28) ** 2:.4f})")
assert abs(0.5 + omega / 4 - e_oct / 8 - closed) < 1e-12

# =========================================================================================== Part H
print("\n== Part H: the threshold of the remark after P11 at its boundary ==")
alpha = Fraction(1, 40)
table = {}
for label, n, beta in (("CHSH", 16384, Fraction(3, 4)), ("magic square", 36864, Fraction(8, 9)), ("generic diatonic", 114688, Fraction(23, 28)), ("exact C major", 110592, Fraction(23, 27))):
    table[label] = {"shots": n, "bound": str(beta), "threshold_exact": states.elementary_threshold(n, beta, alpha), "threshold_floating_point": states.elementary_threshold(n, float(beta))}
    assert table[label]["threshold_exact"] == table[label]["threshold_floating_point"]
low_branch = 100 * (0 * 0 + 1 * math.log(1 / (1 - 0.5)))        # n D(0 || 1/2) for n = 100: the inequality between numbers holds at c = 0
out["H_threshold"] = {"four_games": table, "n_1_bound_and_alpha_1_40_exact": states.elementary_threshold(1, alpha, alpha),
                      "n_1_bound_and_alpha_1_40_floating_point": states.elementary_threshold(1, 0.025, 0.025),
                      "n_100_bound_one_half": states.elementary_threshold(100, Fraction(1, 2), alpha),
                      "n_100_exponent_at_c_0": low_branch, "ln_40": math.log(40)}
print(f"  the four thresholds, exact and floating point: { {k: v['threshold_exact'] for k, v in table.items()} }")
print(f"  n = 1, bound = alpha = 1/40: exact {out['H_threshold']['n_1_bound_and_alpha_1_40_exact']}, floating point {out['H_threshold']['n_1_bound_and_alpha_1_40_floating_point']} (one more: the safe side)")
print(f"  n = 100, bound 1/2: threshold {out['H_threshold']['n_100_bound_one_half']}; at c = 0 the exponent is {low_branch:.2f} > ln 40 = {math.log(40):.2f}, which is why only counts above n x bound are searched")

# =========================================================================================== Part I
print("\n== Part I: what Proposition 1 of the draft decides in the census ==")
from qharmony import cyclic  # noqa: E402

family = rows_of("e12_family_by_size.csv")
printed = {}
for n in (4, 8, 12):                                            # for n odd or n = 2 mod 4 the proposition decides every system
    r = cyclic.classify(n)
    spec_n = r["spectrum"]
    dominant_n = spec_n >= spec_n.max(axis=1)[:, None] - 1e-9
    silent = ~dominant_n[:, 0] & ~dominant_n[:, n // 2]         # it speaks only when frequency 0 or n/2 is dominant
    has = r["gain"] > 1e-9                                      # exact classical values; the smallest positive gain of the census is 1.6e-5
    stored_n = next(f for f in family if int(f["degrees"]) == n)
    assert len(spec_n) == int(stored_n["systems"]) and int(has.sum()) == int(stored_n["with an advantage"])
    printed[n] = {"systems": len(spec_n), "with an advantage": int(has.sum()), "the printed proposition is silent on": int(silent.sum()),
                  "of these with an advantage": int((silent & has).sum())}
    print(f"  {n} degrees: {printed[n]}")
total = sum(int(f["systems"]) for f in family)
with_advantage = sum(int(f["with an advantage"]) for f in family)
silent_total = sum(v["the printed proposition is silent on"] for v in printed.values())
silent_adv = sum(v["of these with an advantage"] for v in printed.values())
open_all = {int(f["degrees"]): int(f["not decided by these criteria"]) for f in family if int(f["not decided by these criteria"])}
out["I_census"] = {"systems": total, "with_an_advantage": with_advantage, "by_degrees_with_an_advantage": {f["degrees"]: int(f["with an advantage"]) for f in family},
                   "proposition_1_as_printed_decides": total - silent_total, "is_silent_on": silent_total, "of_these_with_an_advantage": silent_adv,
                   "left_open_by_all_criteria_of_the_supplement": open_all, "degrees_divisible_by_4": printed}
print(f"  {total} systems, {with_advantage} with an advantage. Proposition 1 as printed decides {total - silent_total} and is silent on {silent_total} "
      f"({silent_adv} of them with an advantage); the criteria of the supplement leave {sum(open_all.values())} open {open_all}")
assert total == 797138 and printed[4]["the printed proposition is silent on"] == 0

(OUT / "e14_third_review.json").write_text(json.dumps(out, indent=2))
print(f"\n[{time.time() - t0:.0f} s]")
