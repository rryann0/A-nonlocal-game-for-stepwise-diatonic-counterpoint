"""E10. Does the advantage in games with real pitch ranges survive a limit on the distance between the voices?

Added after the first independent review (review/QSound_independent_review.md, error 2) and corrected after the second
(review2/): verdicts are now exact or say what they rest on, mirror images share one verdict, every strategy is stored.
Corrected again after the third (review3/): classical values are counted in integers; every "yes" and the gain of each
leader rest on a strategy with rational entries whose success probability is an exact fraction
(rulegame.exact_strategy_value); and the 120 classes of placements are called what they are, mirror classes, with
a separate count of how many different games they hold at most.
The ranged games of E9 Part A order the two voices and test consonance, but let them drift up to two octaves apart.
The textbook used here (Open Music Theory) prefers the voices within an octave, allows brief excursions beyond a tenth
and gives a perfect twelfth as the outer limit. A hard limit of a major tenth is a second, stricter setting chosen
here to see how sensitive the result is; it is not a rule of that textbook.

The limit is applied to the vertical the referee draws and to the vertical the answers form (rule V3 of
qharmony/counterpoint.py). A limit therefore changes the game: it removes verticals and winning moves, and it can
create an advantage as well as remove one. Nothing in this file was fixed before results were seen: Part C is a
search, and is reported with its size and with every game it covered.

Part A  the placement declared in E9 (lower voice C3-C4, upper voice C4-C5) for every limit from an octave to two octaves
Part B  the twelve games declared in E9 Part A under a perfect twelfth (19 semitones) and a major tenth (16)
Part C  a search: stepwise games for 210 placements of two ranges in C major (8 or 10 notes per voice; lower voice
        starting on each note from C3 to B3; upper voice starting 0 to 14 scale steps above it), each with no limit,
        a twelfth and a tenth: 630 games. Inversion about D exchanges the voices and maps every placement to a
        placement with the same game, so the 210 placements fall into 120 mirror classes per limit. Two classes can
        still be the same game: a range of ten notes can ask exactly the verticals of a range of eight, and two
        placements a step apart can have the same table. rulegame.ordered_signature finds such cases; the number
        of different signatures is an upper bound on the number of different games.
Part D  for each limit, the placement with the largest gain found, a proof that no other placement of the search
        has a larger one (where the bounds allow it), and the one under a twelfth in detail

Verdicts in Part C
  yes         an explicit entangled strategy beats the exact classical value by more than 1e-6 (for the game itself
              or for its mirror image, which is the same game). The search scores strategies in floating point; the
              verdict is then confirmed with an exact fraction: the success probability of a valid strategy with
              rational entries next to the one found (rulegame.exact_strategy_value)
  no          exact: a written plan wins every vertical, or an exactly checked bound on the no-signalling value
              equals the classical value
  below 1e-6  no strategy found, and an upper bound checked in exact arithmetic lies within 1e-6 of the classical
              value. This does not prove that there is no advantage, only that one would be smaller than 1e-6
  undecided   anything else
Part B uses rulegame.analyse, as E9 does.

Writes results/e10_adjacent_octaves_by_limit.csv, e10_declared_family_by_limit.csv, e10_placement_search.csv,
e10_summary.json, e10_best_under_twelfth.json, e10_best_under_twelfth_strategy.json, e10_strategies/*.json
"""

import itertools
import json
import pathlib
import sys
import time
import warnings
from fractions import Fraction

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")   # solver accuracy warnings: every verdict rests on a re-checked strategy or an exactly checked bound
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
(OUT / "e10_strategies").mkdir(exist_ok=True)

from qharmony import counterpoint as cp  # noqa: E402
from qharmony import rulegame as rg  # noqa: E402

pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 300, "display.max_colwidth", 60, "display.float_format", lambda x: f"{x:.4f}")
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
STEP = rg.RULE_VARIANTS["stepwise (both move by step)"]
LIMITS = {"none": None, "perfect twelfth": 19, "major tenth": 16}
TOL = 1e-6


def nn(m):
    return f"{NOTE[m % 12]}{m // 12 - 1}"


def span(notes):
    return f"{nn(notes[0])}-{nn(notes[-1])}"


def search(g, restarts, seeds):
    """Best explicit strategy found by the see-saw, re-checked from its definition."""
    best = None
    for d, seed in seeds:                                    # smallest dimension first; a larger one must do better by 1e-9 to replace it
        strat = rg.seesaw_lower_bound(g, d=d, restarts=restarts, iters=300, seed=seed)
        v = rg.check_strategy(g, strat)
        if best is None or v > best[0] + 1e-9:
            best = (v, strat)
    return best


t0 = time.time()

# ------------------------------------------------------------------------------------------ Part A
lower, upper = rg.PITCH_SPACES["separate octaves C3-C4 / C4-C5"]
NAMED = {12: "octave", 16: "major tenth", 19: "perfect twelfth", 24: "none (two octaves)"}
rows = []
for cap in range(24, 11, -1):
    g = rg.private_note_game(lower, upper, STEP, max_span=cap)
    wins, V = rg.classical_wins_exact(g)[:2]
    assert V == g.labels["verticals"]
    c = wins / V
    ns_exact = rg.no_signalling_wins_upper_exact(g)
    row = {"largest distance allowed": NAMED.get(cap, f"{cap} semitones"), "semitones": cap, "verticals": V, "dead ends": len(g.labels["dead_ends"]),
           "classical wins": wins, "no-signalling wins (exact upper bound)": float(ns_exact), "entangled strategy x verticals": None,
           "entangled advantage": "none: no-signalling value = classical value (exact)"}
    if ns_exact > wins:
        best = search(g, 30, ((2, 42), (3, 43)))
        row["entangled strategy x verticals"] = best[0] * V
        exact = rg.exact_strategy_value(g, best[1])
        row["entangled advantage"] = ("yes: explicit strategy" if exact > Fraction(wins, V) + Fraction(1, 10**6) else "possible, none found")
    rows.append(row)
part_a = pd.DataFrame(rows)
part_a.to_csv(OUT / "e10_adjacent_octaves_by_limit.csv", index=False, float_format="%.6f")
print("== Part A: lower voice C3-C4, upper voice C4-C5, both move by step ==")
print(part_a.to_string(index=False))
first_with_advantage = int(part_a[part_a["entangled advantage"].str.startswith("yes")].semitones.min())

# ------------------------------------------------------------------------------------------ Part B
rows = []
for space, (lo, up) in rg.PITCH_SPACES.items():
    for variant, melodic in rg.RULE_VARIANTS.items():
        for name, cap in LIMITS.items():
            if cap is None:
                continue                                     # E9 Part A
            g = rg.private_note_game(lo, up, melodic, max_span=cap)
            res = rg.analyse(g)
            V = res["verticals"]
            rows.append({"pitch space": space, "rules": variant, "limit": name, "verticals": V, "dead ends": res["dead ends"],
                         "classical wins": res["classical"] * V,
                         "no-signalling wins": None if res["no-signalling"] is None else res["no-signalling"] * V,
                         "level-1 relaxation (solver value) x verticals": None if res["NPA 1"] is None else res["NPA 1"] * V,
                         "entangled strategy found x verticals": None if res["entangled (explicit strategy)"] is None else res["entangled (explicit strategy)"] * V,
                         "advantage": {True: "yes", False: "no", None: "undecided"}[res["advantage"]], "decided by": res["decided by"]})
            print(f"  [{time.time() - t0:5.0f} s] {space} | {variant} | {name}: {rows[-1]['advantage']} ({res['decided by']})", flush=True)
part_b = pd.DataFrame(rows)
part_b.to_csv(OUT / "e10_declared_family_by_limit.csv", index=False, float_format="%.6f")
print("\n== Part B: the twelve declared games with a limit on the distance between the voices ==")
print(part_b.to_string(index=False))

# ------------------------------------------------------------------------------------------ Part C
scale = [m for m in range(36, 110) if m % 12 in cp.MAJOR]
first = scale.index(48)                                      # C3
AXIS = scale.index(62)                                       # D4: the white keys are symmetric about D
RANK = {"yes": 3, "no": 2, "below 1e-6": 1, "undecided": 0}


def placement(size, s, off):
    return scale[first + s: first + s + size], scale[first + s + off: first + s + off + size]


def mirror(size, s, off):
    """Inversion about D (with whole octaves added) exchanges the voices and maps the placement (size, s, off) to
    another placement of the search. same_game checks that the two games are then identical."""
    return size, (2 * (AXIS - first) - s - off - size + 1) % 7, off


def same_game(g, h):
    """True iff h is g with every pitch replaced by its inversion and the two voices exchanged: the same verticals
    and the same winning moves under that relabelling, compared entry by entry."""
    xs, ys, la, lb = g.labels["x"], g.labels["y"], list(g.labels["a"]), list(g.labels["b"])
    shift = h.labels["a"][0] + lb[-1]
    inv = lambda q: shift - q
    if sorted(inv(q) for q in lb) != list(h.labels["a"]) or sorted(inv(q) for q in la) != list(h.labels["b"]):
        return False
    hx, hy = {q: i for i, q in enumerate(h.labels["x"])}, {q: i for i, q in enumerate(h.labels["y"])}
    ha, hb = {q: i for i, q in enumerate(h.labels["a"])}, {q: i for i, q in enumerate(h.labels["b"])}
    if g.labels["verticals"] != h.labels["verticals"]:
        return False
    for i, lo in enumerate(xs):
        for j, up in enumerate(ys):
            asked = inv(up) in hx and inv(lo) in hy and h.pi[hx[inv(up)], hy[inv(lo)]] > 0
            if (g.pi[i, j] > 0) != asked:
                return False
            if asked:
                for a, lo2 in enumerate(la):
                    for b, up2 in enumerate(lb):
                        if g.win[i, j, a, b] != h.win[hx[inv(up)], hy[inv(lo)], ha[inv(up2)], hb[inv(lo2)]]:
                            return False
    return True


records, games, strategies = {}, {}, {}
for size in (8, 10):
    for s in range(7):
        for off in range(15):
            low, high = placement(size, s, off)
            for name, cap in LIMITS.items():
                g = rg.private_note_game(low, high, STEP, max_span=cap)
                V = g.labels["verticals"]
                if V == 0:
                    continue
                key = (size, s, off, name)
                wins = rg.classical_wins_exact(g)[0]
                c = wins / V
                row = {"notes per voice": size, "lower voice": span(low), "upper voice": span(high), "lower from (MIDI)": low[0], "upper from (MIDI)": high[0],
                       "upper starts (scale steps above)": off, "limit": name, "mirror image": None,
                       "verticals": V, "dead ends": len(g.labels["dead_ends"]), "classical wins": wins, "no-signalling wins (exact upper bound)": None,
                       "level-1 relaxation (solver value) x verticals": None, "entangled strategy x verticals": None, "local dimension": None,
                       "certified upper bound x verticals": None, "advantage": "no", "decided by": "a written plan wins every vertical", "strategy file": None}
                if wins < V:
                    ns_exact = rg.no_signalling_wins_upper_exact(g)
                    row.update({"no-signalling wins (exact upper bound)": float(ns_exact), "decided by": "no-signalling value = classical value (exact)"})
                    if ns_exact > wins:
                        row["level-1 relaxation (solver value) x verticals"] = rg.npa_level_one(g)["bound"] * V
                        best = search(g, 30, ((2, 42), (3, 43)))
                        if TOL < best[0] - c < 5e-4:         # a gain below 0.05 points usually means a poor local optimum: search harder
                            more = search(g, 300, ((2, 77),))
                            if more[0] > best[0]:
                                best = more
                        row["entangled strategy x verticals"] = best[0] * V
                        if best[0] > c + TOL:
                            row.update({"advantage": "yes", "decided by": "explicit entangled strategy", "local dimension": best[1]["d"]})
                            strategies[key] = (best[1], best[0], c)
                        else:                                # nothing found: is there room at all?
                            cert = rg.certified_upper_bound(g, "1+AB")
                            row["certified upper bound x verticals"] = cert["upper"] * V
                            if cert["upper_exact"] <= Fraction(wins, V) + Fraction(1, 10**6):
                                row.update({"advantage": "below 1e-6", "decided by": "exactly checked upper bound within 1e-6 of the classical value"})
                            else:                            # room left: search harder
                                more = search(g, 300, ((2, 77),))
                                if more[0] > c + TOL:
                                    row.update({"entangled strategy x verticals": more[0] * V, "advantage": "yes", "decided by": "explicit entangled strategy",
                                                "local dimension": more[1]["d"]})
                                    strategies[key] = (more[1], more[0], c)
                                else:
                                    row.update({"advantage": "undecided", "decided by": "undecided"})
                records[key], games[key] = row, g
    print(f"  [{time.time() - t0:5.0f} s] ranges of {size} notes done", flush=True)

exact_value = {}
for key, (strat, value, c) in strategies.items():            # every strategy behind a "yes" is stored and confirmed exactly
    size, s, off, name = key
    low, high = placement(size, s, off)
    path = OUT / "e10_strategies" / f"{name.replace(' ', '-')}_{size}_{span(low)}_{span(high)}.json"
    rg.export_strategy(games[key], strat, path, value, c, name=nn)
    records[key]["strategy file"] = f"results/e10_strategies/{path.name}"
    exact_value[key] = rg.exact_strategy_value(games[key], strat)
    assert abs(float(exact_value[key]) - value) < 1e-7
    assert exact_value[key] > Fraction(records[key]["classical wins"], records[key]["verticals"]) + Fraction(1, 10**6), key
smallest_exact_gain = min(exact_value[k] - Fraction(records[k]["classical wins"], records[k]["verticals"]) for k in exact_value)
print(f"  every one of the {len(exact_value)} stored strategies has a rational neighbour whose exact success probability beats the classical "
      f"value; smallest exact gain {float(smallest_exact_gain):.3e}")

# mirror images are the same game and get one verdict: the better-supported one of the two
signatures = {name: {} for name in LIMITS}                   # name-free description of a game -> its placements
for key, g in games.items():
    sig, mirrored = rg.ordered_signature(g)
    signatures[key[3]].setdefault(min(sig, mirrored), []).append(key)
classes, transferred = {name: set() for name in LIMITS}, 0
for key in sorted(records):
    size, s, off, name = key
    twin = (*mirror(size, s, off), name)
    classes[name].add(min(key, twin))
    low2, high2 = placement(*twin[:3])
    records[key]["mirror image"] = "itself" if twin == key else f"{span(low2)} / {span(high2)}"
    if not key < twin:
        continue
    a, b = records[key], records[twin]
    assert same_game(games[key], games[twin]) and a["verticals"] == b["verticals"] and a["classical wins"] == b["classical wins"]
    assert min(rg.ordered_signature(games[key])) == min(rg.ordered_signature(games[twin]))    # the signature sees the mirror image as the same game
    src, dst = (a, b) if (RANK[a["advantage"]], a["entangled strategy x verticals"] or 0) >= (RANK[b["advantage"]], b["entangled strategy x verticals"] or 0) else (b, a)
    differs = src["advantage"] != dst["advantage"] or (src["advantage"] == "yes" and src["entangled strategy x verticals"] > dst["entangled strategy x verticals"] + 1e-9 * src["verticals"])
    if differs:
        transferred += 1
        for col in ("advantage", "entangled strategy x verticals", "local dimension", "certified upper bound x verticals", "strategy file"):
            dst[col] = src[col]
        dst["decided by"] = src["decided by"] + " (for its mirror image, the same game)"
print(f"  mirror pairs in which one member's verdict or value was taken from the other: {transferred}")

scan = pd.DataFrame([records[k] for k in sorted(records)])
scan["gain (verticals)"] = scan["entangled strategy x verticals"] - scan["classical wins"]
scan["gain (percentage points)"] = 100 * scan["gain (verticals)"] / scan["verticals"]
scan.loc[scan.advantage != "yes", ["gain (verticals)", "gain (percentage points)"]] = np.nan
scan.to_csv(OUT / "e10_placement_search.csv", index=False, float_format="%.6f")
placements = scan[["notes per voice", "lower voice", "upper voice"]].drop_duplicates()
VERDICTS = ["yes", "no", "below 1e-6", "undecided"]
tally = scan.groupby(["limit", "advantage"]).size().unstack(fill_value=0).reindex(list(LIMITS)).reindex(columns=VERDICTS, fill_value=0)
distinct = {name: {v: 0 for v in VERDICTS} for name in LIMITS}
for name in LIMITS:
    for rep in classes[name]:
        distinct[name][records[rep]["advantage"]] += 1
print("\n== Part C: placements of two ranges, both voices move by step ==")
print(f"{len(placements)} placements, {len(scan)} games; mirror classes per limit: { {k: len(v) for k, v in classes.items()} }")
print(tally.to_string())
print("mirror classes by verdict:", distinct)
different = {}
for name in LIMITS:
    groups = list(signatures[name].values())
    for group in groups:                                     # placements with one signature are one game: one verdict, one classical value
        assert len({(records[k]["verticals"], records[k]["classical wins"]) for k in group}) == 1
        assert len({records[k]["advantage"] for k in group}) == 1, group
    merged = [grp for grp in groups if len({min(k, (*mirror(*k[:3]), name)) for k in grp}) > 1]
    different[name] = {"signatures": len(groups), "with an advantage": sum(records[grp[0]]["advantage"] == "yes" for grp in groups),
                       "signatures shared by more than one mirror class": len(merged),
                       "verdicts of those": sorted({records[grp[0]]["advantage"] for grp in merged}),
                       "example": [f"{records[k]['notes per voice']}: {records[k]['lower voice']} / {records[k]['upper voice']}" for k in sorted(merged[0])] if merged else []}
print("different games at most (placements with the same questions in pitch order and the same winning steps are one game):")
print(json.dumps(different, indent=1))
print(scan.groupby(["limit", "decided by"]).size().to_string())
yes = scan[scan.advantage == "yes"].sort_values(["limit", "gain (percentage points)"], ascending=[True, False])
print("\nplacements with an entangled advantage:")
print(yes[["limit", "lower voice", "upper voice", "mirror image", "verticals", "dead ends", "classical wins", "entangled strategy x verticals", "local dimension",
           "no-signalling wins (exact upper bound)", "gain (percentage points)"]].to_string(index=False))
verdict_of = {(r["notes per voice"], r["lower voice"], r["upper voice"], r["limit"]): r["advantage"] for r in scan.to_dict("records")}
also_without_limit = {name: int(sum(verdict_of[r["notes per voice"], r["lower voice"], r["upper voice"], "none"] == "yes"
                                    for r in scan[(scan.limit == name) & (scan.advantage == "yes")].to_dict("records"))) for name in LIMITS if LIMITS[name]}
print("of the placements with an advantage under a limit, those that also have one without a limit:", also_without_limit)

# ------------------------------------------------------------------------------------------ Part D
MAX_CERTIFICATES = 30


def is_largest(name, leader_key):
    """Try to prove that no other game of the search under this limit has a larger gain (entangled minus classical
    success probability) than the leader has achieved. Every bound used is checked in exact arithmetic: first the
    no-signalling bound, then, where that is not enough, the level-1 and level-1+AB bounds of P10."""
    lead = records[leader_key]
    lead_gain = exact_value[leader_key] - Fraction(lead["classical wins"], lead["verticals"])    # an exact fraction, a lower bound on the leader's gain
    leader_class = min(leader_key, (*mirror(*leader_key[:3]), name))
    by = {"exact no (gain 0)": 0, "no-signalling bound": 0, "level-1 bound": 0, "level-1+AB bound": 0, "not settled": 0}
    largest_rival, certificates = Fraction(0), 0
    for rep in sorted(classes[name]):
        if rep == leader_class:
            continue
        r, g = records[rep], games[rep]
        if r["advantage"] == "no":
            by["exact no (gain 0)"] += 1
            continue
        V, wins = r["verticals"], r["classical wins"]
        room = (rg.no_signalling_wins_upper_exact(g) - wins) / V
        how = "no-signalling bound"
        for level in ("1", "1+AB"):
            if room < lead_gain or certificates >= MAX_CERTIFICATES:
                break
            certificates += 1
            room = min(room, rg.certified_upper_bound(g, level)["upper_exact"] - Fraction(wins, V))
            how = f"level-{level} bound"
        if room < lead_gain:
            by[how] += 1
            largest_rival = max(largest_rival, room)
        else:
            by["not settled"] += 1
    return {"proved": by["not settled"] == 0, "other_mirror_classes_compared": len(classes[name]) - 1, "settled_by": by,
            "largest_upper_bound_on_a_rival_gain_percentage_points": float(100 * largest_rival),
            "largest_upper_bound_on_a_rival_gain_exact": f"{largest_rival.numerator}/{largest_rival.denominator}",
            "leader_gain_percentage_points": float(100 * lead_gain),
            "leader_gain_exact_lower_bound": f"{lead_gain.numerator}/{lead_gain.denominator}"}


best_by_limit = {}
for name in LIMITS:
    key = max((k for k in strategies if k[3] == name), key=lambda k: strategies[k][1] - strategies[k][2])   # largest gain in success probability
    strat, value, classical = strategies[key]
    g = games[key]
    cert = rg.certificate_summary(g)
    largest = is_largest(name, key)
    print(f"  [{time.time() - t0:5.0f} s] {name}: leader {records[key]['lower voice']} / {records[key]['upper voice']}; largest gain of the search proved: {largest['proved']} {largest['settled_by']}", flush=True)
    best_by_limit[name] = {"lower_voice": records[key]["lower voice"], "upper_voice": records[key]["upper voice"], "mirror_image": records[key]["mirror image"],
                           "verticals": int(records[key]["verticals"]),
                           "classical_times_verticals": classical * g.labels["verticals"], "achieved_times_verticals": value * g.labels["verticals"],
                           "certified_upper_bound_times_verticals": cert["certified_upper_bound"] * g.labels["verticals"],
                           "certified_minus_achieved": cert["certified_upper_bound"] - value,
                           "gain_percentage_points": 100 * (value - classical), "largest_gain_of_the_search": largest}
    if name == "perfect twelfth":
        twelfth = (g, strat, value, classical, cert, largest)
g, strat, value, classical, cert, largest = twelfth
low, high = list(g.labels["a"]), list(g.labels["b"])
V = g.labels["verticals"]

# the classical value again, with the rules written out here and no code from qharmony
CONSONANT, PERFECT, CAP = {0, 3, 4, 7, 8, 9}, {0, 7}, 19


def vertical_ok(lo, up):
    return lo < up <= lo + CAP and (up - lo) % 12 in CONSONANT


def move_ok(lo, up, lo2, up2):
    if not vertical_ok(lo2, up2):
        return False
    before, after = (up - lo) % 12, (up2 - lo2) % 12
    if before in PERFECT and after == before:                 # the same perfect consonance twice, both voices moving
        return False
    if after in PERFECT and (lo2 > lo) == (up2 > up):         # similar motion into a perfect consonance
        return False
    return True


def neighbours(note, rng_):
    i = rng_.index(note)
    return [rng_[j] for j in (i - 1, i + 1) if 0 <= j < len(rng_)]


verts = [(lo, up) for lo in low for up in high if vertical_ok(lo, up)]
brute = 0
for plan in itertools.product(*[neighbours(lo, low) for lo in low]):
    f = dict(zip(low, plan))
    brute = max(brute, sum(max(sum(1 for (lo, uu) in verts if uu == up and move_ok(lo, up, f[lo], up2)) for up2 in neighbours(up, high)) for up in high))
vis, noise_value = rg.white_noise_visibility(g, strat, classical)
detail = {
    "found_by": "search over 210 placements x 3 limits (Part C); largest gain among those with a perfect-twelfth limit",
    "largest_gain_of_the_210_placements_under_a_twelfth": largest,
    "lower_voice": [nn(m) for m in low], "upper_voice": [nn(m) for m in high], "largest_distance_allowed_semitones": CAP,
    "verticals": V, "dead_end_verticals": [f"{nn(lo)}-{nn(up)}" for lo, up in g.labels["dead_ends"]],
    "classical_value": classical, "classical_times_verticals": classical * V, "classical_by_independent_brute_force": f"{brute}/{len(verts)}",
    "entangled_value_explicit_strategy": value, "entangled_times_verticals": value * V, "local_dimension": strat["d"],
    "schmidt_probabilities": strat["schmidt_probabilities"], "entanglement_ebits": strat["entanglement_ebits"],
    **cert,
    "no_signalling_value": rg.no_signalling_value(g), "no_signalling_wins_exact_upper_bound": str(rg.no_signalling_wins_upper_exact(g)),
    "relaxation_level_1_solver_value": rg.npa_level_one(g)["bound"],
    "value_on_white_noise": noise_value, "visibility_needed_for_an_advantage": vis,
}
detail["certified_upper_bound_times_verticals"] = detail["certified_upper_bound"] * V
detail["gap_between_certified_upper_bound_and_strategy"] = detail["certified_upper_bound"] - value
(OUT / "e10_best_under_twelfth.json").write_text(json.dumps(detail, indent=2))
rg.export_strategy(g, strat, OUT / "e10_best_under_twelfth_strategy.json", value, classical, name=nn)
print("\n== Part D: the placement with the largest advantage under a perfect twelfth ==")
print(json.dumps(detail, indent=2))

positives = scan[scan.advantage == "yes"]
summary = {
    "placements": int(len(placements)), "games": int(len(scan)),
    "by_limit": {name: {k_: int(v_) for k_, v_ in tally.loc[name].items()} for name in LIMITS},
    "mirror_classes_by_limit": {name: {"classes": len(classes[name]), **distinct[name]} for name in LIMITS},
    "different_games_at_most_by_limit": different,
    "smallest_exact_gain_of_a_stored_strategy": float(smallest_exact_gain),
    "mirror_pairs_with_a_transferred_verdict_or_value": transferred,
    "decided_by": {name: {k_: int(v_) for k_, v_ in scan[scan.limit == name]["decided by"].value_counts().items()} for name in LIMITS},
    "positives_also_positive_without_a_limit": also_without_limit,
    "positives_by_local_dimension": {str(int(k_)): int(v_) for k_, v_ in positives["local dimension"].value_counts().items()},
    "positives_with_a_gain_below_0.01_points": int((positives["gain (percentage points)"] < 0.01).sum()),
    "strategies_stored": len(strategies),
    "declared_placement_first_limit_with_an_advantage_semitones": first_with_advantage,
    "best_by_limit": best_by_limit,
    "declared_family_by_limit": {name: {k_: int(v_) for k_, v_ in part_b[part_b.limit == name].advantage.value_counts().items()} for name in LIMITS if LIMITS[name]},
}
(OUT / "e10_summary.json").write_text(json.dumps(summary, indent=2))
print("\n" + json.dumps(summary, indent=2))
print(f"\n[{time.time() - t0:.0f} s]")
