"""E9. Do real counterpoint rules give entangled voices an advantage?

The private-note game: a referee picks a valid vertical uniformly at random and tells each voice only its own note;
each voice answers with its next note; they win when the move obeys the first-species rules (qharmony/rulegame.py).

Part A  the twelve games fixed before any was computed: 3 pitch ranges x 4 rule variants, hard range limits and no
        limit on the distance between the voices (E10 adds that limit)
Part B  the follow-up family, chosen after Part A to remove the range limits: the stepwise game on pitch classes,
        nine rule/scale specifications on eight pitch collections, with and without repeated notes
Part C  the diatonic game with generic intervals in closed form (a circulant correlation game)
Part D  C major with exact interval sizes: the strategy of Part C unchanged, then the best planar two-qubit strategy
        (stored for the circuit suite), then an upper bound checked in exact arithmetic
Part E  the one stepwise game of Part A with an advantage (voices in adjacent octaves), in detail
Part F  the undecided games: a longer search for an entangled strategy

For every game: exact classical value; no-signalling value (linear program); and, where these differ, the solver's
value of an NPA relaxation and an explicit entangled strategy (see-saw search), re-checked from its definition.
Three kinds of statement are kept apart in the output:
  achieved    the value of an explicit state and measurements (a lower bound on the entangled value, no solver involved)
  certified   an upper bound from rulegame.certified_upper_bound (the solver only proposes it; it is verified in exact
              integer arithmetic)
  relaxation  the number a semidefinite solver returned for an NPA relaxation: equal to an upper bound only up to the
              solver's tolerance, and sometimes slightly below the achieved value

Writes results/e09_declared_family.csv, e09_circle_family.csv, e09_generic_circle.json, e09_cmajor.json,
e09_adjacent_octaves.json, e09_adjacent_octaves_strategy.json, e09_adjacent_octaves_repeats_strategy.json,
e09_undecided.json and qharmony/data/cmajor_planar_strategy.json
"""

import itertools
import json
import pathlib
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

from qharmony import circuits as qc_  # noqa: E402
from qharmony import counterpoint as cp  # noqa: E402
from qharmony import rulegame as rg  # noqa: E402

pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 44, "display.float_format", lambda x: f"{x:.6f}")
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
COLS = ["verticals", "dead ends", "classical", "classical x verticals", "no-signalling", "NPA 1", "NPA 1+AB", "entangled (explicit strategy)", "advantage",
        "decided by", "solver status"]


def nn(m):
    return f"{NOTE[m % 12]}{m // 12 - 1}"


white_noise_threshold = rg.white_noise_visibility


def export_strategy(game, strategy, path, value, classical):
    rg.export_strategy(game, strategy, path, value, classical, name=nn)


certificate = rg.certificate_summary


def row_of(res):
    return {k: res[k] for k in COLS}


def carry_over(res, game, source_res, source_game):
    """A strategy for the stepwise game is also one for the same game with repeated notes allowed: take the better value."""
    if source_res.get("strategy") is None or res["classical"] > 1 - 1e-9:
        return res
    value = rg.full_strategy_value(game, *rg.expand_strategy(source_game, source_res["strategy"]))
    if res["entangled (explicit strategy)"] is None or value > res["entangled (explicit strategy)"]:
        res["entangled (explicit strategy)"] = value
        res["strategy_from_stepwise_game"] = True
    if res["entangled (explicit strategy)"] > res["classical"] + 1e-6:
        res["advantage"] = True
    return res


# ------------------------------------------------------------------------------------------ Part A
t0 = time.time()
rows, kept = [], {}
STEP, STEP_REPEAT = "stepwise (both move by step)", "stepwise, repeats allowed"
for space, (lower, upper) in rg.PITCH_SPACES.items():
    for variant, melodic in rg.RULE_VARIANTS.items():
        game = rg.private_note_game(lower, upper, melodic)
        res = rg.analyse(game)
        if variant == STEP_REPEAT:
            res = carry_over(res, game, kept[space, STEP], rg.private_note_game(lower, upper, rg.RULE_VARIANTS[STEP]))
        rows.append({"pitch space": space, "rules": variant, **row_of(res)})
        kept[space, variant] = res
        print(f"  [{time.time() - t0:5.0f} s] {space} | {variant}: classical {res['classical']:.6f}, advantage {res['advantage']}", flush=True)
declared = pd.DataFrame(rows)
declared.to_csv(OUT / "e09_declared_family.csv", index=False, float_format="%.6f")
print("== Part A: the twelve games fixed in advance ==")
print(declared.to_string(index=False))

# ------------------------------------------------------------------------------------------ Part B
# nine specifications on eight pitch collections: the first two are two rule systems on the same seven pitch classes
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
rows = []
for name, (scale, generic) in SCALES.items():
    for repeats in (False, True):
        game = rg.circle_game(scale, generic=generic, repeats=repeats)
        res = rg.analyse(game)
        if repeats:
            res = carry_over(res, game, stepwise_res, stepwise_game)
        else:
            stepwise_res, stepwise_game = res, game
        rows.append({"scale": name, "notes": len(scale), "rules": "stepwise, repeats allowed" if repeats else "stepwise", **row_of(res)})
        print(f"  [{time.time() - t0:5.0f} s] {name} | repeats {repeats}: classical {res['classical']:.6f}, advantage {res['advantage']}", flush=True)
circle = pd.DataFrame(rows)
circle.to_csv(OUT / "e09_circle_family.csv", index=False, float_format="%.6f")
print("\n== Part B: the stepwise game on the pitch-class circle ==")
print(circle.to_string(index=False))

# ------------------------------------------------------------------------------------------ Part C
g = rg.circle_game(generic=True)
V = g.labels["verticals"]
const, M, mA, mB = rg.xor_form(g)
value, k, eig = rg.circulant_xor_quantum_value(g)
fourier = rg.fourier_strategy(g)
strategy = qc_.planar_strategy(fourier["state_angle"], fourier["angles_A"], fourier["angles_B"])
checked = rg.check_strategy(g, strategy)
classical, f_plan, g_plan, _ = rg.classical_value(g)
# the classical value again, by a route that shares no code with rulegame: every pair of plans, wins counted by hand
KIND = {0: {(-1, 1), (1, -1)}, 2: {(1, 1), (-1, -1), (1, -1), (-1, 1)}, 4: {(1, -1)}, 5: {(1, 1), (-1, -1), (-1, 1)}}
brute, tallies, histogram = 0, {}, {}
for a in itertools.product((1, -1), repeat=7):
    for b in itertools.product((1, -1), repeat=7):
        t = {d: sum(1 for l in range(7) if (a[l], b[(l + d) % 7]) in wins) for d, wins in KIND.items()}
        tot = sum(t.values())
        histogram[tot] = histogram.get(tot, 0) + 1
        if tot > brute:
            brute, tallies = tot, {}
        if tot == brute:
            key = f"octaves {t[0]}, thirds {t[2]}, fifths {t[4]}, sixths {t[5]}"
            tallies[key] = tallies.get(key, 0) + 1
P, ax, by = rg.behaviour(g, strategy)
names = {0: "octave", 2: "third", 4: "fifth", 5: "sixth"}
per = {v: {"classical plan": 0.0, "entangled": 0.0, "count": 0} for v in names.values()}
for x in range(7):
    for y in range(7):
        if g.pi[x, y] > 0:
            key = names[(y - x) % 7]
            per[key]["count"] += 1
            per[key]["classical plan"] += g.win[x, y, f_plan[x], g_plan[y]]
            per[key]["entangled"] += float((g.win[x, y] * P[x, y]).sum())
for v in per.values():
    v["classical plan"] /= v["count"]
    v["entangled"] /= v["count"]
vis, noise_value = white_noise_threshold(g, strategy, classical)
lam = float(np.abs(eig[k]))
closed = float(np.sqrt(0.25 + (np.cos(2 * np.pi / 7) - np.cos(6 * np.pi / 7)) / 4 + (1 - np.cos(4 * np.pi / 7)) / 8))
generic = {
    "verticals": V,
    "is_an_xor_game_largest_marginal_coefficient": float(max(np.abs(mA).max(), np.abs(mB).max())),
    "constant_times_verticals": const * V,
    "interval_profile_times_verticals": {"octave": float(M[0, 0] * V), "fifth": float(M[0, 4] * V), "sixth": float(M[0, 5] * V), "third": float(M[0, 2] * V)},
    "eigenvalue_magnitudes_times_verticals": [round(float(abs(e)) * V, 9) for e in eig],
    "best_fourier_mode_k": int(k), "second_best_is_the_mirror_mode": int((-k) % 7),
    "largest_eigenvalue_times_verticals": lam * V, "closed_form_for_it": closed, "closed_form_error": abs(lam * V - closed),
    "classical_value": classical, "classical_times_verticals": classical * V, "classical_by_independent_brute_force": brute,
    "number_of_optimal_plans": int(sum(tallies.values())), "wins_by_kind_over_all_optimal_plans": tallies,
    "plans_by_number_of_verticals_won": {str(k_): v for k_, v in sorted(histogram.items())},
    "classical_plan_lower_moves_by_degree": ["up" if v == 0 else "down" for v in f_plan],
    "classical_plan_upper_moves_by_degree": ["up" if v == 0 else "down" for v in g_plan],
    "entangled_value_closed_form": value, "entangled_times_verticals": value * V,
    "entangled_value_of_the_explicit_strategy": checked,
    "relaxation_level_1_solver_value": rg.npa_level_one(g)["bound"], "relaxation_level_1_plus_AB_solver_value": rg.npa_upper_bound(g, "1+AB")["bound"],
    **certificate(g, "1"),
    "no_signalling_value": rg.no_signalling_value(g),
    "strategy": {"state": "(|00> + |11>)/sqrt(2)", "angle_step_per_scale_degree_rad": 2 * np.pi * k / 7, "phase_of_upper_voice_rad": fourier["phase"],
                 "angles_lower_rad": fourier["angles_A"], "angles_upper_rad": fourier["angles_B"]},
    "win_probability_by_interval": per,
    "value_on_white_noise": noise_value, "visibility_needed_for_an_advantage": vis,
}
(OUT / "e09_generic_circle.json").write_text(json.dumps(generic, indent=2))
print("\n== Part C: diatonic scale, generic intervals ==")
print(json.dumps({k_: v for k_, v in generic.items() if k_ != "strategy"}, indent=2))

# ------------------------------------------------------------------------------------------ Part D
generic_game, generic_strategy, generic_value = g, strategy, value
g = rg.circle_game()
V = g.labels["verticals"]
classical = rg.classical_value(g)[0]
# (i) the pair and the measurements of Part C, unchanged, judged by the rules of exact C major.
#     The two games differ in exactly two places: B under F is no longer a vertical, and from C under E the move
#     (lower down, upper up) lands on B under F and no longer wins.
B, C, E, F = 6, 0, 2, 3
assert {(x, y) for x in range(7) for y in range(7) if generic_game.pi[x, y] > 0} - {(x, y) for x in range(7) for y in range(7) if g.pi[x, y] > 0} == {(B, F)}
diff = {(x, y, a, b) for x in range(7) for y in range(7) for a in range(2) for b in range(2)
        if g.pi[x, y] > 0 and g.win[x, y, a, b] != generic_game.win[x, y, a, b]}
assert diff == {(C, E, 1, 0)}, diff
inherited_value = rg.check_strategy(g, generic_strategy)
Pg, _, _ = rg.behaviour(generic_game, generic_strategy)
lost_vertical = float((generic_game.win[B, F] * Pg[B, F]).sum())
lost_move = float(Pg[C, E][1, 0])
inherited_closed = (generic_value * 28 - lost_vertical - lost_move) / 27
inherited_vis, inherited_noise = white_noise_threshold(g, generic_strategy, classical)
# (ii) measurements optimised for C major
planar_value, s_angle, angles_a, angles_b = rg.best_planar_strategy(g, restarts=300, seed=0)
s_angle, angles_a, angles_b = round(s_angle, 6), [round(t, 6) for t in angles_a], [round(t, 6) for t in angles_b]
strategy = qc_.planar_strategy(s_angle, angles_a, angles_b)
checked = rg.check_strategy(g, strategy)
seesaw = rg.check_strategy(g, rg.seesaw_lower_bound(g, d=2, restarts=40, iters=400, seed=1))
vis, noise_value = white_noise_threshold(g, strategy, classical)
cert = certificate(g)
cmajor = {
    "verticals": V, "classical_value": classical, "classical_times_verticals": classical * V,
    "inherited_strategy_value": inherited_value, "inherited_times_verticals": inherited_value * V,
    "inherited_closed_form": inherited_closed, "inherited_closed_form_error": abs(inherited_closed - inherited_value),
    "inherited_loses_on_B_under_F": lost_vertical, "inherited_loses_on_C_under_E_down_up": lost_move,
    "inherited_value_on_white_noise": inherited_noise, "inherited_visibility_needed_for_an_advantage": inherited_vis,
    "planar_strategy_value": checked, "planar_times_verticals": checked * V, "optimiser_reported": planar_value,
    "see_saw_value_general_two_qubit": seesaw, "relaxation_level_1_plus_AB_solver_value": rg.npa_upper_bound(g, "1+AB")["bound"],
    **cert, "gap_between_certified_upper_bound_and_planar_strategy": cert["certified_upper_bound"] - checked,
    "no_signalling_value": rg.no_signalling_value(g),
    "schmidt_probabilities": [float(np.cos(s_angle) ** 2), float(np.sin(s_angle) ** 2)],
    "value_on_white_noise": noise_value, "visibility_needed_for_an_advantage": vis,
}
(ROOT / "qharmony" / "data").mkdir(exist_ok=True)
(ROOT / "qharmony" / "data" / "cmajor_planar_strategy.json").write_text(json.dumps(
    {"state_angle": s_angle, "angles_A": angles_a, "angles_B": angles_b,
     "note": "cos(s)|00> + sin(s)|11>; the voice at scale degree i (C = 0) measures cos(t_i) Z + sin(t_i) X; +1 means one step up. Written by experiments/e09."}, indent=2))
(OUT / "e09_cmajor.json").write_text(json.dumps(cmajor, indent=2))
print("\n== Part D: C major, exact interval sizes ==")
print(json.dumps(cmajor, indent=2))

# ------------------------------------------------------------------------------------------ Part E
space, variant = "separate octaves C3-C4 / C4-C5", "stepwise (both move by step)"
lower, upper_range = rg.PITCH_SPACES[space]
g = rg.private_note_game(lower, upper_range, rg.RULE_VARIANTS[variant])
res = kept[space, variant]
V = g.labels["verticals"]
# the classical value again with the independent rule checker of counterpoint.violations
L, U = list(lower), list(upper_range)
verts = [(l, u) for l in L for u in U if not cp.violations([l], [u])]


def steps(note, rng_):
    i = rng_.index(note)
    return [rng_[j] for j in (i - 1, i + 1) if 0 <= j < len(rng_)]


brute = 0
for fl in itertools.product(*[steps(l, L) for l in L]):
    plan = dict(zip(L, fl))
    brute = max(brute, sum(max(sum(1 for (l, uu) in verts if uu == u and not cp.violations([l, plan[l]], [u, u2])) for u2 in steps(u, U)) for u in U))
strategy = res["strategy"]
vis, noise_value = white_noise_threshold(g, strategy, res["classical"])
cert = certificate(g)
rep_res = kept[space, STEP_REPEAT]
adjacent = {
    "verticals": V, "dead_end_verticals": [f"{nn(l)}-{nn(u)}" for l, u in g.labels["dead_ends"]],
    "classical_value": res["classical"], "classical_times_verticals": res["classical"] * V,
    "classical_by_independent_brute_force": f"{brute}/{len(verts)}",
    "entangled_value_explicit_two_qubit_strategy": res["entangled (explicit strategy)"],
    "entangled_times_verticals": res["entangled (explicit strategy)"] * V,
    "relaxation_level_1_solver_value": res["NPA 1"], "relaxation_level_1_plus_AB_solver_value": res["NPA 1+AB"],
    **cert, "gap_between_certified_upper_bound_and_strategy": cert["certified_upper_bound"] - res["entangled (explicit strategy)"],
    "no_signalling_value": res["no-signalling"],
    "schmidt_probabilities": strategy["schmidt_probabilities"], "entanglement_ebits": strategy["entanglement_ebits"],
    "value_on_white_noise": noise_value, "visibility_needed_for_an_advantage": vis,
    "largest_distance_between_the_voices_semitones": max(u - l for l in L for u in U if not cp.violations([l], [u])),
    "same_game_with_repeated_notes_allowed_achieved": rep_res["entangled (explicit strategy)"],
    "same_game_with_repeated_notes_allowed_relaxation_level_1_solver_value": rep_res["NPA 1"],
}
(OUT / "e09_adjacent_octaves.json").write_text(json.dumps(adjacent, indent=2))


export_strategy(g, strategy, OUT / "e09_adjacent_octaves_strategy.json", res["entangled (explicit strategy)"], res["classical"])
if rep_res.get("strategy") is not None and not rep_res.get("strategy_from_stepwise_game"):
    g_rep = rg.private_note_game(lower, upper_range, rg.RULE_VARIANTS[STEP_REPEAT])
    export_strategy(g_rep, rep_res["strategy"], OUT / "e09_adjacent_octaves_repeats_strategy.json", rep_res["entangled (explicit strategy)"], rep_res["classical"])
print("\n== Part E: voices in adjacent octaves, stepwise ==")
print(json.dumps(adjacent, indent=2))

# ------------------------------------------------------------------------------------------ Part F
SEARCH = ((2, 60), (3, 40))   # (local dimension, restarts) of the see-saw over real strategies
undecided = {}
todo = [(f"{space} | {variant}", rg.private_note_game(*rg.PITCH_SPACES[space], rg.RULE_VARIANTS[variant]), kept[space, variant])
        for (space, variant) in kept if kept[space, variant]["advantage"] is None]
todo += [(f"pitch-class circle, {r['scale']} | {r['rules']}", rg.circle_game(SCALES[r["scale"]][0], generic=SCALES[r["scale"]][1], repeats="repeats" in r["rules"]), r)
         for r in circle.to_dict("records") if not isinstance(r["advantage"], (bool, np.bool_))]
for label, game, res in todo:
    best = max(rg.check_strategy(game, rg.seesaw_lower_bound(game, d=d, restarts=n, iters=150, seed=100 + d, real=True)) for d, n in SEARCH)
    undecided[label] = {"classical_value": res["classical"], "relaxation_level_1_solver_value": res["NPA 1"], "no_signalling_value": res["no-signalling"],
                        "best_entangled_value_found": best, "see_saw_restarts": sum(n for _, n in SEARCH), "local_dimensions": [d for d, _ in SEARCH],
                        "better_than_classical": bool(best > res["classical"] + 1e-6)}
(OUT / "e09_undecided.json").write_text(json.dumps(undecided, indent=2))
print("\n== Part F: undecided games, longer search ==")
print(json.dumps(undecided, indent=2))
print(f"\n[{time.time() - t0:.0f} s]")
