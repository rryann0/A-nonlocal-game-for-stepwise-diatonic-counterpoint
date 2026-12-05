"""s07. Games with pitch ranges and the survey (draft, Sections 5 and 6; RESULTS.md E9 to E11), rebuilt here from the
rule text: verticals, dead ends, exact classical values, exact bounds on the no-signalling value from a dual point
of my own, the stored strategies re-scored from the Born rule, and the claim that the best placement under a twelfth
is the best of the search.

Third review. Nothing is imported from the package under review; its result tables and stored strategies are read as
data and compared with what is computed here.
Run:  python -I s07_ranged_games.py /path/to/qsound-paper
"""
import csv
import itertools
import json
import math
import pathlib
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

import r3common as rc

PKG = pathlib.Path(sys.argv[1])
RES = PKG / "results"
FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def section(t):
    print("\n== " + t + " ==")


t_start = time.time()
CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
WHITE = [m for m in range(36, 110) if m % 12 in (0, 2, 4, 5, 7, 9, 11)]


def nn(m):
    return f"{NOTE[m % 12]}{m // 12 - 1}"


def midi(name):
    return 12 * (int(name[-1]) + 1) + NOTE.index(name[:-1])


class Game:
    """Uniform over the keys of win; win[(x, y)] = set of winning (a, b); every question has the answers `moves`."""

    def __init__(self, nx, ny, moves, win, labels=None):
        self.nx, self.ny, self.moves, self.win = nx, ny, tuple(moves), win
        self.V = len(win)
        self.labels = labels or {}
        self.dead = sorted(q for q, w in win.items() if not w)

    def table(self):
        na = len(self.moves)
        T = np.zeros((self.nx, na, self.ny, na), dtype=np.int16)
        for (x, y), w in self.win.items():
            for (a, b) in w:
                T[x, self.moves.index(a), y, self.moves.index(b)] = 1
        return T

    def classical_wins(self, limit=200000):
        """Exact: every plan of the x voice, best reply of the y voice note by note."""
        T, na = self.table(), len(self.moves)
        inner, size = 0, 1
        while inner < self.nx and size * na <= limit:
            size *= na
            inner += 1
        outer_notes, inner_notes = list(range(self.nx - inner)), list(range(self.nx - inner, self.nx))
        acc = np.zeros((1, self.ny, na), dtype=np.int16)
        for x in inner_notes:
            acc = (acc[:, None, :, :] + T[x][None, :, :, :]).reshape(-1, self.ny, na)
        best = -1
        for plan in itertools.product(range(na), repeat=len(outer_notes)):
            cur = acc
            if outer_notes:
                cur = acc + sum(T[x, plan[i]] for i, x in enumerate(outer_notes))[None]
            best = max(best, int(cur.max(axis=2).sum(axis=1).max()))
        return best

    def ns_upper_exact(self):
        """An exact upper bound on the number of verticals won by any behaviour without signalling.
        Numbers s[e, a], t[e, b] with s + t >= win on every asked pair e = (x, y) give, for every such behaviour,
            wins <= sum_e sum_ab (s_ea + t_eb) p(ab|e) = sum_x sum_a pA(a|x) S_x(a) + sum_y sum_b pB(b|y) T_y(b)
                 <= sum_x max_a S_x(a) + sum_y max_b T_y(b),     S_x(a) = sum over e at x of s_ea, likewise T_y(b).
        A linear program proposes s and t; they are rounded to fractions, repaired so that s + t >= win holds exactly,
        and the bound is evaluated in fractions."""
        edges = sorted(self.win)
        E, na = len(edges), len(self.moves)
        ns_, nt = E * na, E * na
        nvar = ns_ + nt + self.nx + self.ny
        rows, rhs = [], []
        for e, q in enumerate(edges):
            for ia, a in enumerate(self.moves):
                for ib, b in enumerate(self.moves):
                    rows.append({e * na + ia: -1.0, ns_ + e * na + ib: -1.0})
                    rhs.append(-1.0 if (a, b) in self.win[q] else 0.0)
        for x in range(self.nx):
            mine = [e for e, q in enumerate(edges) if q[0] == x]
            for ia in range(na):
                rows.append({**{e * na + ia: 1.0 for e in mine}, ns_ + nt + x: -1.0})
                rhs.append(0.0)
        for y in range(self.ny):
            mine = [e for e, q in enumerate(edges) if q[1] == y]
            for ib in range(na):
                rows.append({**{ns_ + e * na + ib: 1.0 for e in mine}, ns_ + nt + self.nx + y: -1.0})
                rhs.append(0.0)
        A = lil_matrix((len(rows), nvar))
        for r, c in enumerate(rows):
            for k, v in c.items():
                A[r, k] = v
        cost = np.zeros(nvar)
        cost[ns_ + nt:] = 1.0
        res = linprog(cost, A_ub=A.tocsr(), b_ub=rhs, bounds=(None, None), method="highs")
        assert res.success, res.message
        z = res.x
        best = None
        for den in (1, 2, 3, 4, 6, 12, 24, 60, 120, 840, 10 ** 4, 10 ** 6):
            s = [[F(float(z[e * na + ia])).limit_denominator(den) for ia in range(na)] for e in range(E)]
            t = [[F(float(z[ns_ + e * na + ib])).limit_denominator(den) for ib in range(na)] for e in range(E)]
            for e, q in enumerate(edges):
                short = max((1 if (a, b) in self.win[q] else 0) - s[e][ia] - t[e][ib] for ia, a in enumerate(self.moves) for ib, b in enumerate(self.moves))
                if short > 0:
                    s[e] = [v + short for v in s[e]]
            bound = F(0)
            for x in range(self.nx):
                mine = [e for e, q in enumerate(edges) if q[0] == x]
                if mine:
                    bound += max(sum(s[e][ia] for e in mine) for ia in range(na))
            for y in range(self.ny):
                mine = [e for e, q in enumerate(edges) if q[1] == y]
                if mine:
                    bound += max(sum(t[e][ib] for e in mine) for ib in range(na))
            if best is None or bound < best:
                best = bound
        return best

    def as_bin(self):
        assert self.moves == (1, -1)
        return rc.BinGame(self.nx, self.ny, self.win)

    def level1_upper(self):
        """Exact upper bound on the wins of any quantum strategy from the first NPA level with positivity (two answers)."""
        bg = self.as_bin()
        const, N, nA, nB = bg.affine_form()
        sv, U = rc.level1_with_positivity(N, nA, nB, bg.verticals)
        return const + U / 4


def ranged_game(lower, upper, cap=None, repeats=False):
    """Each voice has a range of white keys and moves one scale step inside it (or stays, with repeats). Verticals:
    lower below upper (no unison, no crossing), a consonance by size in semitones, at most `cap` semitones apart;
    the same holds for the vertical reached. No parallel perfect consonances; none entered by similar motion."""
    moves = (1, -1, 0) if repeats else (1, -1)

    def step(note, rng_, a):
        i = rng_.index(note) + a
        return rng_[i] if 0 <= i < len(rng_) else None

    def vok(l, u):
        return l < u and (cap is None or u - l <= cap) and (u - l) % 12 in CONS

    win = {}
    for xi, l in enumerate(lower):
        for yi, u in enumerate(upper):
            if not vok(l, u):
                continue
            w = set()
            for a in moves:
                for b in moves:
                    if a == 0 and b == 0:
                        continue
                    l2, u2 = step(l, lower, a), step(u, upper, b)
                    if l2 is None or u2 is None or not vok(l2, u2):
                        continue
                    i1, i2 = (u - l) % 12, (u2 - l2) % 12
                    if i1 in PERF and i2 == i1 and a != 0 and b != 0:
                        continue
                    if i2 in PERF and a == b and a != 0:
                        continue
                    w.add((a, b))
            win[(xi, yi)] = w
    return Game(len(lower), len(upper), moves, win, {"lower": list(lower), "upper": list(upper), "cap": cap})


def circle_game(scale, generic=False, repeats=False, spelled=False):
    """Pitch classes of a scale, one scale step per voice, no register (equal pitch classes form an octave)."""
    n = len(scale)
    moves = (1, -1, 0) if repeats else (1, -1)
    sizes = {0: (0,), 2: (3, 4), 4: (7,), 5: (8, 9)}

    def interval(l, u):
        if generic:
            return {0: 0, 2: 4, 4: 7, 5: 9}.get((u - l) % n, 1)
        semis = (scale[u % n] - scale[l % n]) % 12
        if spelled and semis not in sizes.get((u - l) % n, ()):
            return 1
        return semis

    win = {}
    for l in range(n):
        for u in range(n):
            before = interval(l, u)
            if before not in CONS:
                continue
            w = set()
            for a in moves:
                for b in moves:
                    if a == 0 and b == 0:
                        continue
                    after = interval(l + a, u + b)
                    if after not in CONS:
                        continue
                    if before in PERF and after == before and a != 0 and b != 0:
                        continue
                    if after in PERF and a == b and a != 0:
                        continue
                    w.add((a, b))
            win[(l, u)] = w
    return Game(n, n, moves, win)


def diatonic(lo, hi):
    return [m for m in range(lo, hi + 1) if m in WHITE]


def rows(name):
    with open(RES / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# ------------------------------------------------------------------------------------------------------------
section("1. The survey on the pitch-class circle (E9 Part B; E11): 18 games and the spelled variants")
SCALES = {"diatonic, generic intervals": ((0, 2, 4, 5, 7, 9, 11), True), "major (every diatonic mode)": ((0, 2, 4, 5, 7, 9, 11), False),
          "melodic minor": ((0, 2, 3, 5, 7, 9, 11), False), "harmonic minor": ((0, 2, 3, 5, 7, 8, 11), False),
          "harmonic major": ((0, 2, 4, 5, 7, 8, 11), False), "pentatonic": ((0, 2, 4, 7, 9), False), "whole tone": ((0, 2, 4, 6, 8, 10), False),
          "octatonic": ((0, 1, 3, 4, 6, 7, 9, 10), False), "chromatic": (tuple(range(12)), False)}
mismatch = 0
ns_equal = perfect = 0
for r in rows("e09_circle_family.csv"):
    scale, generic = SCALES[r["scale"]]
    g = circle_game(scale, generic=generic, repeats="repeats" in r["rules"])
    cw = g.classical_wins()
    ns = g.ns_upper_exact() if cw < g.V else F(g.V)
    ok = (g.V, len(g.dead), cw) == (int(r["verticals"]), int(r["dead ends"]), int(round(float(r["classical x verticals"]))))
    if r["no-signalling"]:
        ok &= abs(float(ns) / g.V - float(r["no-signalling"])) < 1e-6
    mismatch += not ok
    how = "written plan wins every vertical" if cw == g.V else ("no-signalling bound = classical (exact)" if ns == cw else f"no-signalling bound {ns} > classical")
    perfect += cw == g.V
    ns_equal += (cw < g.V and ns == cw)
    stored = "yes" if r["advantage"] == "True" else ("undecided" if r["decided by"].startswith("undecided") else "no")
    print(f"  {r['scale']:28s} {r['rules']:26s} verticals {g.V:2d} dead ends {len(g.dead):2d} classical {cw:2d} | {how:44s} | package verdict: {stored}")
    if stored == "no" and "closed form" not in r["decided by"]:
        check(cw == g.V or ns == cw, f"'{r['scale']}, {r['rules']}': provably no advantage, reproduced here")
check(mismatch == 0, "all 18 circle games: verticals, dead ends, classical wins and no-signalling values as in the package's table")
for r in rows("e11_interval_spelling.csv"):
    if r["scale"].startswith("major"):
        continue
    scale = SCALES[r["scale"]][0]
    g = circle_game(scale, repeats="repeats" in r["rules"], spelled=True)
    cw = g.classical_wins()
    ns = g.ns_upper_exact()
    check((g.V, cw) == (int(r["verticals (spelled)"]), int(r["classical wins (spelled)"])) and ns == cw,
          f"spelled, {r['scale']}, {r['rules']}: {g.V} verticals, classical {cw}, no-signalling bound {ns}: no advantage (exact)")

# ------------------------------------------------------------------------------------------------------------
section("2. The stepwise games with pitch ranges that were fixed in advance (E9 Part A), and every limit (E10 Part A)")
SPACES = {"shared octave C4-C5": (diatonic(60, 72), diatonic(60, 72)), "shared two octaves C3-C5": (diatonic(48, 72), diatonic(48, 72)),
          "separate octaves C3-C4 / C4-C5": (diatonic(48, 60), diatonic(60, 72))}
for r in rows("e09_declared_family.csv"):
    if not r["rules"].startswith("stepwise"):
        continue                                    # the games with leaps are not rebuilt here
    lo, up = SPACES[r["pitch space"]]
    g = ranged_game(lo, up, None, repeats="repeats" in r["rules"])
    cw = g.classical_wins()
    ns = g.ns_upper_exact()
    ok = (g.V, len(g.dead), cw) == (int(r["verticals"]), int(r["dead ends"]), int(round(float(r["classical x verticals"])))) and abs(float(ns) / g.V - float(r["no-signalling"])) < 1e-6
    print(f"  {r['pitch space']:32s} {r['rules']:30s} verticals {g.V} dead ends {len(g.dead)} classical {cw} no-signalling bound {ns}")
    check(ok, "... as in the package's table")
lo, up = SPACES["separate octaves C3-C4 / C4-C5"]
g24 = ranged_game(lo, up, None)
print("  dead ends of C3-C4 under C4-C5:", [f"{nn(lo[x])}-{nn(up[y])}" for x, y in g24.dead], "; largest distance between the voices:", max(up[y] - lo[x] for x, y in g24.win), "semitones")
first_with_room = None
for r in rows("e10_adjacent_octaves_by_limit.csv"):
    cap = int(r["semitones"])
    g = ranged_game(lo, up, cap)
    cw = g.classical_wins()
    ns = g.ns_upper_exact()
    ok = (g.V, len(g.dead), cw) == (int(r["verticals"]), int(r["dead ends"]), int(r["classical wins"])) and abs(float(ns) - float(r["no-signalling wins (exact upper bound)"])) < 1e-9
    ok &= (ns == cw) == r["entangled advantage"].startswith("none")
    if ns > cw:
        first_with_room = cap if first_with_room is None else min(first_with_room, cap)
    print(f"  limit {cap:2d} semitones: verticals {g.V}, dead ends {len(g.dead)}, classical {cw}, no-signalling bound {ns}" + ("" if ok else "   <-- differs from the package"))
    if not ok:
        FAILED.append(f"E10 Part A, limit {cap}")
check(first_with_room == 21, "the placement fixed in advance: for every limit below 21 semitones (the twelfth included) the exact no-signalling bound equals the classical value")

# ------------------------------------------------------------------------------------------------------------
section("3. The search: 210 placements under three limits (E10 Part C)")
LIMITS = {"none": None, "perfect twelfth": 19, "major tenth": 16}
search = rows("e10_placement_search.csv")
games, mine = {}, {}
t0 = time.time()
bad = 0
for r in search:
    size, lo0, up0 = int(r["notes per voice"]), int(r["lower from (MIDI)"]), int(r["upper from (MIDI)"])
    low = WHITE[WHITE.index(lo0): WHITE.index(lo0) + size]
    high = WHITE[WHITE.index(up0): WHITE.index(up0) + size]
    key = (size, lo0, up0, r["limit"])
    g = ranged_game(low, high, LIMITS[r["limit"]])
    cw = g.classical_wins()
    ns = g.ns_upper_exact() if cw < g.V else F(g.V)
    games[key], mine[key] = g, {"V": g.V, "classical": cw, "ns": ns, "row": r}
    ok = (g.V, len(g.dead), cw) == (int(r["verticals"]), int(r["dead ends"]), int(r["classical wins"]))
    if r["no-signalling wins (exact upper bound)"]:
        ok &= abs(float(ns) - float(r["no-signalling wins (exact upper bound)"])) < 1e-9
    bad += not ok
placements = {(k[0], k[1], k[2]) for k in games}
print(f"  {len(games)} games on {len(placements)} placements rebuilt and solved [{time.time() - t0:.0f} s]")
check(bad == 0, "verticals, dead ends, exact classical wins and exact no-signalling bounds agree with the package's table in all 630 rows")
for lim in LIMITS:
    ks = [k for k in games if k[3] == lim]
    exact_no = [k for k in ks if mine[k]["classical"] == mine[k]["V"] or mine[k]["ns"] == mine[k]["classical"]]
    pkg_no = [k for k in ks if mine[k]["row"]["advantage"] == "no"]
    print(f"  {lim:16s}: provably no advantage here in {len(exact_no)} placements (a perfect plan in {sum(mine[k]['classical'] == mine[k]['V'] for k in ks)}); the package says 'no' for {len(pkg_no)}")
    check(set(exact_no) == set(pkg_no), f"{lim}: the same placements are exact 'no' here and in the package")

# the stored strategies, re-scored from the Born rule on the games rebuilt here


def load_strategy(path):
    d = json.loads(path.read_text())
    cm = lambda m: np.array([[complex(z[0], z[1]) for z in row] for row in m])
    psi = cm(d["psi"])
    E = {midi(x): {midi(y): cm(op) for y, op in v.items()} for x, v in d["lower_voice"].items()}
    Fm = {midi(x): {midi(y): cm(op) for y, op in v.items()} for x, v in d["upper_voice"].items()}
    return psi, E, Fm, d


def score(g, psi, E, Fm):
    low, high = g.labels["lower"], g.labels["upper"]
    dim = psi.shape[0]
    assert abs(np.linalg.norm(psi) - 1) < 1e-9
    for ops in list(E.values()) + list(Fm.values()):
        assert np.allclose(sum(ops.values()), np.eye(dim), atol=1e-8)
        assert all(np.allclose(m, m.conj().T, atol=1e-8) and np.linalg.eigvalsh((m + m.conj().T) / 2).min() > -1e-8 for m in ops.values())
    tot = 0.0
    for (x, y), w in g.win.items():
        for (a, b) in w:
            l2, u2 = low[x + a], high[y + b]
            if l2 in E[low[x]] and u2 in Fm[high[y]]:
                tot += float(np.real(np.einsum("ij,ik,jl,kl->", psi.conj(), E[low[x]][l2], Fm[high[y]][u2], psi)))
    return tot


yes_rows = [k for k in games if mine[k]["row"]["advantage"] == "yes"]
scored, worst_diff, min_gain = {}, 0.0, 1.0
for path in sorted((RES / "e10_strategies").glob("*.json")):
    lim, size, lo_name, up_name = path.stem.split("_")
    lim = {"none": "none", "perfect-twelfth": "perfect twelfth", "major-tenth": "major tenth"}[lim]
    key = (int(size), midi(lo_name.split("-")[0]), midi(up_name.split("-")[0]), lim)
    psi, E, Fm, d = load_strategy(path)
    val = score(games[key], psi, E, Fm)
    scored[key] = val
    worst_diff = max(worst_diff, abs(val / games[key].V - d["value"]))
    min_gain = min(min_gain, val / games[key].V - mine[key]["classical"] / games[key].V)
print(f"  {len(scored)} stored strategies re-scored: largest difference from the stored value {worst_diff:.1e}; smallest gain over the exact classical value {100 * min_gain:.5f} points")
check(worst_diff < 1e-9 and min_gain > 1e-6, "every stored strategy is a valid quantum strategy, reproduces its value, and beats the exact classical value by more than 1e-6")


def signature(g):
    """The game as a set of (lower pitch, upper pitch, winning moves), pitches counted from the lowest pitch that occurs
    in a vertical, so that notes of a range that are never asked do not matter."""
    low, high = g.labels["lower"], g.labels["upper"]
    base = min(low[x] for (x, y) in g.win)
    return frozenset((low[x] - base, high[y] - base, frozenset(w)) for (x, y), w in g.win.items())


def mirror_signature(g):
    low, high = g.labels["lower"], g.labels["upper"]
    top = max(high[y] for (x, y) in g.win)                    # inversion p -> top - p exchanges the voices
    return frozenset((top - high[y], top - low[x], frozenset((-b, -a) for (a, b) in w)) for (x, y), w in g.win.items())


classes, distinct_counts = {}, {}
for lim in LIMITS:
    cl = {}
    for k in games:
        if k[3] == lim:
            s1, s2 = signature(games[k]), mirror_signature(games[k])
            cl.setdefault(min((s1, s2), key=lambda s: sorted((a, b, sorted(w)) for a, b, w in s)), []).append(k)
    classes[lim] = cl
    # the package's count: a placement and its mirror image (as named in its table) are one game
    pairs = {frozenset({(mine[k]["row"]["lower voice"], mine[k]["row"]["upper voice"]),
                        (mine[k]["row"]["lower voice"], mine[k]["row"]["upper voice"]) if mine[k]["row"]["mirror image"] == "itself"
                        else tuple(mine[k]["row"]["mirror image"].split(" / "))}) for k in games if k[3] == lim}
    with_adv = sum(any(mine[k]["row"]["advantage"] == "yes" for k in members) for members in cl.values())
    sizes = sorted(len(m) for m in cl.values())
    merged = [[f"{k[0]} notes: {mine[k]['row']['lower voice']} under {mine[k]['row']['upper voice']}" for k in m] for m in cl.values() if len(m) > 2 or (len(m) == 2 and mine[m[0]]["row"]["mirror image"] == "itself")]
    all_no = all(mine[k]["row"]["advantage"] == "no" for m in cl.values() if len(m) > 2 or (len(m) == 2 and mine[m[0]]["row"]["mirror image"] == "itself") for k in m)
    distinct_counts[lim] = (len(pairs), len(cl))
    print(f"  {lim:16s}: mirror classes of placements {len(pairs)}; different games (same verticals and winning moves) {len(cl)} "
          f"(of 1, 2, 4 placements: {sizes.count(1)}, {sizes.count(2)}, {sizes.count(4)}); with an advantage found: {with_adv}; "
          f"games shared by an 8-note and a 10-note placement: {len(merged)}, all without an advantage: {all_no}")
    if lim == "perfect twelfth":
        print("     for example:", merged[0])
check(all(v[0] == 120 for v in distinct_counts.values()), "the 210 placements form 120 mirror classes per limit, as the package counts")
check([v[1] for v in distinct_counts.values()] == [116, 108, 99],
      "FINDING: the number of DIFFERENT games is smaller, 116 / 108 / 99 (no limit / twelfth / tenth): some 8-note and 10-note placements ask the same verticals with the same winning moves")
tw = [k for k in games if k[3] == "perfect twelfth"]
cnt = {v: sum(mine[k]["row"]["advantage"] == v for k in tw) for v in ("yes", "no", "below 1e-6", "undecided")}
print("  under a twelfth, package verdicts by placement:", cnt)
yes12 = [k for k in tw if mine[k]["row"]["advantage"] == "yes"]
no_without = sum(mine[(k[0], k[1], k[2], "none")]["ns"] == mine[(k[0], k[1], k[2], "none")]["classical"] or mine[(k[0], k[1], k[2], "none")]["classical"] == mine[(k[0], k[1], k[2], "none")]["V"] for k in yes12)
check(cnt == {"yes": 12, "no": 194, "below 1e-6": 4, "undecided": 0} and no_without == 7,
      "under a twelfth: 12 placements with a strategy, 194 exact 'no', 4 only bounded; 7 of the 12 are an exact 'no' without a limit (my own bounds)")
games12_yes = sum(any(mine[k]["row"]["advantage"] == "yes" for k in m) for m in classes["perfect twelfth"].values())
check(games12_yes == 7, "the 12 placements are 7 different games")
# the four placements that are only bounded: what the first NPA level gives here
for k in tw:
    if mine[k]["row"]["advantage"] == "below 1e-6":
        up1 = games[k].level1_upper()
        print(f"     {mine[k]['row']['lower voice']} under {mine[k]['row']['upper voice']}: classical {mine[k]['classical']}, no-signalling bound {mine[k]['ns']}, my first-level bound {float(up1):.6f}, "
              f"the package's level 1+AB bound {mine[k]['row']['certified upper bound x verticals']} (recomputed in s10_npa_bounds.py)")

# ------------------------------------------------------------------------------------------------------------
section("4. Is the best placement the best of the search?")
for lim in LIMITS:
    lead = max((k for k in scored if k[3] == lim), key=lambda k: scored[k] / games[k].V - mine[k]["classical"] / games[k].V)
    lead_gain = F(scored[lead] - 1e-9) / games[lead].V - F(mine[lead]["classical"], games[lead].V)
    lead_class = next(tuple(m) for m in classes[lim].values() if lead in m)
    by = {"exact no": 0, "no-signalling bound": 0, "first NPA level (with positivity)": 0, "not settled here": 0}
    largest = F(0)
    unsettled = []
    for members in classes[lim].values():
        if lead in members:
            continue
        k = members[0]
        V, cw, ns = mine[k]["V"], mine[k]["classical"], mine[k]["ns"]
        if cw == V or ns == cw:
            by["exact no"] += 1
            continue
        room = (ns - cw) / V
        how = "no-signalling bound"
        if room >= lead_gain:
            room = min(room, (games[k].level1_upper() - cw) / V)
            how = "first NPA level (with positivity)"
        if room < lead_gain:
            by[how] += 1
            largest = max(largest, room)
        else:
            by["not settled here"] += 1
            unsettled.append((mine[k]["row"]["lower voice"], mine[k]["row"]["upper voice"], float(100 * room)))
    r0 = mine[lead]["row"]
    print(f"  {lim:16s}: leader {r0['lower voice']} under {r0['upper voice']}, {mine[lead]['classical']}/{games[lead].V} against {scored[lead] / games[lead].V:.7f}, gain {100 * float(lead_gain):.4f} points; "
          f"other games {len(classes[lim]) - 1}: {by}; largest upper bound on another game's gain {100 * float(largest):.4f} points" + (f"; left open by these two bounds: {unsettled} (settled with level 1+AB in s10_npa_bounds.py)" if unsettled else ""))
    if lim == "perfect twelfth":
        check(by["not settled here"] == 0 and (r0["lower voice"], r0["upper voice"]) == ("E3-E4", "C4-C5") and f"{mine[lead]['classical']}/{games[lead].V}" == "24/31",
              "under a twelfth no other game of the search can gain as much as E3-E4 under C4-C5 gains (exact bounds of my own on every other game)")
        check(f"{scored[lead] / games[lead].V:.4f}" == "0.7924" and f"{100 * float(lead_gain):.2f}" == "1.82", "24/31 against 0.7924, 1.82 points, as printed")
        lvl1 = games[lead].level1_upper()
        print(f"     first NPA level for the leader itself (exact check here): at most {float(lvl1) / games[lead].V:.7f} [package: relaxation value 0.7933704]; the bound 0.7923571 quoted in the draft is from level 1+AB and is recomputed in s10_npa_bounds.py")

# the placement fixed in advance, and the leader: stored strategies and states
section("5. The two ranged strategies quoted in the draft")
for fname, key, printed in (("e09_adjacent_octaves_strategy.json", (8, 48, 60, "none"), "0.7462"), ("e10_best_under_twelfth_strategy.json", (8, 52, 60, "perfect twelfth"), "0.7924")):
    psi, E, Fm, d = load_strategy(RES / fname)
    val = score(games[key], psi, E, Fm) / games[key].V
    sch = np.linalg.svd(psi, compute_uv=False) ** 2
    print(f"  {fname}: Born-rule score {val:.10f} (stored {d['value']:.10f}); classical {mine[key]['classical']}/{games[key].V} = {mine[key]['classical'] / games[key].V:.6f}; "
          f"gain {100 * (val - mine[key]['classical'] / games[key].V):.3f} points; Schmidt probabilities {sch[0]:.4f}, {sch[1]:.4f}; local dimension {psi.shape[0]}")
    check(f"{val:.4f}" == printed and abs(val - d["value"]) < 1e-9, f"{printed} as printed, from a two-qubit strategy")

print(f"\n[{time.time() - t_start:.0f} s]")
print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
