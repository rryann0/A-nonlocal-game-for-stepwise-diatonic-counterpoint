"""s07b. Which placements of the search are the same game? (third review; reads the package's table of placements as data)
Run:  python -I s07b_same_games.py /path/to/qsound-paper
"""
import csv, itertools, pathlib, sys
PKG = pathlib.Path(sys.argv[1]); RES = PKG / "results"
CONS, PERF = {0, 3, 4, 7, 8, 9}, {0, 7}
NOTE = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
WHITE = [m for m in range(36, 110) if m % 12 in (0, 2, 4, 5, 7, 9, 11)]
nn = lambda m: f"{NOTE[m % 12]}{m // 12 - 1}"
def ranged(lower, upper, cap):
    def step(note, rng_, a):
        i = rng_.index(note) + a
        return rng_[i] if 0 <= i < len(rng_) else None
    def vok(l, u):
        return l < u and (cap is None or u - l <= cap) and (u - l) % 12 in CONS
    win = {}
    for l in lower:
        for u in upper:
            if not vok(l, u): continue
            w = set()
            for a in (1, -1):
                for b in (1, -1):
                    l2, u2 = step(l, lower, a), step(u, upper, b)
                    if l2 is None or u2 is None or not vok(l2, u2): continue
                    i1, i2 = (u - l) % 12, (u2 - l2) % 12
                    if i1 in PERF and i2 == i1: continue
                    if i2 in PERF and a == b: continue
                    w.add((a, b))
            win[(l, u)] = w
    return win
def sig(win, base):
    return frozenset((l - base, u - base, frozenset(w)) for (l, u), w in win.items())
def msig(win, top):
    return frozenset((top - u, top - l, frozenset((-b, -a) for (a, b) in w)) for (l, u), w in win.items())
LIMITS = {"none": None, "perfect twelfth": 19, "major tenth": 16}
rows = list(csv.DictReader(open(RES / "e10_placement_search.csv")))
for lim, cap in LIMITS.items():
    cl = {}
    info = {}
    for r in rows:
        if r["limit"] != lim: continue
        size, lo0, up0 = int(r["notes per voice"]), int(r["lower from (MIDI)"]), int(r["upper from (MIDI)"])
        low = WHITE[WHITE.index(lo0): WHITE.index(lo0) + size]; high = WHITE[WHITE.index(up0): WHITE.index(up0) + size]
        win = ranged(low, high, cap)
        # normalise by the lowest pitch that occurs in a vertical, so that unused notes do not matter
        used_lo = min(l for l, u in win); used_hi = max(u for l, u in win)
        s1, s2 = sig(win, used_lo), msig(win, used_hi)
        key = min((s1, s2), key=lambda s: sorted((a, b, sorted(w)) for a, b, w in s))
        name = f"{size}:{r['lower voice']}/{r['upper voice']}"
        cl.setdefault(key, []).append(name)
        info[name] = (r["mirror image"], r["verticals"], r["classical wins"], r["advantage"], s1 == s2)
    sizes = sorted(len(v) for v in cl.values())
    print(f"\n{lim}: {len(cl)} classes; sizes {dict((s, sizes.count(s)) for s in set(sizes))}")
    for key, members in cl.items():
        mirrors_only = len(members) <= 2 and (len(members) == 1 or info[members[0]][0].replace(' / ', '/') in members[1])
        if not mirrors_only:
            print("   same game:", [(m, "mirror image: " + info[m][0], "V=" + info[m][1], "classical " + info[m][2], info[m][3]) for m in members])
