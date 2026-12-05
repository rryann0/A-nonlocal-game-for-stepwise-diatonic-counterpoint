"""Figures 1-5. Each draw_* function returns a matplotlib figure; run this file to save all five.

    python experiments/make_figures.py

Needs the result files written by e06_noise_thresholds.py and e07_device_snapshots.py for figures 2 and 3,
by e09_counterpoint_game.py and e10_spacing_limit.py for figure 4, and by e12_cyclic_family.py for figure 5.

Nothing in these figures was measured on a quantum computer. Figure 2's lower row and Figure 3 are simulations of
noise models and say so on the figure.
"""

import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
RES = ROOT / "results"

from qharmony import pcsets as pc  # noqa: E402
from qharmony import states as st  # noqa: E402
from qharmony import suite  # noqa: E402

FOCAL = "#C2410C"      # the counterpoint consonances, and entangled voices
BLUE = "#1D4ED8"
GREY = "#9CA3AF"
DARK = "#374151"
PAGE_W = 7.0   # canvas width; the saved image adds a 0.1 in margin on each side, giving a 7.2 in page width


def style():
    """The plot settings of the published figures, in plain matplotlib: three type sizes (9, 8, 7 pt), open frame, 400 dpi."""
    matplotlib.rcdefaults()
    plt.rcParams.update({
        "font.family": ["sans-serif"], "font.size": 9.0, "axes.titlesize": 9.0, "axes.labelsize": 9.0, "legend.fontsize": 8.0,
        "xtick.labelsize": 7.0, "ytick.labelsize": 7.0, "axes.titlelocation": "left", "axes.linewidth": 0.6, "patch.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 3.0, "ytick.major.size": 3.0,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "legend.frameon": False,
        "savefig.dpi": 400.0, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def letter(ax, s, dx, dy):
    """Bold panel letter outside the top-left corner of an axes."""
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")


# ----------------------------------------------------------------------------- figure 1

def draw_fig1():
    """Interval rules in 12-TET: (a) Schmidt spectrum = Fourier power spectrum; (b) entanglement vs note-level dependence."""
    fig = plt.figure(figsize=(PAGE_W, 3.5))
    gs = fig.add_gridspec(4, 2, width_ratios=[1.0, 1.25], hspace=0.55, wspace=0.28, left=0.07, right=0.985, top=0.9, bottom=0.13)

    shown = [
        ("one interval (parallel fifths)", (7,)),
        ("consonances {0 3 4 7 8 9}", (0, 3, 4, 7, 8, 9)),
        ("same whole-tone scale", (0, 2, 4, 6, 8, 10)),
        ("no constraint", tuple(range(12))),
    ]
    k = np.arange(12)
    axes_a = []
    for i, (label, C) in enumerate(shown):
        ax = fig.add_subplot(gs[i, 0], sharex=axes_a[0] if axes_a else None)
        axes_a.append(ax)
        svd = st.schmidt(st.rule_state(st.interval_rule(C, 12)))          # sorted, from the singular values
        lam = st.schmidt_from_dft(C, 12)                                   # indexed by k, from the Fourier transform
        E = st.shannon(lam)
        color = FOCAL if len(C) == 6 and 3 in C else DARK
        ax.vlines(k, 0, lam, color=color, lw=0.8)
        ax.plot(k, lam, "o", ms=3.2, color=color, zorder=3)
        # the SVD result, matched to k by sorting: open rings that must sit on the dots
        order = np.argsort(-lam, kind="stable")
        ring = np.empty(12)
        ring[order] = np.pad(svd, (0, 12 - len(svd)))
        ax.plot(k, ring, "o", ms=6.5, mfc="none", mec=color, mew=0.6, zorder=2)
        ax.set_ylim(-0.08, 1.12)
        ax.set_yticks([0, 1])
        ax.set_xlim(-0.6, 11.6)
        ax.text(11.6, 0.98, f"{label}:  {abs(E):.2f} ebits", ha="right", va="top", fontsize=8, color=color)
        if i < 3:
            plt.setp(ax.get_xticklabels(), visible=False)
    axes_a[0].set_title("A rule's entanglement spectrum is\nthe Fourier spectrum of its intervals")
    axes_a[-1].set_xticks(k)
    axes_a[-1].set_xlabel("Fourier index k of the interval set")
    fig.text(0.012, 0.5, "Schmidt probability", rotation=90, va="center", ha="left", fontsize=9)
    axes_a[0].plot([], [], "o", ms=3.2, color=DARK, label="Fourier transform")
    axes_a[0].plot([], [], "o", ms=6.5, mfc="none", mec=DARK, mew=0.6, label="singular values")
    axes_a[0].legend(loc="center left", bbox_to_anchor=(0.0, 0.42), ncol=2, handletextpad=0.2, columnspacing=1.0, borderpad=0)

    # ---- panel b: all 223 set classes
    ax = fig.add_subplot(gs[:, 1])
    classes = pc.set_classes(12, inversion=True)
    sizes = np.array([len(c) for c in classes])
    E = np.array([st.shannon(st.schmidt_from_dft(c, 12)) for c in classes])
    reps = list(classes)
    rng = np.random.default_rng(1)
    xj = sizes + rng.uniform(-0.16, 0.16, len(sizes))
    ax.plot(xj, E, "o", ms=2.6, color=GREY, alpha=0.75, mec="none", zorder=2)
    n = np.arange(1, 13)
    ax.plot(n, np.log2(12 / n), "-", color=BLUE, lw=1.1, zorder=1)
    ax.text(4.75, 0.2, "what the measured\nnotes reveal", color=BLUE, fontsize=8, ha="left", va="center")

    def mark(C, text, dx, dy, color=DARK, ha="left"):
        C = pc.set_class(C, 12, True)
        i = reps.index(C)
        ax.plot(xj[i], E[i], "o", ms=4.2, color=color, zorder=4)
        ax.annotate(text, xy=(xj[i], E[i]), xytext=(xj[i] + dx, E[i] + dy), fontsize=8, color=color, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", color=color, lw=0.5, shrinkA=0, shrinkB=2.5), zorder=5)

    mark((0, 3, 4, 7, 8, 9), "consonances", 1.35, 0.33, FOCAL)
    mark((0, 1, 4, 6), "all-interval\ntetrachords", 1.5, 0.3)
    mark((0,), "one interval", 1.2, 0.0)
    mark((0, 2, 4, 6, 8, 10), "whole-tone", -1.5, -0.38, ha="right")
    mark((0, 3, 6, 9), "diminished\nseventh", -1.3, -0.45, ha="right")
    mark(tuple(range(11)), "all but\nunison", -0.2, 0.62, ha="center")
    ax.set_xticks(n)
    ax.set_xlim(0.4, 12.6)
    ax.set_ylim(-0.15, 3.85)
    ax.set_xlabel("number of allowed intervals")
    ax.set_ylabel("entanglement between the voices (ebits)")
    ax.set_title("Every rule entangles the voices at least as much\nas their measured notes show (223 set classes)")
    letter(axes_a[0], "a", -0.16, 1.25)
    letter(ax, "b", -0.13, 1.045)
    return fig


# ----------------------------------------------------------------------------- figure 2

def draw_fig2(snapshot="fake_kingston"):
    """Entangled against decohered voices on the minor-third cycle: identical notes, different Fourier statistics."""
    rule = "imperfect"
    items = {it.name: it for it in suite.build_suite(["z4"])}
    names = [f"z4_{rule}_note", f"z4_{rule}_note_decohered", f"z4_{rule}_fourier", f"z4_{rule}_fourier_decohered"]
    ideal = {n: suite.two_voice(suite.ideal_distribution(items[n]), 2) for n in names}
    rec = json.loads((RES / "snapshots" / f"{snapshot}.json").read_text())
    counts = {n: np.array(rec["counts"][n]) for n in names}
    noisy = {n: suite.two_voice(counts[n] / counts[n].sum(), 2) for n in names}

    def witness(d):
        """W = H(A|B) in the note basis + H(A|B) in the Fourier basis, for the entangled and the decohered pair (exact distributions)."""
        return (st.conditional_entropy(d[names[0]]) + st.conditional_entropy(d[names[2]]),
                st.conditional_entropy(d[names[1]]) + st.conditional_entropy(d[names[3]]))

    # from samples W is not estimated: the certificate is an upper bound from the shots outside the predicted outcomes
    sampled = suite.summarize_counts([items[n] for n in names], counts)[0]
    upper_entangled, upper_decohered = sampled[f"z4_{rule}_witness_upper95"], sampled[f"z4_{rule}_decohered_witness_upper95"]

    fig, axs = plt.subplots(2, 4, figsize=(PAGE_W, 4.25))
    fig.subplots_adjust(left=0.105, right=0.9, top=0.8, bottom=0.115, wspace=0.3, hspace=0.45)
    notes = ["C", "E♭", "F♯", "A"]
    heads = ["entangled", "decohered", "entangled", "decohered"]
    im = None
    for r, (data, rowname) in enumerate(((ideal, "exact"), (noisy, f"simulated device\nsnapshot, {rec['shots']} shots"))):
        for c, name in enumerate(names):
            ax = axs[r, c]
            P = data[name]
            im = ax.imshow(P, cmap="Blues", vmin=0, vmax=0.5, origin="upper")
            for i in range(4):
                for j in range(4):
                    ax.text(j, i, f"{P[i, j]:.2f}".lstrip("0") if P[i, j] >= 0.005 else "0", ha="center", va="center",
                            fontsize=7, color="white" if P[i, j] > 0.3 else "#111827")
            fourier = "fourier" in name
            ticks = ["0", "1", "2", "3"] if fourier else notes
            ax.set_xticks(range(4), ticks)
            ax.set_yticks(range(4), ticks)
            ax.tick_params(length=0)
            for s in ax.spines.values():
                s.set_visible(False)
            if r == 0:
                ax.set_title(heads[c], color=FOCAL if heads[c] == "entangled" else DARK, pad=4)
            if r == 1:
                ax.set_xlabel("voice B")
            if c in (0, 2):
                ax.set_ylabel("voice A")
        fig.text(0.012, axs[r, 0].get_position().y0 + axs[r, 0].get_position().height / 2, rowname, rotation=90,
                 va="center", ha="left", fontsize=8, color=DARK)
    x_note = (axs[0, 0].get_position().x0 + axs[0, 1].get_position().x1) / 2
    x_four = (axs[0, 2].get_position().x0 + axs[0, 3].get_position().x1) / 2
    fig.text(x_note, 0.935, "Measured notes: the same", ha="center", fontsize=9)
    fig.text(x_four, 0.935, "After a Fourier transform: different", ha="center", fontsize=9)
    fig.text(x_note, 0.885, "both pairs play only thirds and sixths", ha="center", fontsize=8, color=DARK)
    fig.text(x_four, 0.885, "only entangled voices stay correlated (axes: Fourier index)", ha="center", fontsize=8, color=DARK)
    cax = fig.add_axes([0.925, axs[1, 3].get_position().y0, 0.012, axs[0, 3].get_position().y1 - axs[1, 3].get_position().y0])
    cb = fig.colorbar(im, cax=cax, ticks=[0, 0.25, 0.5])
    cb.set_label("probability", fontsize=8)
    cb.outline.set_visible(False)
    we, wd = witness(ideal)
    for r in range(2):
        y = axs[r, 2].get_position().y0 - (0.062 if r == 0 else 0.105)
        left = f"W = {we:.2f} < 2" if r == 0 else f"W \u2264 {upper_entangled:.2f} < 2"
        right = f"W = {wd:.2f}" if r == 0 else ("no bound below 2" if upper_decohered >= 2 else f"W \u2264 {upper_decohered:.2f}")
        fig.text(axs[r, 2].get_position().x0 + axs[r, 2].get_position().width / 2, y, left, ha="center", fontsize=8, color=FOCAL)
        fig.text(axs[r, 3].get_position().x0 + axs[r, 3].get_position().width / 2, y, right, ha="center", fontsize=8, color=DARK)
    return fig


# ----------------------------------------------------------------------------- figure 3

def draw_fig3():
    """How much modelled gate error each claim survives (device-like noise family; exact results for a model, no device data)."""
    sweep = pd.read_csv(RES / "e06_noise_sweep.csv")
    d = sweep[(sweep.family == "device-like") & (sweep.e2 <= 0.0151)].copy()
    thr = pd.read_csv(RES / "e06_thresholds.csv").set_index("claim")["max_e2_device-like"] * 100
    x = d.e2.to_numpy() * 100
    fig, (a, b) = plt.subplots(1, 2, figsize=(PAGE_W, 3.25))
    fig.subplots_adjust(left=0.075, right=0.845, top=0.845, bottom=0.235, wspace=1.02)
    xr = 1.62  # where the direct labels start, just right of the axes
    lead = dict(arrowstyle="-", lw=0.5, shrinkA=0, shrinkB=2)

    cx = json.loads((RES / "e06_meta.json").read_text())["cx_counts"]

    def gates(stem):  # two-qubit gates of the deeper of the two circuits (note basis, Fourier basis)
        return max(cx[f"{stem}_note"], cx[f"{stem}_fourier"])

    # the statistic the certificate uses: an upper bound on W from the share of outcomes outside the predicted ones
    series = [
        ("z4_imperfect_witness_fano", 2.0, f"4 qubits\n{gates('z4_imperfect')} CX", FOCAL, "o", 1.18),
        ("z8_third_or_sixth_or_unison_witness_fano", 3.0, f"6 qubits\n{gates('z8_third_or_sixth_or_unison')} CX", BLUE, "s", 1.45),
        ("tet12_consonances_witness_fano_postselected", float(np.log2(12)), f"8 qubits (12-TET)\n{gates('tet12_consonances')} CX", DARK, "^", 1.72),
    ]
    a.axhspan(1.0, 2.1, color="#F3F4F6", zorder=0, lw=0)
    a.axhline(1.0, color=DARK, lw=0.6, zorder=1)
    for key, bound, label, color, mk, yt in series:
        y = d[key].to_numpy() / bound
        a.plot(x, y, "-", color=color, lw=1.2, marker=mk, ms=3.2, zorder=3, clip_on=True)
        inside = np.flatnonzero(y <= 2.1)
        a.annotate(label, xy=(x[inside[-1]], y[inside[-1]]), xytext=(xr, yt), fontsize=8, color=color, va="center", ha="left",
                   arrowprops=dict(color=color, **lead), annotation_clip=False)
    ctrl = d["z4_imperfect_decohered_witness_fano"].to_numpy() / 2.0
    a.plot(x, ctrl, "--", color=GREY, lw=1.0, marker="o", ms=2.6, mfc="white", zorder=2)
    a.annotate("decohered\ncontrol", xy=(x[-1], ctrl[-1]), xytext=(xr, 1.99), fontsize=8, color="#6B7280", va="center", ha="left",
               arrowprops=dict(color=GREY, **lead), annotation_clip=False)
    a.text(1.53, 0.9, "below the line:\nentanglement certified", fontsize=8, color=DARK, va="top", ha="right")
    a.set_xlim(-0.03, 1.56)
    a.set_ylim(0.42, 2.1)
    a.set_yticks([0.5, 1.0, 1.5, 2.0])
    a.set_xlabel("two-qubit gate error (%)")
    a.set_ylabel("certified bound on W / limit\nfor unentangled voices")
    a.set_title("The entanglement certificate survives less\nnoise as the pitch space grows")

    # the stepwise counterpoint game: rounds won above the best written plan, in percentage points
    games = [
        ("step_generic_win", 23 / 28, "generic intervals", FOCAL, "o",
         "stepwise counterpoint game, generic intervals, beats the classical bound (win > 23/28)", -3.5),
        ("step_cmajor_win", 23 / 27, "C major", BLUE, "s",
         "stepwise counterpoint game, C major, optimised measurements, beats the classical bound (win > 23/27)", -5.6),
    ]
    b.axhspan(-6.5, 0.0, color="#F3F4F6", zorder=0, lw=0)
    b.axhline(0.0, color=DARK, lw=0.6, zorder=1)
    for key, bound, label, color, mk, claim, yt in games:
        y = 100 * (d[key].to_numpy() - bound)
        b.plot(x, y, "-", color=color, lw=1.2, marker=mk, ms=3.2, zorder=3)
        b.annotate(f"{label}\n(to {thr[claim]:.2f}%)", xy=(x[-1], y[-1]), xytext=(xr, yt), fontsize=8, color=color, va="center", ha="left",
                   arrowprops=dict(color=color, **lead), annotation_clip=False)
    b.text(0.03, -6.2, "below the line: a written\nplan does as well", fontsize=8, color=DARK, va="bottom", ha="left")
    b.set_xlim(-0.03, 1.56)
    b.set_ylim(-6.5, 3.2)
    b.set_yticks([-6, -4, -2, 0, 2])
    b.set_xlabel("two-qubit gate error (%)")
    b.set_ylabel("rounds won above the best\nwritten plan (percentage points)")
    b.set_title("The counterpoint game keeps its advantage\nup to 0.5% gate error (0.3% in C major)")
    fig.text(0.075, 0.03, "Exact results for a noise model, not device data: depolarizing two-qubit error e, one-qubit error e/10, readout error 5e, all-to-all gates.",
             fontsize=7, color="#6B7280", ha="left", va="bottom")
    letter(a, "a", -0.2, 1.09)
    letter(b, "b", -0.2, 1.09)
    return fig


# ----------------------------------------------------------------------------- figure 4

def draw_fig4():
    """The stepwise counterpoint game: (a) the optimal measurements, (b) where the gain comes from, (c) the gain in five
    games: generic, exact C major, the placement of two ranges declared in advance without and with the limit of a
    twelfth, and the placement with the largest gain of the search under that limit."""
    g = json.loads((RES / "e09_generic_circle.json").read_text())
    cm = json.loads((RES / "e09_cmajor.json").read_text())
    adj = json.loads((RES / "e09_adjacent_octaves.json").read_text())
    rng_ = json.loads((RES / "e10_best_under_twelfth.json").read_text())
    by_limit = pd.read_csv(RES / "e10_adjacent_octaves_by_limit.csv")
    twelfth = by_limit[by_limit["semitones"] == 19].iloc[0]          # the declared placement under a perfect twelfth
    assert twelfth["entangled advantage"].startswith("none")
    lead = dict(arrowstyle="-", lw=0.5, shrinkA=1, shrinkB=3)

    fig = plt.figure(figsize=(PAGE_W, 2.95))
    TOP = 0.955          # top of the panel titles (figure fraction)

    def head(x, s, text):
        fig.text(x, TOP, s, fontsize=10, fontweight="bold", ha="left", va="top")
        fig.text(x + 0.027, TOP, text, fontsize=9, ha="left", va="top", linespacing=1.25)

    # ---- panel a: one dial per scale degree and voice; the needle is the measurement direction (Z up, X to the right)
    a = fig.add_axes([0.085, 0.27, 0.345, 0.42])
    for row, (key, color) in enumerate((("angles_lower_rad", DARK), ("angles_upper_rad", FOCAL))):
        for x, t in enumerate(g["strategy"][key]):
            a.add_patch(plt.Circle((x, row * 1.2), 0.42, fill=False, ec="#D1D5DB", lw=0.6))
            a.annotate("", xy=(x + 0.42 * np.sin(t), row * 1.2 + 0.42 * np.cos(t)), xytext=(x, row * 1.2),
                       arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, shrinkA=0, shrinkB=0, mutation_scale=7))
    a.set_aspect("equal")
    a.set_xlim(-0.55, 6.55)
    a.set_ylim(-0.55, 1.75)
    a.set_xticks(range(7), list("CDEFGAB"))
    a.set_yticks([0, 1.2], ["lower\nvoice", "upper\nvoice"])
    a.tick_params(length=0)
    for sp in a.spines.values():
        sp.set_visible(False)
    a.get_yticklabels()[0].set_color(DARK)
    a.get_yticklabels()[1].set_color(FOCAL)
    a.set_xlabel("scale degree the voice is on")
    step = np.degrees(g["strategy"]["angle_step_per_scale_degree_rad"])
    head(0.012, "a", f"Each voice turns its measurement\nby {step:.0f}\u00b0 for every scale step")

    # ---- panel b: where the gain comes from (every optimal plan wins all octaves and thirds and 9 of the 14 fifths and sixths)
    b = fig.add_axes([0.585, 0.185, 0.155, 0.475])
    per = g["win_probability_by_interval"]
    kinds = ["octaves", "thirds", "fifths and\nsixths"]
    y = np.arange(len(kinds))[::-1]
    pc_ = [per["octave"]["classical plan"], per["third"]["classical plan"], (per["fifth"]["classical plan"] + per["sixth"]["classical plan"]) / 2]
    pq = [per["octave"]["entangled"], per["third"]["entangled"], (per["fifth"]["entangled"] + per["sixth"]["entangled"]) / 2]
    for yi, c_, q_ in zip(y, pc_, pq):
        b.plot([c_, q_], [yi, yi], "-", color="#D1D5DB", lw=1.0, zorder=1)
    b.plot(pc_, y, "o", ms=5, color=DARK, zorder=3)
    b.plot(pq, y, "o", ms=5, mfc="white", mec=FOCAL, mew=1.3, zorder=4)
    b.set_yticks(y, kinds)
    b.set_ylim(-0.85, 2.5)
    b.set_xlim(0.56, 1.04)
    b.set_xticks([0.6, 0.8, 1.0])
    b.set_xlabel("share of verticals won")
    b.annotate("written plan", xy=(pc_[2], y[2]), xytext=(0.72, y[2] + 0.5), fontsize=8, color=DARK, ha="left", va="center", arrowprops=dict(color=DARK, **lead))
    b.annotate("entangled", xy=(pq[2], y[2]), xytext=(0.72, y[2] - 0.5), fontsize=8, color=FOCAL, ha="left", va="center", arrowprops=dict(color=FOCAL, **lead))
    lost_plan, lost_q = 14 * (1 - pc_[2]), 14 * (1 - pq[2])
    head(0.465, "b", f"A written plan loses {lost_plan:.0f} of\nthe 14 fifths and sixths;\nentangled voices lose {lost_q:.1f}")

    # ---- panel c: five stepwise games. Filled: the best written plan (exact). Open: the best entangled strategy known; it
    #      is optimal exactly in the generic game and to within the exactly checked upper bounds of E9 and E10 in the
    #      others (less than 1e-6). The declared placement has no advantage under a twelfth (exact: no-signalling value =
    #      classical value). The last game was not chosen in advance: largest gain of the 210 placements under a twelfth
    c = fig.add_axes([0.862, 0.185, 0.125, 0.50])
    declared = "C3–C4 under\nC4–C5, "
    searched = f"{rng_['lower_voice'][0]}–{rng_['lower_voice'][-1]} under\n{rng_['upper_voice'][0]}–{rng_['upper_voice'][-1]}, ≤ 12th"
    rows = [
        ("diatonic,\ngeneric", g["classical_value"], g["entangled_value_closed_form"]),
        ("C major", cm["classical_value"], cm["planar_strategy_value"]),
        (declared + "no limit", adj["classical_value"], adj["entangled_value_explicit_two_qubit_strategy"]),
        (declared + "≤ 12th", twelfth["classical wins"] / twelfth["verticals"], None),
        (searched, rng_["classical_value"], rng_["entangled_value_explicit_strategy"]),
    ]
    yy = np.arange(len(rows))[::-1]
    for yi, (label, cl, q_) in zip(yy, rows):
        c.plot(cl, yi, "o", ms=5, color=DARK, zorder=3)
        if q_ is None:                                               # proved: no advantage
            c.text(cl + 0.012, yi, "none", color=DARK, fontsize=7, ha="left", va="center")
            continue
        c.plot([cl, q_], [yi, yi], "-", color="#D1D5DB", lw=1.0, zorder=1)
        c.plot(q_, yi, "o", ms=5, mfc="white", mec=FOCAL, mew=1.3, zorder=4)
        c.text(q_ + 0.012, yi, f"+{100 * (q_ - cl):.1f}", color=FOCAL, fontsize=7, ha="left", va="center")
    c.set_yticks(yy, [r[0] for r in rows])
    c.text(0.912, -0.56, "found by search", ha="right", va="center", fontsize=7, color=DARK)      # the last game was not chosen in advance
    c.set_ylim(-0.95, 4.5)
    c.set_xlim(0.712, 0.915)
    c.set_xticks([0.75, 0.85])
    c.set_xticks([0.80, 0.90], minor=True)
    c.set_xlabel("share of rounds won")
    head(0.757, "c", "The gain depends\non the game")
    fig.text(0.757, TOP - 0.118, "● best written plan", fontsize=7, color=DARK, ha="left", va="top")
    fig.text(0.757, TOP - 0.163, "○ best entangled strategy known;\n    gain in percentage points", fontsize=7, color=FOCAL, ha="left", va="top", linespacing=1.25)
    return fig


# ----------------------------------------------------------------------------- figure 5

def draw_fig5():
    """The cyclic family (E12): (a) the diatonic rules as an interval profile, (b) its Fourier sizes against the best
    written plan, (c) the optimal directions, which frequency 2 orders by fifths, with one optimal written plan as a cut,
    (d) the share of labelled consonance systems with an advantage on 3 to 12 degrees."""
    from qharmony import cyclic as cy

    n, C, P = cy.DIATONIC
    kappa, c0 = cy.coefficients(n, C, P)
    kap = np.array([float(x) for x in kappa])
    spec = cy.spectrum(n, C, P)
    written = (float(cy.classical_value(n, C, P)) - float(c0)) * len(C)     # the best written plan, in the units of panel b
    dia = json.loads((RES / "e12_diatonic.json").read_text())
    fam = pd.read_csv(RES / "e12_family_by_size.csv")

    fig = plt.figure(figsize=(PAGE_W, 3.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 0.95], hspace=1.0, wspace=0.46, left=0.075, right=0.985, top=0.875, bottom=0.245)

    # a: the interval profile
    ax = fig.add_subplot(gs[0, 0])
    names = ["8ve", "2nd", "3rd", "4th", "5th", "6th", "7th"]
    for d in range(n):
        if d in C:
            colour = BLUE if d in P else FOCAL
            ax.bar(d, kap[d], width=0.62, color=colour)
            if kap[d] == 0:      # a consonance whose weight is exactly zero: a mark on the axis, and the value written out
                ax.plot([d - 0.31, d + 0.31], [0, 0], color=colour, lw=2.2, solid_capstyle="butt")
                ax.text(d, 0.06, "0", ha="center", va="bottom", fontsize=7, color=colour)
    ax.axhline(0, color=DARK, lw=0.6)
    ax.set_xticks(range(n), names)
    for tick, d in zip(ax.get_xticklabels(), range(n)):
        tick.set_color(DARK if d in C else GREY)
    ax.set_ylim(-0.7, 0.7)
    ax.set_yticks([-0.5, 0, 0.5], ["−½", "0", "½"])
    ax.set_ylabel("profile κ")
    ax.text(6.5, 0.69, "κ > 0: the same direction pays", ha="right", va="top", fontsize=7, color=FOCAL)
    ax.text(6.5, -0.69, "κ < 0: opposite directions pay", ha="right", va="bottom", fontsize=7, color=BLUE)
    ax.set_title("The rules weigh each interval", pad=6)
    letter(ax, "a", -0.27, 1.06)

    # b: its Fourier sizes
    ax = fig.add_subplot(gs[1, 0])
    ks = [0, 1, 2, 3]
    ax.bar(ks, spec[ks], width=0.62, color=[GREY, GREY, FOCAL, GREY])
    ax.axhline(written, color=DARK, lw=0.8, ls=(0, (4, 2)))
    ax.text(-0.55, written + 0.025, "best written plan", ha="left", va="bottom", fontsize=7, color=DARK)
    ax.text(2.4, spec[2] + 0.03, "entangled", ha="left", va="bottom", fontsize=7, color=FOCAL)
    ax.set_xticks(ks)
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_xlabel("frequency k of the profile")
    ax.set_ylabel("size |κ̂(k)|")
    ax.set_title("Its frequency 2 beats any plan", pad=6)
    letter(ax, "b", -0.27, 1.06)

    # c: the circle of fifths
    ax = fig.add_subplot(gs[:, 1])
    order = dia["degrees_in_order_of_measurement_angle"]
    step = 2 * np.pi / 7
    key = "lower voice, in the order C G D A E B F"
    chosen = next(q for q in dia["plans"] if q[key] == "++++---")                # C G D A up, E B F down
    plan = chosen[key]
    t0 = np.radians(chosen["cut direction (degrees)"] + 10.0)                    # a direction inside that plan's arc
    turn = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.sin(turn), np.cos(turn), color=GREY, lw=0.8)
    for m, name in enumerate(order):
        th = m * step                                                           # measurement angle; drawn clockwise from the top
        up = plan[m] == "+"
        ax.plot([0, np.sin(th)], [0, np.cos(th)], color=FOCAL if up else BLUE, lw=1.3, solid_capstyle="round")
        ax.plot(np.sin(th), np.cos(th), "o", ms=5.5, color=FOCAL if up else BLUE, mec="white", mew=0.6)
        ax.text(1.2 * np.sin(th), 1.2 * np.cos(th), name, ha="center", va="center", fontsize=9, color=FOCAL if up else BLUE)
    edge = t0 + np.pi / 2
    ax.plot([1.3 * np.sin(edge), -1.3 * np.sin(edge)], [1.3 * np.cos(edge), -1.3 * np.cos(edge)], color=DARK, lw=0.8, ls=(0, (4, 2)))
    ax.text(0.80, -1.50, "these go up", ha="center", va="top", fontsize=7, color=FOCAL)
    ax.text(-0.80, -1.50, "these go down", ha="center", va="top", fontsize=7, color=BLUE)
    ax.text(0.0, -1.76, "in the lower voice's written plan", ha="center", va="top", fontsize=7, color=DARK)
    arc = np.linspace(0.10, step - 0.10, 40)
    ax.plot(0.40 * np.sin(arc), 0.40 * np.cos(arc), color=DARK, lw=0.7)
    ax.text(0.66 * np.sin(step / 2), 0.66 * np.cos(step / 2), "51°", ha="center", va="center", fontsize=7, color=DARK)
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.95, 1.42)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("The optimum orders the\nnotes by fifths", pad=2)
    letter(ax, "c", -0.16, 1.085)

    # d: how common an advantage is
    ax = fig.add_subplot(gs[:, 2])
    share = fam["share with an advantage (%)"].to_numpy()
    deg = fam["degrees"].to_numpy()
    ax.bar(deg, share, width=0.66, color=[FOCAL if d == 7 else GREY for d in deg])
    for d, v in zip(deg, share):
        ax.text(d, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=7, color=FOCAL if d == 7 else DARK)
    ax.set_xticks(deg)
    ax.set_ylim(0, 94)
    ax.set_yticks([0, 20, 40, 60, 80])
    ax.set_xlabel("scale degrees n")
    ax.set_ylabel("labelled systems\nwith an advantage (%)")
    ax.text(0.03, 0.985, f"all {int(fam['systems'].sum()):,} labelled\nsystems; classical\nvalues exact", transform=ax.transAxes, ha="left", va="top", fontsize=7, color=DARK)
    ax.set_title("An advantage is\nnot special", pad=7)
    letter(ax, "d", -0.36, 1.04)
    fig.text(0.075, 0.005, "Computed exactly; nothing was measured on a quantum computer. Panel c: the lower voice's measurement direction on each note;\n"
             "a fifth of the scale (B\u2013F is diminished) turns it by 51°. The upper voice's circle is turned by 174°, and its plan is the opposite.\n"
             "Panel d: every labelling of the interval classes as absent, imperfect or perfect counts as one system.", fontsize=7, color=DARK, ha="left", va="bottom", linespacing=1.3)
    return fig


if __name__ == "__main__":
    style()
    out = RES / "figures"
    out.mkdir(exist_ok=True)
    for name, fn in (("fig1_rule_entanglement", draw_fig1), ("fig2_entangled_vs_decohered", draw_fig2), ("fig3_noise_thresholds", draw_fig3),
                     ("fig4_counterpoint_game", draw_fig4), ("fig5_cyclic_family", draw_fig5)):
        f = fn()
        f.savefig(out / f"{name}.png")
        plt.close(f)
        print("saved", out / f"{name}.png")
