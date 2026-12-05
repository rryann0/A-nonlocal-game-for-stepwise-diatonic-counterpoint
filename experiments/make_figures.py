"""The paper's two figures. Each draw_* function returns a matplotlib figure; run this file to save both.

    python experiments/make_figures.py

Needs the result files written by e09_counterpoint_game.py and e10_spacing_limit.py for fig4_counterpoint_game
(the paper's Figure 1) and by e12_cyclic_family.py for fig5_cyclic_family (the paper's Figure 2).

Nothing in these figures was measured on a quantum computer.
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
    for name, fn in (("fig4_counterpoint_game", draw_fig4), ("fig5_cyclic_family", draw_fig5)):
        f = fn()
        f.savefig(out / f"{name}.png")
        plt.close(f)
        print("saved", out / f"{name}.png")
