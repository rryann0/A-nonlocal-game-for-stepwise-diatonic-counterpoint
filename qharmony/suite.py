"""The experiment suite: every circuit that is run in exact simulation, under noise models, and on hardware.

One list of circuits is used everywhere, so the hardware runs are the same objects as the simulated ones.
An outcome distribution is always an array over the classical bits of the circuit, index = sum_c bit_c 2^c,
with classical registers in the order they were added (voice A first).

Groups
  chsh     relative-motion game, 4 cue pairs                               2 qubits
  magic    magic-square game, 9 cue pairs                                  4 qubits
  z4       interval rules on the minor-third cycle {C, Eb, F#, A} = Z_4     4 qubits (+2 for the decohered control)
           each in the note basis, the Fourier basis, and the Fourier basis after voice A is decohered
  z8       interval rules in 8-tone equal temperament                      6 qubits
  tet12    interval rules in 12-TET through Z_4 x Z_3                      8 qubits
  pcset    Fourier sampling of single pitch-class sets in 12-TET           4 qubits
  species  the diatonic first-species vertical rule (C4-C5)                6 qubits
  step     the stepwise counterpoint game on the pitch-class circle,       2 qubits
           one circuit per vertical: generic intervals (28) and C major (27)
"""

import json
import pathlib
from dataclasses import dataclass, field

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.circuit.library import StatePreparation
from qiskit.quantum_info import Statevector

from . import circuits as qc_
from . import counterpoint as cp
from . import games
from . import rulegame as rg
from . import states as st
from .pcsets import pcset

DATA = pathlib.Path(__file__).resolve().parent / "data"

Z4_RULES = {  # steps of a minor third; Z_4 is the diminished-seventh chord inside 12-TET
    "parallel_thirds": (1,),      # voice B a minor third above voice A: maximally entangled (2 ebits)
    "imperfect": (1, 3),          # minor third or major sixth: 1 ebit, a coset of {0, tritone}
    "no_tritone": (0, 1, 3),      # anything but a tritone: 1.21 ebits but only 0.42 bits of note dependence
}
Z8_RULES = {  # 8-tone equal temperament, 150-cent steps; steps 2 and 6 are the 12-TET minor third and major sixth
    "third_or_sixth_or_unison": (0, 2, 6),
    "parallel_step": (1,),
}
TET12_RULES = {
    "consonances": (0, 3, 4, 7, 8, 9),
    "fifths": (7,),
}
PCSETS = {
    "diatonic": (0, 2, 4, 5, 7, 9, 11),
    "whole_tone": (0, 2, 4, 6, 8, 10),
    "octatonic": (0, 1, 3, 4, 6, 7, 9, 10),
    "major_triad": (0, 4, 7),
    "tetrachord_4Z15": (0, 1, 4, 6),
    "tetrachord_4Z29": (0, 1, 3, 7),
}


STEP_GAMES = {"generic": {"generic": True}, "cmajor": {"generic": False}}


def step_game(name):
    """(game, strategy, classical bound) of a stepwise counterpoint game on the pitch-class circle.

    generic: the exact optimum, a Fourier mode of the scale on a maximally entangled pair (rulegame.fourier_strategy).
    cmajor:  the best planar two-qubit strategy found by experiments/e09, stored in data/cmajor_planar_strategy.json.
    """
    game = rg.circle_game(**STEP_GAMES[name])
    if name == "generic":
        f = rg.fourier_strategy(game)
        strategy = qc_.planar_strategy(f["state_angle"], f["angles_A"], f["angles_B"])
    else:
        d = json.loads((DATA / "cmajor_planar_strategy.json").read_text())
        strategy = qc_.planar_strategy(d["state_angle"], d["angles_A"], d["angles_B"])
    return game, strategy, rg.classical_value(game)[0]


@dataclass
class Item:
    """One circuit of the suite.

    circuit   the whole experiment (preparation, barrier, measurement part): used for exact and noise-model simulation
    prep/tail the same experiment in two pieces. Circuits with the same prep_key share one state preparation; on a
              device the preparation is compiled once and reused, so that, for example, the note-basis and the
              Fourier-basis measurements of a rule state act on the same physically prepared state.
    line      for the games: order of the logical qubits along a line of neighbouring physical qubits
    """
    name: str
    group: str
    circuit: QuantumCircuit
    meta: dict = field(default_factory=dict)
    prep: QuantumCircuit = None
    tail: QuantumCircuit = None
    prep_key: str = None
    line: tuple = None


def _split(name, group, parts, meta, prep_key, line=None):
    prep, tail = parts
    return Item(name, group, qc_.join(prep, tail), meta, prep, tail, prep_key, line)


def pcset_fourier_circuit(C):
    """Prepare |C> for a 12-TET pitch-class set on 4 qubits (Z_4 x Z_3), Fourier transform, measure.

    The outcome k occurs with probability |C^(k)|^2 / (12 |C|): the Lewin-Quinn Fourier magnitudes, sampled.
    """
    C = pcset(C, 12)
    v4, v3 = QuantumRegister(2, "v4"), QuantumRegister(2, "v3")
    qc = QuantumCircuit(v4, v3)
    amp = np.zeros(16)
    for c in C:
        amp[(c % 4) + 4 * (c % 3)] = 1 / np.sqrt(len(C))
    qc.append(StatePreparation(amp), list(v4) + list(v3))
    qc_.qft(qc, list(v4), inverse=True)
    qc.append(qc_.f3_gate(), list(v3))
    c4, c3 = ClassicalRegister(2, "c4"), ClassicalRegister(2, "c3")
    qc.add_register(c4, c3)
    qc.measure(v4, c4)
    qc.measure(v3, c3)
    return qc


def species_relation():
    fs = cp.FirstSpecies(cp.diatonic(60, 72), cp.diatonic(60, 72))
    return st.relation(fs.lower, fs.upper, fs.vertical_ok)


def build_suite(groups=None):
    """All circuits, optionally restricted to some groups."""
    items = []
    for x in (0, 1):
        for y in (0, 1):
            # logical qubits (A, B) sit on two neighbouring physical qubits
            items.append(_split(f"chsh_x{x}_y{y}", "chsh", qc_.chsh_parts(x, y), {"x": x, "y": y}, "chsh", line=(0, 1)))
    for r in range(3):
        for c in range(3):
            # along a line of four physical qubits: B1, A1, A2, B2 (logical indices 2, 0, 1, 3), so that both Bell pairs
            # and the A1-A2 gate of row 2 are between neighbours; only the B1-B2 gate of column 2 needs routing
            items.append(_split(f"magic_r{r}_c{c}", "magic", qc_.magic_square_parts(r, c), {"r": r, "c": c}, "magic", line=(2, 0, 1, 3)))
    for rule, C in Z4_RULES.items():
        for dec in (False, True):
            for basis in ("note", "fourier"):
                name = f"z4_{rule}_{basis}" + ("_decohered" if dec else "")
                items.append(_split(name, "z4", qc_.interval_rule_parts(C, 2, basis, dec),
                                    {"rule": rule, "C": C, "n": 2, "basis": basis, "decohered": dec},
                                    f"z4_{rule}" + ("_decohered" if dec else "")))
    for rule, C in Z8_RULES.items():
        for basis in ("note", "fourier"):
            items.append(_split(f"z8_{rule}_{basis}", "z8", qc_.interval_rule_parts(C, 3, basis),
                                {"rule": rule, "C": C, "n": 3, "basis": basis, "decohered": False}, f"z8_{rule}"))
    for rule, C in TET12_RULES.items():
        for basis in ("note", "fourier"):
            items.append(_split(f"tet12_{rule}_{basis}", "tet12", qc_.crt_rule_parts(C, basis),
                                {"rule": rule, "C": C, "basis": basis}, f"tet12_{rule}"))
    for name, C in PCSETS.items():
        items.append(Item(f"pcset_{name}", "pcset", pcset_fourier_circuit(C), {"set": name, "C": C}))
    items.append(Item("species_vertical_note", "species", qc_.relation_circuit(species_relation()), {}))
    if groups is None or "step" in groups:
        for name in STEP_GAMES:
            game, strategy, bound = step_game(name)
            for x in range(game.nx):
                for y in range(game.ny):
                    if game.pi[x, y] > 0:
                        items.append(_split(f"step_{name}_l{x}_u{y}", "step", qc_.planar_strategy_parts(strategy, x, y),
                                            {"game": name, "x": x, "y": y, "win": game.win[x, y].tolist(), "classical_bound": bound,
                                             "verticals": game.labels["verticals"]}, f"step_{name}", line=(0, 1)))
    if groups:
        items = [it for it in items if it.group in set(groups)]
    return items


# ----------------------------------------------------------------------------- distributions

def ideal_distribution(item):
    """Exact noiseless distribution over the classical bits, straight from the statevector."""
    circ = item.circuit
    bare = QuantumCircuit(*circ.qregs)
    meas = {}
    for inst in circ.data:
        if inst.operation.name == "measure":
            meas[circ.find_bit(inst.clbits[0]).index] = circ.find_bit(inst.qubits[0]).index
        else:
            bare.append(inst.operation, inst.qubits)
    probs = Statevector.from_instruction(bare).probabilities()
    idx = np.arange(len(probs))
    out = np.zeros(len(probs), dtype=np.int64)
    for c, q in meas.items():
        out |= ((idx >> q) & 1) << c
    dist = np.zeros(2**circ.num_clbits)
    np.add.at(dist, out, probs)
    return dist


def two_voice(dist, n):
    """P[a, b] from a distribution over two n-bit registers (voice A in the low bits)."""
    return np.asarray(dist).reshape(2**n, 2**n).T


def pcset_k_distribution(dist):
    """Distribution of the Fourier index k in Z_12 from the 4 measured bits (c4, c3), plus the leaked mass."""
    P = np.zeros(12)
    leak = 0.0
    for idx, p in enumerate(dist):
        m4, m3 = idx & 3, (idx >> 2) & 3
        if m3 == 3:
            leak += p
        else:
            P[qc_.crt_decode((3 * m4) % 4, m3)] += p
    return P, leak


# ----------------------------------------------------------------------------- scores

def _witness_terms(out, inside, kept_fraction, m_pred, d, shots):
    """Add the set-membership (Fano) bound on H(A|B) to a score: its value at the observed error rate, and, when the
    distribution comes from `shots` samples, its 97.5% upper confidence bound (states.certified_entropy_upper)."""
    if kept_fraction <= 0:            # no shot inside the encoded outcomes: nothing is learned, the bound is the trivial one
        out["H_fano"] = float(np.log2(d))
        if shots:
            out.update(kept=0, errors=0, H_upper=float(np.log2(d)))
        return out
    e = 1 - inside / kept_fraction
    out["H_fano"] = st.fano_bound(e, m_pred, d)
    if shots:
        kept = int(round(shots * kept_fraction))
        errors = int(round(shots * (kept_fraction - inside)))
        out.update(kept=kept, errors=errors, H_upper=st.certified_entropy_upper(errors, kept, m_pred, d))
    return out


def score(item, dist, shots=None):
    """Numbers computed from one circuit's outcome distribution.

    shots: number of samples behind `dist` (None for an exact distribution). With shots, entropies carry the
    Miller-Madow correction (a point estimate only) and the witness terms carry a certified upper bound.
    """
    g, m = item.group, item.meta
    dist = np.asarray(dist, dtype=float)
    if g == "chsh":
        P = two_voice(dist, 1)
        same = P[0, 0] + P[1, 1]
        return {"win": float(same if games.CHSH_RULE[m["x"], m["y"]] == 0 else 1 - same)}
    if g == "magic":
        P = two_voice(dist, 2)
        win = sum(P[a, b] for a in range(4) for b in range(4) if qc_.magic_square_win(m["r"], m["c"], a, b))
        return {"win": float(win)}
    if g in ("z4", "z8"):
        n = m["n"]
        N = 2**n
        P = two_voice(dist, n)
        out = {"H_A_given_B": st.conditional_entropy(P, shots)}
        if m["basis"] == "note":
            out["rule_satisfaction"] = float((P * st.interval_rule(m["C"], N)).sum())
            return _witness_terms(out, out["rule_satisfaction"], 1.0, len(pcset(m["C"], N)), N, shots)
        out["anticorrelation"] = float(sum(P[k, (-k) % N] for k in range(N)))
        return _witness_terms(out, out["anticorrelation"], 1.0, 1, N, shots)
    if g == "tet12":
        P, leak = qc_.crt_joint_from_probabilities(dist, m["basis"])
        total = float(P.sum())
        Pn = P / total if total > 0 else np.full(P.shape, 1.0 / P.size)   # no accepted shot: a placeholder; kept = 0 flags it
        kept = shots * total if shots else None  # samples that survive post-selection
        out = {"leakage": float(leak), "H_A_given_B_postselected": st.conditional_entropy(Pn, kept if kept else None)}
        if m["basis"] == "note":
            out["rule_satisfaction"] = float((P * st.interval_rule(m["C"], 12)).sum())
            return _witness_terms(out, out["rule_satisfaction"], float(P.sum()), len(pcset(m["C"], 12)), 12, shots)
        out["anticorrelation"] = float(sum(P[k, (-k) % 12] for k in range(12)))
        return _witness_terms(out, out["anticorrelation"], float(P.sum()), 1, 12, shots)
    if g == "pcset":
        P, leak = pcset_k_distribution(dist)
        lam = st.schmidt_from_dft(m["C"], 12)
        return {"leakage": float(leak), "tvd_from_dft_spectrum": 0.5 * float(np.abs(P - lam).sum() + leak),
                "p_k": [float(x) for x in P]}
    if g == "step":
        P = two_voice(dist, 1)  # P[a, b], answer 0 = one step up, answer 1 = one step down
        return {"win": float((P * np.asarray(m["win"])).sum())}
    if g == "species":
        M = species_relation()
        P = two_voice(dist, 3)
        return {"rule_satisfaction": float((P * M).sum()),
                "tvd_from_ideal": 0.5 * float(np.abs(P - st.note_distribution(st.rule_state(M))).sum())}
    raise ValueError(g)


def summarize(items, dists, shots=None):
    """Group-level results from {item name: distribution}: game values, witnesses, rule satisfaction.

    shots: None for exact distributions, or {item name: number of samples} for estimated ones.
    """
    by = {it.name: it for it in items}
    sc = {name: score(by[name], d, shots[name] if shots else None) for name, d in dists.items() if name in by}
    out = {}

    def game(key, names, wins=None):
        """Success rate of a game with equally likely questions: the plain average over its circuits. With shot
        counts that are the same for every circuit, also the pooled numbers of wins and of shots, from which
        hardware/analyze_run.py takes an exact binomial confidence limit."""
        wins = [sc[n]["win"] for n in names] if wins is None else wins
        out[key] = float(np.mean(wins))
        if shots and len({shots[n] for n in names}) == 1:
            out[key + "_wins"] = int(round(sum(w * shots[n] for w, n in zip(wins, names))))
            out[key + "_shots"] = int(sum(shots[n] for n in names))
        return wins

    chsh = [n for n in sc if by[n].group == "chsh"]
    if len(chsh) == 4:
        wins = game("chsh_mean_win", chsh)
        out["chsh_S"] = float(sum(2 * w - 1 for w in wins))      # = 8 * chsh_mean_win - 4
    magic = [n for n in sc if by[n].group == "magic"]
    if len(magic) == 9:
        out["magic_min_win"] = float(np.min(game("magic_mean_win", magic)))
    for name in STEP_GAMES:
        names = [n for n in sc if by[n].group == "step" and by[n].meta["game"] == name]
        if names and len(names) == by[names[0]].meta["verticals"]:
            game(f"step_{name}_win", names)
    # the measurements of the generic game, scored by the rules of exact C major (27 of its 28 verticals)
    generic = {(by[n].meta["x"], by[n].meta["y"]): n for n in sc if by[n].group == "step" and by[n].meta["game"] == "generic"}
    if len(generic) == 28:
        cmajor = _cmajor_game()
        asked = [(x, y) for x in range(cmajor.nx) for y in range(cmajor.ny) if cmajor.pi[x, y] > 0]
        game("step_cmajor_inherited_win", [generic[q] for q in asked],
             [float((two_voice(np.asarray(dists[generic[x, y]], dtype=float), 1) * cmajor.win[x, y]).sum()) for x, y in asked])

    def witness(prefix, a, b, suffix=""):
        """The three versions of the witness from the note-basis score a and the Fourier-basis score b."""
        h = "H_A_given_B" + suffix
        out[f"{prefix}_witness_W{suffix}"] = a[h] + b[h]                      # point estimate (plug-in)
        out[f"{prefix}_witness_fano{suffix}"] = a["H_fano"] + b["H_fano"]     # set-membership bound at the observed error rates
        if "H_upper" in a and "H_upper" in b:
            out[f"{prefix}_witness_upper95{suffix}"] = a["H_upper"] + b["H_upper"]   # certified 95% upper bound on W

    for prefix, rules, n in (("z4", Z4_RULES, 2), ("z8", Z8_RULES, 3)):
        for rule in rules:
            note, four = f"{prefix}_{rule}_note", f"{prefix}_{rule}_fourier"
            if note in sc and four in sc:
                out[f"{prefix}_{rule}_rule_satisfaction"] = sc[note]["rule_satisfaction"]
                out[f"{prefix}_{rule}_fourier_anticorrelation"] = sc[four]["anticorrelation"]
                witness(f"{prefix}_{rule}", sc[note], sc[four])
                out[f"{prefix}_{rule}_witness_bound"] = float(n)
            dn, df = f"{prefix}_{rule}_note_decohered", f"{prefix}_{rule}_fourier_decohered"
            if dn in sc and df in sc:
                out[f"{prefix}_{rule}_decohered_rule_satisfaction"] = sc[dn]["rule_satisfaction"]
                out[f"{prefix}_{rule}_decohered_fourier_anticorrelation"] = sc[df]["anticorrelation"]
                witness(f"{prefix}_{rule}_decohered", sc[dn], sc[df])
    for rule in TET12_RULES:
        note, four = f"tet12_{rule}_note", f"tet12_{rule}_fourier"
        if note in sc and four in sc:
            out[f"tet12_{rule}_rule_satisfaction"] = sc[note]["rule_satisfaction"]
            out[f"tet12_{rule}_fourier_anticorrelation"] = sc[four]["anticorrelation"]
            out[f"tet12_{rule}_leakage"] = max(sc[note]["leakage"], sc[four]["leakage"])
            witness(f"tet12_{rule}", sc[note], sc[four], "_postselected")
            out[f"tet12_{rule}_kept_fraction_note"] = 1 - sc[note]["leakage"]
            out[f"tet12_{rule}_kept_fraction_fourier"] = 1 - sc[four]["leakage"]
            out[f"tet12_{rule}_witness_bound"] = float(np.log2(12))
    for name in PCSETS:
        if f"pcset_{name}" in sc:
            out[f"pcset_{name}_tvd_from_dft_spectrum"] = sc[f"pcset_{name}"]["tvd_from_dft_spectrum"]
    if "species_vertical_note" in sc:
        out["species_rule_satisfaction"] = sc["species_vertical_note"]["rule_satisfaction"]
        out["species_tvd_from_ideal"] = sc["species_vertical_note"]["tvd_from_ideal"]
    return out, sc


_CACHE = {}


def _cmajor_game():
    if "cmajor" not in _CACHE:
        _CACHE["cmajor"] = rg.circle_game()
    return _CACHE["cmajor"]


def summarize_counts(items, counts):
    """summarize() for raw integer counts: point estimates, plus certified upper bounds for the witnesses."""
    shots = {k: int(np.sum(v)) for k, v in counts.items()}
    dists = {k: np.asarray(v) / shots[k] for k, v in counts.items()}
    return summarize(items, dists, shots)


def bootstrap(items, counts, B=300, seed=0):
    """95% intervals for summarize_counts() by multinomial resampling of every circuit's counts.

    The interval is the basic (reverse-percentile) bootstrap interval, [2 t - q_hi, 2 t - q_lo]. Use it for averages
    of counts (game success rates, rule satisfaction). Do NOT use it to certify entanglement: for the entropy-based
    witness it can lie entirely below the bound for a product state (independent review, December 2026); the
    verdicts for the witness come from the `_witness_upper95` entries of summarize_counts instead.
    counts: {item name: integer array over the classical bits}.
    """
    rng = np.random.default_rng(seed)
    point = summarize_counts(items, counts)[0]
    samples = []
    for _ in range(B):
        res = {}
        for name, c in counts.items():
            c = np.asarray(c)
            shots = int(c.sum())
            res[name] = rng.multinomial(shots, c / shots)
        samples.append(summarize_counts(items, res)[0])
    out = {}
    for k in point:
        q_lo, q_hi = np.percentile([s_[k] for s_ in samples], [2.5, 97.5])
        out[k] = (float(2 * point[k] - q_hi), float(2 * point[k] - q_lo))
    return out
