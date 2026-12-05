"""Counterpoint without communication: nonlocal games whose winning condition is a voice-leading rule.

Why games. A single measurement basis always gives an ordinary joint distribution, which two classical
devices with shared randomness reproduce exactly. Entanglement only becomes necessary when each voice
must respond to a private cue (a choice of measurement) and the pair of responses must satisfy a rule
that depends on both cues. The largest success probability of classical voices is then strictly below
what entangled voices reach, and that gap is a theorem (Bell 1964; Clauser, Horne, Shimony, Holt 1969).

Relative-motion (XOR) games
  each voice receives a cue x, y and answers with a direction a, b in {0 = up, 1 = down};
  the rule fixes, for every pair of cues, whether the motion must be similar (a = b) or contrary (a != b).
  Whether two voices move in similar or contrary motion is exactly the XOR of their directions, so the
  theory of XOR games applies to any context-dependent rule about relative motion.

Magic square
  a 3 x 3 score of binary choices whose row rules and column rules contradict each other, so that it
  cannot be written down, yet two entangled voices can always perform any requested row and column
  and agree where they cross (Mermin 1990; Peres 1990; Aravind 2004).

Everything here is exact numpy; circuits.py holds the gate-level versions.
"""

from itertools import product

import numpy as np

I2 = np.eye(2)
X = np.array([[0.0, 1.0], [1.0, 0.0]])
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]])
Z = np.array([[1.0, 0.0], [0.0, -1.0]])


# ----------------------------------------------------------------------------- XOR games

def xor_classical_value(f, pi=None):
    """Best classical success probability of the XOR game with target parity f[x][y], by full enumeration.

    Deterministic strategies suffice: shared randomness is a mixture of them and cannot beat the best one.
    """
    f = np.asarray(f) % 2
    m, n = f.shape
    pi = np.full((m, n), 1.0 / (m * n)) if pi is None else np.asarray(pi, dtype=float)
    best = 0.0
    for a in product((0, 1), repeat=m):
        for b in product((0, 1), repeat=n):
            win = ((np.add.outer(a, b) % 2) == f)
            best = max(best, float((pi * win).sum()))
    return best


def xor_quantum_value(f, pi=None, restarts=50, iters=500, seed=0):
    """Best entangled success probability of an XOR game.

    By Tsirelson's theorem the optimal quantum bias is max sum_xy pi(x,y) (-1)^f(x,y) <u_x, v_y> over unit
    vectors. That is a small semidefinite program; alternating maximisation from random starts solves these
    instances and is cross-checked in the tests against the closed form for CHSH, (1 + 1/sqrt 2) / 2.
    """
    f = np.asarray(f) % 2
    m, n = f.shape
    pi = np.full((m, n), 1.0 / (m * n)) if pi is None else np.asarray(pi, dtype=float)
    G = pi * (1 - 2 * f)
    rng = np.random.default_rng(seed)
    best = -1.0
    for _ in range(restarts):
        u = rng.normal(size=(m, m + n))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        for _ in range(iters):
            v = G.T @ u
            v /= np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-300)
            u = G @ v
            u /= np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-300)
        best = max(best, float((G * (u @ v.T)).sum()))
    return (1 + best) / 2


# The CHSH rule as counterpoint: similar motion unless both voices are cued, then contrary motion.
CHSH_RULE = np.array([[0, 0], [0, 1]])
CHSH_ANGLES_A = (0.0, np.pi / 2)        # voice A measures cos(t) Z + sin(t) X
CHSH_ANGLES_B = (np.pi / 4, -np.pi / 4)  # voice B likewise
TSIRELSON = (1 + 1 / np.sqrt(2)) / 2


def chsh_win_probabilities(visibility=1.0):
    """Success probability for each cue pair with the standard strategy on v |Phi+><Phi+| + (1 - v) I/4."""
    out = np.zeros((2, 2))
    for x, y in product((0, 1), repeat=2):
        corr = visibility * np.cos(CHSH_ANGLES_A[x] - CHSH_ANGLES_B[y])  # E[(-1)^(a+b)]
        out[x, y] = (1 + corr) / 2 if CHSH_RULE[x, y] == 0 else (1 - corr) / 2
    return out


def chsh_S(win):
    """CHSH value S = E00 + E01 + E10 - E11 from the four success probabilities p_xy: S = sum_xy (2 p_xy - 1).

    Classical voices satisfy S <= 2 (mean success 3/4); quantum mechanics allows up to 2 sqrt 2 (mean success 0.854).
    """
    return float(4 * (2 * np.mean(win) - 1))


def motion_rule_table():
    """All 16 two-cue rules about relative motion, with their classical and quantum values."""
    rows = []
    for bits in product((0, 1), repeat=4):
        f = np.array(bits).reshape(2, 2)
        rows.append({
            "rule_f00_f01_f10_f11": "".join(map(str, bits)),
            "contrary_motion_required_for": ", ".join(f"({x},{y})" for x in (0, 1) for y in (0, 1) if f[x, y]) or "never",
            "classical_value": xor_classical_value(f),
            "quantum_value": xor_quantum_value(f),
        })
    return rows


# ----------------------------------------------------------------------------- magic square

def kron(a, b):
    return np.kron(a, b)


# SQUARE[r][c] is a two-qubit observable; rows multiply to +I, columns to +I, +I, -I.
SQUARE = [
    [kron(X, I2), kron(I2, X), kron(X, X)],
    [kron(I2, Z), kron(Z, I2), kron(Z, Z)],
    [kron(X, Z), kron(Z, X), kron(Y, Y).real],
]
ROW_PARITY = (+1, +1, +1)
COL_PARITY = (+1, +1, -1)


def square_is_valid():
    """Check the algebra: each row and column commutes pairwise and multiplies to the stated sign."""
    ok = True
    for r in range(3):
        row = SQUARE[r]
        ok &= np.allclose(row[0] @ row[1] @ row[2], ROW_PARITY[r] * np.eye(4))
        ok &= all(np.allclose(row[i] @ row[j], row[j] @ row[i]) for i in range(3) for j in range(3))
    for c in range(3):
        col = [SQUARE[r][c] for r in range(3)]
        ok &= np.allclose(col[0] @ col[1] @ col[2], COL_PARITY[c] * np.eye(4))
        ok &= all(np.allclose(col[i] @ col[j], col[j] @ col[i]) for i in range(3) for j in range(3))
    return bool(ok)


def magic_square_classical_value():
    """Best classical success probability, by enumerating every deterministic strategy: 8/9.

    Voice A answers each row with three signs of product +1; voice B answers each column with three signs
    whose product is +1, +1, -1. They win a round (r, c) when they agree on the shared cell.
    """
    rows = [t for t in product((1, -1), repeat=3) if np.prod(t) == 1]
    cols = {p: [t for t in product((1, -1), repeat=3) if np.prod(t) == p] for p in (1, -1)}
    best = 0
    for A in product(rows, repeat=3):
        for B in product(cols[1], cols[1], cols[-1]):
            wins = sum(A[r][c] == B[c][r] for r in range(3) for c in range(3))
            best = max(best, wins)
    return best / 9


def a_written_score_exists():
    """Is there any 3 x 3 grid of signs with every row product +1 and column products +1, +1, -1? (No.)"""
    for cells in product((1, -1), repeat=9):
        g = np.array(cells).reshape(3, 3)
        if all(g[r].prod() == ROW_PARITY[r] for r in range(3)) and all(g[:, c].prod() == COL_PARITY[c] for c in range(3)):
            return True
    return False


def magic_square_quantum_win(r, c, visibility=1.0):
    """Exact success probability for cue pair (r, c) when the voices share two Bell pairs and measure row r / column c.

    Qubit order in the 16-dimensional state is (A1, A2, B1, B2). With visibility < 1 the state is mixed with white noise.
    """
    bell = np.zeros((2, 2, 2, 2))
    for i in range(2):
        for j in range(2):
            bell[i, j, i, j] = 0.5
    phi = bell.reshape(16)
    rho = visibility * np.outer(phi, phi) + (1 - visibility) * np.eye(16) / 16
    OA = SQUARE[r][c]
    OB = SQUARE[r][c]  # all nine observables are real symmetric, so B measures the same operator
    agree = (np.eye(16) + np.kron(OA, OB)) / 2  # projector onto equal outcomes for the shared cell
    return float(np.trace(rho @ agree).real)
