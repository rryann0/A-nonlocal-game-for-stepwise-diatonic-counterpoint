"""s02. Exact C major (Proposition 3; PROOFS.md T9 and T9'): the expansion of the number of wins, the generic
strategy unchanged, a bound of my own on strategies with unbiased answers, the argument for a maximally entangled
pair of qubits on all 2^14 patterns of fixed answers, and what maximally entangled states of higher dimension do.

Third review; written from the draft's text. Nothing is imported from the package under review; two stored
strategies of the package are read as data and re-scored here from the Born rule.
Run:  python -I s02_exact_c_major.py /path/to/qsound-paper
"""
import cmath
import itertools
import json
import math
import pathlib
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import linprog, minimize

import r3common as rc

PKG = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None
FAILED = []


def check(cond, text):
    if not cond:
        FAILED.append(text)
    print(("  ok    " if cond else "  FAIL  ") + text)


def section(t):
    print("\n== " + t + " ==")


rng = np.random.default_rng(20261204)
t_start = time.time()
g = rc.cmajor_game()
gen = rc.cyclic_game(7, {0, 2, 4, 5}, {0, 4})

# ------------------------------------------------------------------------------------------------------------
section("1. The game")
missing = sorted(set(gen.verticals) - set(g.verticals))
print("  verticals:", g.V, "; generic verticals not asked:", [(rc.NAMES[l], rc.NAMES[u]) for l, u in missing])
check(g.V == 27 and missing == [(6, 3)], "27 verticals; only B under F is removed")
diff = [(rc.NAMES[l], rc.NAMES[u], a, b) for (l, u) in g.verticals for a in (1, -1) for b in (1, -1)
        if ((a, b) in g.win[(l, u)]) != ((a, b) in gen.win[(l, u)])]
print("  moves whose verdict differs from the generic game:", diff)
check(diff == [("C", "E", -1, 1)], "nothing else changes: only C under E, (lower down, upper up)")
plans = list(itertools.product((1, -1), repeat=7))
table = {(a, b): g.wins_of_plans(a, b) for a in plans for b in plans}
best = max(table.values())
n_opt = sum(v == best for v in table.values())
print(f"  classical: {best} of 27 = {best / 27:.6f}; optimal pairs of plans: {n_opt}")
check(best == 23 and g.classical_wins()[0] == 23, "classical value 23/27, by enumeration of all 2^14 pairs of plans")

# ------------------------------------------------------------------------------------------------------------
section("2. Proposition 3(ii): the expansion")
const, N, nA, nB = g.affine_form()
cg, Ng, _, _ = gen.affine_form()
print("  constant:", const, "; lower-voice terms x4:", dict(zip(rc.NAMES, nA)), "; upper-voice terms x4:", dict(zip(rc.NAMES, nB)))
changed = [(rc.NAMES[l], rc.NAMES[u], Ng[l][u], N[l][u]) for l in range(7) for u in range(7) if Ng[l][u] != N[l][u]]
print("  entries of N that differ from 4K (lower, upper, generic, C major):", changed)
check(const == 17 and nA == [1, 0, 0, 0, 0, 0, -1] and nB == [0, 0, -1, 1, 0, 0, 0], "17 + ... + (a_C - a_B)/4 + (b_F - b_E)/4")
check(changed == [("C", "E", 0, 1), ("B", "F", -1, 0)], "N = 4K with the entry of B under F removed and 1 added at C under E")
exact = all(4 * wv == 68 + sum(N[l][u] * a[l] * b[u] for l in range(7) for u in range(7)) + (a[0] - a[6]) + (b[3] - b[2])
            for (a, b), wv in table.items())
check(exact, "the expansion holds on all 2^14 pairs of plans (integers)")
worst = 0.0
for trial in range(300):
    if trial % 3 == 2:
        psi_, EA_, EB_ = rc.random_quantum_strategy(7, 7, int(rng.integers(2, 4)), rng)
        p = rc.born(psi_, EA_, EB_)
        m, mp_, E = rc.box_from_probabilities(p, 7, 7)
    else:
        m, mp_, E = rc.random_ns_box(7, 7, rng, extreme=(trial % 3 == 1))
        p = rc.box_probabilities(m, mp_, E)
    formula = 17 + (sum(N[l][u] * E[l, u] for l in range(7) for u in range(7)) + m[0] - m[6] + mp_[3] - mp_[2]) / 4
    worst = max(worst, abs(g.win_probability(p) - formula))
check(worst < 1e-12, f"and on 300 random no-signalling and quantum behaviours, with means and correlations (largest error {worst:.1e})")

# ------------------------------------------------------------------------------------------------------------
section("3. Proposition 3(i): the pair and the measurements of Corollary 1, unchanged")
kap, c0 = rc.profile(7, {0, 2, 4, 5}, {0, 4})
phi = -cmath.phase(rc.fourier(kap)[2])
tl = [4 * math.pi * l / 7 for l in range(7)]
tu = [4 * math.pi * u / 7 + phi for u in range(7)]
psi, EA, EB = rc.planar_strategy(math.pi / 4, tl, tu)
p = rc.born(psi, EA, EB)
generic_total = gen.win_probability(p)
lost_vertical = p[(6, 3)][(1, -1)]
lost_move = p[(0, 2)][(-1, 1)]
t9 = g.win_probability(p) / 27
print(f"  [{generic_total:.5f} - {lost_vertical:.5f} - {lost_move:.5f}] / 27 = {(generic_total - lost_vertical - lost_move) / 27:.6f}; Born-rule score in exact C major {t9:.10f}; 23/27 = {23 / 27:.6f}")
check(abs(t9 - (generic_total - lost_vertical - lost_move) / 27) < 1e-13 and
      (f"{generic_total:.5f}", f"{lost_vertical:.5f}", f"{lost_move:.5f}", f"{t9:.6f}") == ("23.69779", "0.42432", "0.01519", "0.861418"),
      "23.69779 - 0.42432 - 0.01519, value 0.861418 > 23/27, as printed")
check(abs(lost_vertical - (1 - math.cos(16 * math.pi / 7 + phi)) / 4) < 1e-14 and abs(lost_move - (1 - math.cos(8 * math.pi / 7 + phi)) / 4) < 1e-14,
      "the two subtractions are (1 - cos(4 pi d/7 + phi))/4 at d = 4 and d = 2")

# ------------------------------------------------------------------------------------------------------------
section("4. Proposition 3(iii), first half: strategies whose answers are all unbiased")
W = rc.bipartite_matrix(N)
val, y, V = rc.mixing_dual(W, rank=6, sweeps=60000, restarts=4, seed=3, tol=1e-17)
U40 = rc.exact_dual_bound(W, rc.repair_dual(W, y, slack=1e-13), bits=60)
unb_upper = (17 + U40 / 4) / 27
unb_reached = (17 + val / 4) / 27
print(f"  correlation part: reached by explicit unit vectors {val:.12f}; exact upper bound {float(U40):.12f}")
print(f"  unbiased answers: at most {float(unb_upper):.12f} (exact check), at least {unb_reached:.12f}")
check(unb_reached <= float(unb_upper) <= 0.8651671, "no strategy with unbiased answers exceeds 0.8651671, in any dimension (my own exact bound)")
check(float(unb_upper) - unb_reached < 1e-9, "my bracket for the best unbiased score is narrower than 1e-9")
Vg = V[1:]                                            # vector 0 stands for |psi>, which this problem does not use
G = Vg @ Vg.T
ev = np.linalg.eigvalsh(G)[::-1]
print("  eigenvalues of the Gram matrix of the 14 optimal vectors:", [round(float(x), 8) for x in ev[:5]])
check(ev[2] < 1e-6 * ev[1], "the optimal vectors lie in a plane, so one maximally entangled pair of qubits realises them")
vals_, vecs_ = np.linalg.eigh(G)
plane = vecs_[:, -2:] * np.sqrt(vals_[-2:])
ang = np.concatenate([[0.0], np.arctan2(plane[:, 1], plane[:, 0])])   # index 1..7 lower voice, 8..14 upper voice


def unbiased_planar_score(th):
    return sum(N[l][u] * math.cos(th[7 + u] - th[l]) for l in range(7) for u in range(7))


res = minimize(lambda th: -unbiased_planar_score(th), np.concatenate([ang[1:8], ang[8:15]]), method="BFGS", options={"gtol": 1e-13})
th = res.x
psi_m, EA_m, EB_m = rc.planar_strategy(math.pi / 4, list(th[:7]), list(th[7:]))
pm = rc.born(psi_m, EA_m, EB_m)
mine = g.win_probability(pm) / 27
mm, mmp, _ = rc.box_from_probabilities(pm, 7, 7)
print(f"  one maximally entangled pair, angles re-tuned here (Born rule): {mine:.12f}; largest bias of an answer {max(abs(mm).max(), abs(mmp).max()):.1e}")
check(f"{mine:.7f}" == "0.8651670" and mine <= float(unb_upper), "re-tuned angles on a maximally entangled pair reach 0.8651670")
if PKG is not None:
    st = json.loads((PKG / "results" / "e13_cmajor_unbiased_strategy.json").read_text())
    ps = rc.born(*rc.planar_strategy(math.pi / 4, st["angles_lower_voice"], st["angles_upper_voice"]))
    stored = g.win_probability(ps) / 27
    print(f"  the package's stored unbiased strategy, re-scored here: {stored:.12f} (file says {st['value']:.12f})")
    check(abs(stored - st["value"]) < 1e-12 and stored <= float(unb_upper), "stored unbiased strategy reproduces its value and respects my bound")
# bounds on ALL strategies from the first NPA level (weaker than the level 1+AB bound the draft quotes, 0.8654816)
W1 = rc.level1_matrix(N, nA, nB)
val1, U1, _ = rc.sdp_bound(W1, rank=7, sweeps=20000, restarts=3, seed=5)
print(f"  first NPA level, moment matrix alone (my own, exact check): at most {float((17 + U1 / 4) / 27):.8f}; explicit vectors reach {(17 + val1 / 4) / 27:.8f}")
sv, U1p = rc.level1_with_positivity(N, nA, nB, g.verticals)
lvl1 = float((17 + U1p / 4) / 27)
print(f"  first NPA level with p(a,b|x,y) >= 0 (my own, exact check): at most {lvl1:.8f}; solver value {(17 + sv / 4) / 27:.8f}  [RESULTS.md, E9 Part B: relaxation value 0.867335]")
check(abs(lvl1 - 0.867335) < 2e-6, "my level-1 bound with positivity reproduces the package's level-1 relaxation value 0.867335")
print("  (the level 1+AB bound 0.8654816 quoted in the draft is recomputed, with an exact check, in s10_npa_bounds.py)")

# ------------------------------------------------------------------------------------------------------------
section("5. The best strategy known, re-scored")
best_known = None
if PKG is not None:
    st = json.loads((PKG / "qharmony" / "data" / "cmajor_planar_strategy.json").read_text())
    psi_b, EA_b, EB_b = rc.planar_strategy(st["state_angle"], st["angles_A"], st["angles_B"])
    pb = rc.born(psi_b, EA_b, EB_b)
    best_known = g.win_probability(pb) / 27
    mb_, mbp, Eb = rc.box_from_probabilities(pb, 7, 7)
    schmidt = sorted([math.cos(st["state_angle"]) ** 2, math.sin(st["state_angle"]) ** 2], reverse=True)
    print(f"  Born-rule score {best_known:.10f}; Schmidt probabilities {schmidt[0]:.4f}, {schmidt[1]:.4f}")
    print("  mean answer, lower voice:", {rc.NAMES[i]: round(float(v), 4) for i, v in enumerate(mb_)})
    print("  mean answer, upper voice:", {rc.NAMES[i]: round(float(v), 4) for i, v in enumerate(mbp)})
    single = (mb_[0] - mb_[6] + mbp[3] - mbp[2]) / 4 / 27
    corr = sum(N[l][u] * Eb[l, u] for l in range(7) for u in range(7)) / 4 / 27
    print(f"  of its score: constant {17 / 27:.7f}, correlations {corr:.7f}, single-voice terms {single:.7f}; an unbiased strategy can get at most {float(U40) / 108:.7f} from correlations")
    check(f"{best_known:.7f}" == "0.8654815" and (f"{schmidt[0]:.3f}", f"{schmidt[1]:.3f}") == ("0.533", "0.467"), "0.8654815 with Schmidt probabilities 0.533 and 0.467")
    check(round(100 * (1 - mb_[6]) / 2) == 52 and round(100 * (1 + mbp[3]) / 2) == 52, "lower voice down on B and upper voice up on F 52% of the time")
    check(best_known > float(unb_upper), "the best strategy known exceeds my bound for unbiased strategies: it needs biased answers")
    g1, g2, g3 = 100 * (t9 - 23 / 27), 100 * (mine - t9), 100 * (best_known - mine)
    print(f"  gain over written plans in points: {g1:.4f} (generic strategy) + {g2:.4f} (re-tuned angles) + {g3:.4f} (bias) = {g1 + g2 + g3:.4f}")
    check((f"{g1:.2f}", f"{g2:.2f}", f"{g3:.2f}", f"{g1 + g2 + g3:.2f}") == ("0.96", "0.37", "0.03", "1.36"), "0.96 + 0.37 + 0.03 = 1.36 points, as printed")
    noise = 17 / 27                                   # with the maximally mixed state every move has probability 1/4
    print(f"  visibility needed: best strategy {(23 / 27 - noise) / (best_known - noise):.4f}; generic strategy unchanged {(23 / 27 - noise) / (t9 - noise):.4f}")
    check(f"{(23 / 27 - noise) / (best_known - noise):.3f}" == "0.942", "visibility 0.942 for exact C major, as printed")

# ------------------------------------------------------------------------------------------------------------
section("6. Proposition 3(iii), second half: every strategy on a maximally entangled pair of qubits")
# The score is affine in each voice's measurement on each degree, so its maximum over two-outcome POVMs is reached at
# extreme points: +1, -1 (a fixed answer) or a projective measurement with a traceless observable. On a maximally
# entangled pair a traceless observable has mean 0 and correlation 0 with a fixed answer of the other voice. So for a
# pattern (S_A, S_B) of fixed answers:   wins <= 17 + (1/4) [ best plan on S_A x S_B, with the single-voice terms
#                                                            + max of sum N[l,u] x_l.y_u over the free notes ].
Nf = np.array(N, dtype=float)
subsets = [tuple(i for i in range(7) if (m >> i) & 1) for m in range(128)]
fixedA = np.array([[(m >> i) & 1 for i in range(7)] for m in range(128)], dtype=float)
# (a) the fixed part, exactly, in integers
fixed_part = np.zeros((128, 128), dtype=np.int64)
Ni = np.array(N, dtype=np.int64)
nAi, nBi = np.array(nA, dtype=np.int64), np.array(nB, dtype=np.int64)
maskB = np.array([[(m >> i) & 1 for i in range(7)] for m in range(128)], dtype=np.int64)
for sa, SA in enumerate(subsets):
    bestrow = None
    for signs in itertools.product((1, -1), repeat=len(SA)):
        a = np.zeros(7, dtype=np.int64)
        a[list(SA)] = signs
        col = np.abs(a @ Ni + nBi)                    # for each upper note, the best fixed answer earns |.|
        row = int(nAi @ a) + maskB @ col              # for each S_B at once
        bestrow = row if bestrow is None else np.maximum(bestrow, row)
    fixed_part[sa] = bestrow
check(17 + F(int(fixed_part[127, 127]), 4) == 23, "all answers fixed: the bound is the classical value, 23 wins")
# (b) the free part: a proposal for the dual from alternating maximisation over unit vectors, all patterns at once
free = 1 - fixedA
Nm = (Nf[None, None] * free[:, None, :, None] * free[None, :, None, :]).reshape(128 * 128, 7, 7)
NmT = np.ascontiguousarray(Nm.transpose(0, 2, 1))
r = 4
X = rng.normal(size=(128 * 128, 7, r)); X /= np.linalg.norm(X, axis=2, keepdims=True)
Y = rng.normal(size=(128 * 128, 7, r)); Y /= np.linalg.norm(Y, axis=2, keepdims=True)
for it in range(6000):
    GX = Nm @ Y
    nx_ = np.linalg.norm(GX, axis=2, keepdims=True)
    X = np.where(nx_ > 1e-300, GX / np.maximum(nx_, 1e-300), X)
    GY = NmT @ X
    ny_ = np.linalg.norm(GY, axis=2, keepdims=True)
    Y = np.where(ny_ > 1e-300, GY / np.maximum(ny_, 1e-300), Y)
pl = np.linalg.norm(Nm @ Y, axis=2) / 2               # proposal y_l = |sum_u N[l,u] y_u| / 2
qu = np.linalg.norm(NmT @ X, axis=2) / 2
reached = np.sum((Nm @ Y) * X, axis=(1, 2))           # the value the explicit vectors reach (a lower bound on the free part)
# floating-point repair, then the exact test pattern by pattern
Wall = np.zeros((128 * 128, 14, 14))
Wall[:, :7, 7:] = Nm
Wall[:, 7:, :7] = NmT
yall = np.concatenate([pl, qu], axis=1)
idx = np.arange(14)
D = -Wall.copy()
D[:, idx, idx] += 2 * yall
lam = np.linalg.eigvalsh(D)[:, 0]
yall = yall + np.maximum(0.0, 1e-11 - lam)[:, None] / 2
bounds = {}
t0 = time.time()
largest, where = F(0), None
looseness = 0.0
for sa in range(128):
    for sb in range(128):
        pidx = sa * 128 + sb
        FA = [i for i in range(7) if not (sa >> i) & 1]
        FB = [i for i in range(7) if not (sb >> i) & 1]
        if FA and FB:
            keep = FA + [7 + j for j in FB]
            Wsub = [[int(Wall[pidx, i, j]) for j in keep] for i in keep]
            Ufree = rc.exact_dual_bound(Wsub, [yall[pidx, i] for i in keep], bits=40)
            looseness = max(looseness, float(Ufree) - float(reached[pidx]))
        else:
            Ufree = F(0)
        wins_bound = 17 + (Ufree + int(fixed_part[sa, sb])) / 4
        bounds[(sa, sb)] = wins_bound
        if (sa, sb) != (0, 0) and wins_bound > largest:
            largest, where = wins_bound, (sa, sb)
print(f"  16384 patterns bounded in exact arithmetic [{time.time() - t0:.0f} s]; largest gap between a bound and what explicit vectors reach in its free part: {looseness:.1e}")
none_fixed = bounds[(0, 0)] / 27
print(f"  no answer fixed: {float(none_fixed):.10f}")
print(f"  at least one answer fixed: at most {float(largest / 27):.10f}, with lower {[rc.NAMES[i] for i in subsets[where[0]]]} and upper {[rc.NAMES[i] for i in subsets[where[1]]]} fixed")
check(float(none_fixed) <= 0.8651671 and largest / 27 < none_fixed, "every pattern with a fixed answer is bounded below the unbiased bound; so 0.8651671 holds for every strategy on a maximally entangled pair of qubits")
check(abs(float(largest / 27) - 0.854418) < 2e-6, "largest bound with a fixed answer: 0.854418, lower F and upper F fixed, as in PROOFS.md")
top = sorted(((float(v / 27), k) for k, v in bounds.items()), reverse=True)[:6]
print("  six largest bounds:", [(round(v, 7), [rc.NAMES[i] for i in subsets[k[0]]], [rc.NAMES[i] for i in subsets[k[1]]]) for v, k in top])
# the same from below: random and optimised strategies on a maximally entangled pair of qubits never exceed the bound
Zm, Xm, Ym = rc.Z2, rc.X2, np.array([[0, -1j], [1j, 0]])
Phi2 = np.eye(2, dtype=complex) / math.sqrt(2)


def seesaw_max_entangled(d, restarts, iters, seed):
    """Best score found on the maximally entangled state of two d-level systems: on it <A (x) B> = tr(A B^T)/d and
    <A> = tr(A)/d, so with the other voice fixed the best observable is a matrix sign function."""
    rg = np.random.default_rng(seed)
    Id = np.eye(d)

    def msign(Xh):
        w_, v_ = np.linalg.eigh((Xh + Xh.conj().T) / 2)
        return (v_ * np.where(w_ >= 0, 1.0, -1.0)) @ v_.conj().T

    def rand_obs():
        Hh = rg.normal(size=(d, d)) + 1j * rg.normal(size=(d, d))
        return msign(Hh + Hh.conj().T)

    best_v, best_s = -1, None
    for _ in range(restarts):
        B = [rand_obs() for _ in range(7)]
        last = -1
        for it in range(iters):
            A = [msign(sum(N[l][u] * B[u].T for u in range(7)) + nA[l] * Id) for l in range(7)]
            B = [msign(sum(N[l][u] * A[l].T for l in range(7)) + nB[u] * Id) for u in range(7)]
            v = 17 + (sum(N[l][u] * np.trace(A[l] @ B[u].T).real for l in range(7) for u in range(7))
                      + sum(nA[l] * np.trace(A[l]).real for l in range(7)) + sum(nB[u] * np.trace(B[u]).real for u in range(7))) / (4 * d)
            if v - last < 1e-13:
                break
            last = v
        if v > best_v:
            best_v, best_s = v, (A, B)
    return best_v / 27, best_s


for d, restarts in ((2, 400), (3, 400), (4, 400), (5, 200), (6, 200), (8, 120)):
    v, (A, B) = seesaw_max_entangled(d, restarts, 600, 100 + d)
    # re-score from the Born rule with explicit projectors
    psi_d = np.eye(d, dtype=complex) / math.sqrt(d)
    EAd = [{1: (np.eye(d) + a_) / 2, -1: (np.eye(d) - a_) / 2} for a_ in A]
    EBd = [{1: (np.eye(d) + b_) / 2, -1: (np.eye(d) - b_) / 2} for b_ in B]
    vb = g.win_probability(rc.born(psi_d, EAd, EBd)) / 27
    biases = [round(float(np.trace(a_).real / d), 3) for a_ in A] + [round(float(np.trace(b_).real / d), 3) for b_ in B]
    assert abs(v - vb) < 1e-9
    print(f"  maximally entangled state of dimension {d}: best score found {vb:.10f} (see-saw, {restarts} starts); biases of the answers {sorted(set(biases))}")
    if d == 2:
        check(vb <= float(none_fixed) + 1e-12 and abs(vb - mine) < 1e-7, "dimension 2: the search stops at the unbiased optimum, below the bound")
    else:
        print(f"      compared with 0.8651671 (qubit bound) and {best_known if best_known else 0.8654815:.7f} (best strategy known): "
              + ("ABOVE the qubit bound" if vb > 0.8651671 else "not above the qubit bound"))

print(f"\n[{time.time() - t_start:.0f} s]")
print("\n" + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECK(S) FAILED: {FAILED}"))
sys.exit(1 if FAILED else 0)
