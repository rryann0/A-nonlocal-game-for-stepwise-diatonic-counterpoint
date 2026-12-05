# Statements and proofs

Short proofs of the statements that the code checks numerically. Nothing here is a hardware result. Each statement
names the test or experiment that checks it. Notation: Z_N is the cyclic group of N pitch classes; w = exp(2 pi i / N);
log is base 2; h(p) = -p log p - (1-p) log(1-p).

Three kinds of number appear and are kept apart:

- **exact**: a closed form, or an exhaustive enumeration in integer arithmetic;
- **achieved**: the success probability of an explicit state and explicit measurements, computed from the Born rule
  (a lower bound on the best entangled value);
- **certified**: an upper bound whose proof is checked in exact integer arithmetic (P10). A semidefinite solver proposes
  it, but its correctness does not depend on the solver.

A number that a semidefinite solver merely returned is called a *relaxation value* and proves nothing by itself.

Which statements are new is a separate question, answered in `PLAN.md` ("What is new and what is not"). In short:
P1 to P6 are known results applied to musical relations, and the credit for each is given there. The game of T7, its
value, T9 and the numbers of P10 are new as far as the searches made here and by the reviewers found. T12 (section 8) obtains the value of a whole
family of such games from a known bound. It was added after the first review and checked by the second (two
independent reviewers, review2/), whose corrections are included: REVIEW2_RESPONSE.md lists them. The third review
(two reviewers again, review3/) read the draft of the paper against this file and recomputed what had been added after
the second: T9', C12.5, the two remarks on scope and the remark after P11. Its corrections are included
(REVIEW3_RESPONSE.md). One statement that it found, C12.3', has since been checked by the author, Ryan Lee (December 2026). All three rounds of review
were done by AI models; no human specialist has read this file.

## 1. Rule states

A rule is a relation R between the notes of voice A and voice B, with 0/1 matrix M. Its rule state is
|R> = |R|^(-1/2) sum over (a, b) in R of |a>|b>, with amplitude matrix psi = M / sqrt|R|. The options of a note a are
O_a = {b : (a, b) in R}. E is the entanglement entropy of |R>; I is the mutual information of the two measured notes.
(This is the state that Garnerone, Giorda and Zanardi 2012 attach to the adjacency matrix of a network.)

**P1 (soundness).** A note-basis measurement returns a pair in R, each with probability 1/|R|. After voice A shows a,
voice B is in the uniform superposition of O_a.
*Proof.* The amplitudes are 1/sqrt|R| on R and 0 elsewhere. Row a of psi, normalised, is the state of B given a. ∎

**P2 (rank).** The Schmidt rank of |R> is rank(M). |R> is a product state iff R is a rectangle A' x B'.
*Proof.* Schmidt coefficients are the singular values of psi = M / sqrt|R|. A 0/1 matrix has rank 1 iff its non-zero
rows are equal, iff its support is a rectangle. ∎ (tests: `test_theory.py`)

**P3 (what the notes show).** I <= E, with equality iff any two notes a, a' have O_a = O_a' or O_a disjoint from O_a'.
Equivalently R is a union of complete blocks A_i x B_i in which the A_i are pairwise disjoint and the B_i are pairwise
disjoint (a "block rule").
*Proof.* Measuring A in the note basis leaves B in the ensemble {p(a), |phi_a>}, |phi_a> uniform on O_a, with average
state rho_B. By the Holevo bound, the information that any measurement of B gives about a is at most
S(rho_B) - sum_a p(a) S(phi_a) = S(rho_B) = E. Equality in the Holevo bound requires the ensemble states to commute; pure
states commute iff they are equal or orthogonal, and <phi_a|phi_a'> = |O_a ∩ O_a'| / sqrt(|O_a||O_a'|) is 0 iff the option
sets are disjoint. Conversely, for a block rule the note-basis measurement of B identifies the block, I = H(block), and
the Schmidt decomposition of |R> has one term per block with the same probabilities, so E = H(block). ∎
(checked on every 3 x 3 relation, 3000 random 4 x 5 relations and all 4095 interval rules of Z_12)
*Caution.* Disjoint as sets of pairs is not enough. The relation with rows (1, 1) and (1, 0) is the union of the
rectangles {a1} x {b1, b2} and {a2} x {b1}, which share no pair but share the column b1; it has I = 0.2516 and
E = 0.5500. (test: `test_block_rule_needs_disjoint_note_sets_on_both_sides`)

## 2. Interval rules and the Fourier transform

An interval rule is R_C = {(a, a + c) : a in Z_N, c in C} for a set C of allowed intervals. Write
C^(k) = sum over c in C of w^(-kc) (the discrete Fourier transform of C) and r(d) = #{(c, c') in C x C : c - c' = d}
(the interval function of C).

**P4 (the Fourier link).** The Schmidt probabilities of |R_C> are lambda_k = |C^(k)|^2 / (N|C|), k in Z_N. In the Fourier
basis the two voices give outcomes with k_A + k_B = 0. The reduced state of a voice has entries r(a - a') / (N|C|).
*Proof.* With F[k, a] = w^(-ka)/sqrt N on both registers, the amplitude of |k>|k'> in (F x F)|R_C> is
(N|C|)^(-1/2) (1/N) sum_a w^(-(k+k')a) sum_c w^(-k'c) = (N|C|)^(-1/2) C^(k') [k + k' = 0]. This is a Schmidt decomposition.
The reduced state is psi psi^dagger, whose (a, a') entry counts the b with b - a and b - a' both in C. ∎
This is the diagonalisation of a circulant matrix by the Fourier transform.
*Corollaries.* (i) lambda depends on C only through r, because |C^(k)|^2 is the Fourier transform of r: sets with the
same interval content (Z-related sets, transpositions, inversions) have the same entanglement spectrum. This is the
homometry of mathematical music theory (Lewin 1959; Quinn 2006; Mandereau et al. 2011) read as a statement about
states. (ii) For the complement C' of C, C'^(k) = -C^(k) for k != 0, so complementary hexachords have the same spectrum.
(iii) C + t = C if and only if C^(k) = 0 for every k with kt != 0 mod N: a period gives C^(k)(1 - w^(-kt)) = 0, and
conversely a transform supported on the k with kt = 0 mod N has an inverse transform that the shift t leaves unchanged.
One vanishing coefficient is not enough: {0, 1} in Z_12 has C^(6) = 0 but C^(1) != 0, and no period. (An earlier version
said that the converse fails; that was wrong, as the second review pointed out.) (iv) The Rényi-2 entropy is log(N|C|^2 / sum_d r(d)^2);
sum_d r(d)^2 is the additive energy of C. (E2; 4095 sets, largest error 2e-15;
test: `test_a_set_has_a_period_exactly_when_its_fourier_support_allows_it`)

**P5 (two bounds, each reached).** log(N/|C|) <= E(C) <= h(|C|/N) + (1 - |C|/N) log(N - 1), and I(C) = log(N/|C|).
The lower bound is reached iff C is a coset of a subgroup of Z_N. The upper bound is reached iff C is a cyclic
difference set (r(d) constant for d != 0).
*Proof.* I = H(b) - H(b|a) = log N - log|C|. lambda_0 = |C|/N, and lambda_k <= |C|/N because |C^(k)| <= |C|. An entropy is
at least -log of its largest probability, which gives the lower bound, with equality iff every non-zero lambda_k equals
|C|/N, i.e. |C^(k)| is 0 or |C| for every k. |C^(k)| = |C| iff w^(-kc) is the same for all c in C, iff k annihilates the
subgroup H generated by C - C; there are N/|H| such k. The probabilities sum to 1, so (N/|H|)(|C|/N) = 1 and |C| = |H|;
C lies in one coset of H, so it is that coset. The converse is a direct computation. For the upper bound, lambda_0 is
fixed, and the entropy of the other N - 1 probabilities, which sum to 1 - |C|/N, is largest when they are equal; they
are equal iff |C^(k)|^2 is constant for k != 0, iff its inverse transform r is constant off 0. ∎
(E2: 28 cosets and 25 trivial difference sets in Z_12, no exceptions; non-trivial difference sets in Z_7, Z_13, Z_19, Z_31)
*Scope.* "Reached" means by some C for a suitable size |C|, not at every size: in Z_12 the upper bound is reached
only at sizes 1, 11 and 12. The lower bound is the entropic uncertainty relation of Maassen and Uffink (1988) for the
note and Fourier bases applied to the indicator of C, whose equality cases are known to be the cosets; the
difference-set criterion in terms of character sums is Turyn's (1965).

**Relation to the Fourier entropy of music theory.** Amiot (2020) studies the entropy of the Fourier coefficients of a
pitch-class set. In the normalisation with squared magnitudes and without the zero frequency, the non-zero frequency j
has probability |C^(j)|^2 / (k (N - k)), k = |C|, with entropy H_m(C). Since lambda_0 = k/N and the other lambda_j are
these probabilities times (1 - k/N), for 0 < k < N

    E(C) = h(k/N) + (1 - k/N) H_m(C).

At a fixed size, E and H_m therefore rank sets identically, with the same ties and the same extremes; P5 can be read
as a statement about H_m. What the rule state adds is an operational reading of that number: it is the entanglement
between two voices bound by the rule, it bounds what their measured notes can show (P3), and it can be tested (P6).
(E2: the identity holds on all 4094 proper subsets of Z_12 to 3e-15; consonances: H_m = 2.796089, E = 2.398044)

## 3. The two-basis certificate

**P6.** Let X_A, X_B be the note-basis outcomes and K_A, K_B the Fourier-basis outcomes of two N-level registers. For every
separable state, W = H(X_A | X_B) + H(K_A | K_B) >= log N.
*Proof.* The note and Fourier bases are mutually unbiased, so the uncertainty relation with quantum memory (Berta et
al. 2010) gives H(X_A | B) + H(K_A | B) >= log N + H(A | B). For separable states H(A | B) >= 0. Measuring B cannot lower a
conditional entropy (data processing), so H(X_A | X_B) >= H(X_A | B) and H(K_A | K_B) >= H(K_A | B). ∎
The same two-measurement inequality is used as a steering criterion by Schneeloch et al. (2013).
The decohered control (voice A's note copied to spare qubits, which are then ignored) leaves the two registers in a
separable state with the same note statistics, so it can never give W < log N. For |R_C>, W = log|C| + 0.

**P6' (from a finite number of shots).** Fix in advance, for every outcome b of voice B, a set S_b of m outcomes of voice
A out of d, and let e be the probability that A falls outside S_B. Then

    H(A | B) <= f(e) = h(e) + (1 - e) log m + e log(d - m),

and f is non-decreasing on [0, 1 - m/d], where it reaches log d. Hence, if u is a one-sided 97.5% upper confidence
limit for e (Clopper and Pearson 1934, from the number of shots outside the sets), f(min(u, 1 - m/d)) is an upper bound
on H(A | B) with probability at least 97.5%. For a rule state take S_b = {b - c : c in C} (m = |C|) in the note basis
and S_k = {-k} (m = 1) in the Fourier basis; the sum of the two bounds is an upper bound on W with probability at least
95%, and W < log N is certified when that sum is below log N. Here 1 <= m < d; for m = d the bound is log d and says
nothing. If no shot is accepted (possible on the 12-tone registers, where outcomes outside the twelve encoded pitch
classes are discarded) the bound is log d and nothing is certified.
*Proof.* Let F indicate that A is outside S_B. H(A|B) <= H(A, F|B) = H(F|B) + H(A|F, B) <= h(e) + (1 - e) log m + e log(d - m),
because H(F|B) <= H(F) and A takes at most m values when F = 0 and at most d - m when F = 1. The derivative of f is
log[(1 - e)(d - m) / (e m)], which is non-negative iff e <= 1 - m/d, and f(1 - m/d) = log d. If e <= u then either
e <= 1 - m/d and f(e) <= f(min(u, 1 - m/d)), or u > 1 - m/d and the bound is log d, which no conditional entropy exceeds.
The two limits fail with probability at most 2.5% each. ∎
Without noise the bound is tight in both bases (log|C| and 0). With noise it is larger than the entropy, so it certifies
less often than the entropies would with unlimited data (E6 gives both crossings).
*Assumptions.* Independent, identically distributed shots in each setting; the sets fixed before the data are seen; the
two settings measure the same state; the circuits realise the two bases (the certificate trusts the measurements). On
the 12-tone registers (16 levels, 12 in use) the outcomes outside the code are discarded in both settings. The
statement then concerns the state after the filter "both registers in the code", and it holds for a device only if
that filter is the same operation in both settings. For ideal circuits it is: both measurements commute with the code
projector. For a noisy device it is an assumption, and without it the certificate can be fooled: a separable mixture of
note eigenstates and Fourier eigenstates, with a filter that keeps the matching part in each setting, gives W = 0.
*Why not estimate the entropies?* The first version of this package estimated H(A|B) from the table of counts with the
Miller-Madow correction and put a bootstrap interval around it. Cells that happen to be empty stay empty in every
resample, so the interval inherits the downward bias of the estimate (Paninski 2003). The independent review exhibited
a product state on which that procedure reported an interval entirely below log 12 (`review/`). P6' never estimates an
entropy from a sparse table. (tests: `test_statistics.py`, including a product state with W = log N exactly)

## 4. The diatonic stepwise game

Scale degrees are Z_7. The verticals are the pairs (l, u) with u - l in {0, 2, 4, 5} (octave, third, fifth, sixth by
size in scale steps): 28 of them, asked with equal probability. Each voice answers +1 (one step up) or -1 (one step
down), the lower voice knowing only l and the upper voice only u. By the rules (new vertical consonant; no parallel
perfect consonances; no similar motion into a perfect consonance) the move wins iff:
octave: the answers differ. Third: always. Fifth: lower up and upper down. Sixth: not (lower up and upper down).

**T7.** The classical value is 23/28. The entangled value is (35/2 + 7L)/28 = 5/8 + L/4 = 0.846350, where
L = |1/2 + (w - w^3)/4| = sqrt(1/8 + cos^4(pi/7)) = 0.885398 and w = exp(2 pi i/7).
It is reached with one maximally entangled qubit pair.
(The form under the root: |1/2 + (w - w^3)/4|^2 = 1/4 + (cos(2pi/7) - cos(6pi/7))/4 + (1 - cos(4pi/7))/8, and with
c = 2 cos(2pi/7), which satisfies c^3 + c^2 - 2c - 1 = 0, this is (c^2 + 4c + 6)/16 = ((c + 2)^2 + 2)/16, where
c + 2 = 4 cos^2(pi/7). So 16 L^2 is the largest root of y^3 - 19y^2 + 90y - 113, and the value is an algebraic number
of degree 6. Checked in exact arithmetic in the cubic field: E13 Part E,
`test_exact_form_of_the_diatonic_value`.)
*Proof.* Let a_l, b_u be the answers. The indicators of a win are (1 - a_l b_l)/2 for an octave, 1 for a third,
(1 + a_l)(1 - b_u)/4 for a fifth (u = l + 4) and 1 - (1 + a_l)(1 - b_u)/4 for a sixth (u = l + 5). Summing over the 28
verticals, the terms linear in a single answer cancel, because every degree is the bottom of one fifth and one sixth
and the top of one fifth and one sixth:

    wins = 35/2 + sum_l [ -(1/2) a_l b_l - (1/4) a_l b_(l+4) + (1/4) a_l b_(l+5) ] = 35/2 + sum_(l,u) M[l,u] a_l b_u,

with M circulant. For a quantum strategy, a_l and b_u become observables with eigenvalues in [-1, 1] on the two halves
of a shared state. The cancellation survives in expectation because the average answer of one voice does not depend
on the other voice's question (no signalling; it would fail for a table of conditional probabilities that signals), so
the expected number of wins is 35/2 + sum M[l,u] <A_l x B_u>. By Tsirelson's theorem the
correlations <A_l x B_u> are inner products x_l . y_u of real vectors of norm at most 1, and every family of unit
vectors in the plane is realised by a maximally entangled qubit pair with observables cos(t) Z + sin(t) X, for which
<O(t) x O(t')> = cos(t - t'). Writing X_j, Y_j for the vectors of j-th coordinates,
sum M[l,u] x_l . y_u = sum_j X_j^T M Y_j <= ||M|| sum_j |X_j||Y_j| <= ||M|| sqrt(sum_l |x_l|^2) sqrt(sum_u |y_u|^2) <= 7 ||M||.
The spectral norm of a circulant matrix is its largest eigenvalue magnitude: the eigenvalues are
m^(k) = -1/2 - w^(4k)/4 + w^(5k)/4, and |m^(k)| is largest at k = 2 and k = 5, where it equals L. The bound is reached by
x_l at angle t_l = 4 pi l/7 and y_u at angle 4 pi u/7 + phi with phi = -arg m^(2): then
sum M[l,u] cos(t_u + phi - t_l) = 7 Re(exp(i phi) m^(2)) = 7 L. So the largest expected number of wins is 35/2 + 7L = 23.698.
A written plan wins a whole number of verticals and cannot beat the quantum bound, so it wins at most 23; the plan
"lower voice: up, up, down, up, up, down, down on degrees 1 to 7; upper voice: the opposite" wins 23. Shared
randomness is a mixture of written plans and cannot do better. ∎
(E9 Part C: brute force over all 2^14 plans gives 23, with 14 optimal plans; the explicit strategy gives 0.8463495234;
the certified upper bound of P10 is 0.8463495235; the no-signalling value is 24.5/28)
The method is standard: a correlation Bell expression bounded by the largest singular value of its coefficient matrix
(Epping, Kampermann and Bruß 2013, Theorems 1 and 2; Tsirelson 1987). The closest earlier examples are the chained Bell
inequalities (Braunstein and Caves 1990, who give the inequality and a strategy but no upper bound; Wehner 2006 for the
bound) and the odd cycle game (Cleve et al. 2004); see section 8 for what is and is not read. What is specific to this work is the payoff, which is
derived from the counterpoint rules and not chosen.

*Remark.* Single verticals are not XOR conditions (the fifth and the sixth depend on each answer separately); only the
sum over the scale is a function of the correlations alone. The chromatic scale gives a circulant game too, but its
largest eigenvalue is at k = 0, a pattern that a written plan can follow, so its entangled and classical values
coincide (48/72).

*Repeated notes.* If each voice may also repeat its note (not both), the game has three answers per voice and the
argument above does not apply. Computed, not proved: the classical value is still 23/28, the strategy of T7 still
scores 0.8463495234, and an upper bound checked in exact arithmetic (P10, level 1) is 0.8463495582. So allowing
repeats changes the entangled value by less than 4e-8, if at all. (E13 Part D)

## 5. Long passages

**P8 (the two lines of a long passage).** Let E_L be the entanglement between the whole lower line and the whole upper
line in the uniform superposition of valid passages of length L (E3). On both rule graphs of E3, E_L grows at a linear
rate: c L - o(L) <= E_L <= L log K, with K the number of notes per voice and c > 0 computed below. c is a lower bound
on the asymptotic rate; the rate itself, and the increase from one length to the next, are not determined here.
*Proof.* Let V_t = (X_t, Y_t) be the vertical at step t of a uniformly random valid passage. P3 applied to whole lines
gives E_L >= I(X^L; Y^L). Expanding H(X^L) = sum_t H(X_t | X_<t) >= sum_t H(X_t | V_<t), likewise for Y, and
H(X^L, Y^L) = sum_t H(V_t | V_<t), gives I(X^L; Y^L) >= sum_t I(X_t; Y_t | V_<t). The uniform measure on passages is a
Markov chain whose transition probabilities depend on the number of steps left: from vertical i with m steps to go,
the next vertical is j with probability T[i,j] r_m[j] / r_(m+1)[i], r_m = T^m 1. Both graphs are primitive, so far from
both ends these converge to T[i,j] r[j] / (lam r[i]) and the law of V_(t-1) to l[i] r[i] / (l . r), with lam, r, l the
Perron eigenvalue and vectors of T. The limiting value of I(X_t; Y_t | V_(t-1)) is positive because some vertical has a
set of successors that is not a rectangle (from C4-E4 both D4-F4 and C4-G4 are allowed, C4-F4 is not). The upper bound
is the entropy of one voice. ∎
The limiting value is c = 1.2196 bits per step on the compact graph and 1.2269 on the wide one (E3;
test: `test_voice_cut_of_long_passages_grows_linearly`). The exact slope is not determined. The argument was supplied
by the independent review; the package had only the exact entropies up to L = 4, which cannot establish a growth law.

## 6. Beyond the generic game

**T9 (exact C major, analytically).** Judge intervals by their size in semitones. The game then has 27 verticals (B under
F is a diminished fifth and is not asked), and from C under E the move "lower voice down, upper voice up" lands on B
under F and no longer wins; nothing else changes. The classical value is 23/27 (enumeration of all 2^14 plans). The pair
and the measurements of T7, unchanged, win

    [ 35/2 + 7L - (1 - cos(16 pi/7 + phi))/4 - (1 - cos(8 pi/7 + phi))/4 ] / 27 = 23.258275 / 27 = 0.861418 > 23/27.

*Proof.* With a maximally entangled pair and observables at angles t_l and t_u, each voice's answer is unbiased and
<A_l x B_u> = cos(t_u - t_l) = cos(4 pi d/7 + phi) for u - l = d, so the answers (up, down) and (down, up) each have
probability (1 - cos(4 pi d/7 + phi))/4. The strategy of T7 expects 35/2 + 7L wins in the generic game. Removing B under F
(d = 4, won only by (up, down)) subtracts its whole winning probability, 0.424321; the lost move from C under E (d = 2,
(down, up)) subtracts 0.015191. ∎
So the advantage in exact C major has a proof by hand, and it does not need a partially entangled pair.
(E9 Part D; test: `test_the_strategy_of_the_generic_game_already_beats_every_plan_in_c_major`)

**T9' (exact C major pays for biased answers).** *Added after the second review; recomputed by both third reviewers,
whose corrections to its wording are included.* Write a_l, b_u = +1 for a step up and -1 for a step down. In exact
C major a pair of written plans wins

    17 + (1/4) sum_(l,u) N[l,u] a_l b_u + (a_C - a_B)/4 + (b_F - b_E)/4

verticals; for a strategy, 27 P(win) is the expectation of this expression (a_l b_u becomes the correlation on that
vertical, a_C the mean answer of the lower voice on C). Here N is four times the matrix of T7 (-2 on the diagonal, -1 a fifth up, +1 a sixth up) with the entry of B under
F removed and +1 added at C under E. The single-voice terms no longer cancel: the lower voice is paid for leaning
up on C and down on B, the upper voice for leaning up on F and down on E. These are the four notes of the two
semitones of the scale, around the diminished fifth B-F that is no longer a consonance. Consequently:
- (a) A strategy whose answers are all unbiased (each voice equally likely to go up or down on every note) wins at
  most 0.8651671, whatever its state and dimension (the certificate of the archived run gives 25955011/30000000).
- (b) One maximally entangled qubit pair with unbiased measurements wins 0.865167014 (angles in
  `results/e13_cmajor_unbiased_strategy.json`). A strategy with rational entries next to it scores 0.865167014011 in
  exact fractions, and a finer certificate for (a) gives 0.865167014383 (E14 Part D): the bound of (a) is attained to
  nine digits, as the third review found.
- (c) Every strategy in which the voices measure the two halves of a maximally entangled qubit pair wins at most
  0.8651671.
- (d) The best strategy known wins 0.8654815265 (P10), so it needs biased answers, and among two-qubit strategies it
  needs a pair that is not maximally entangled.
*Proof.* The expansion is the one of T7 with two verticals changed: B under F (a fifth, won by (up, down) only,
indicator (1 + a)(1 - b)/4) is removed, and from C under E the move (down, up) no longer wins, which subtracts
(1 - a)(1 + b)/4. (a) With unbiased answers the single-voice terms vanish in expectation, and the correlations are
inner products of vectors of norm at most 1 (Tsirelson). For any real y with Diag(y) - W positive definite, where
W = [[0, N/2], [N^T/2, 0]], sum N[l,u] x_l . y_u = <W, G> <= sum_i y_i G_ii <= sum_i y_i for the Gram matrix G of the
vectors. The y used is a rational vector proposed by a semidefinite solver and enlarged slightly; positive
definiteness is checked by exact elimination. (b) Evaluated from the Born rule. (c) A two-outcome measurement on a
qubit is a mixture of projective ones, and the score is linear in each voice's measurement, so projective
measurements suffice; a projective measurement on a qubit is trivial (a fixed answer) or has trace zero, and on a
maximally entangled pair a trace-zero observable gives an unbiased answer that is uncorrelated with every fixed
answer of the other voice. For each of the 2^14 choices of the notes whose answers are fixed (the choices are of
notes; the fixed answers themselves are then optimised), the fixed answers form a written plan on their notes
(enumerated exactly, with the single-voice terms) and the others a correlation problem (bounded as in (a)). The
largest bound with at least one fixed answer is 0.854418; with none it is (a). Shared randomness and local ancillas
change nothing (convexity; an ancilla turns a measurement into a two-outcome measurement of the qubit). (d) follows. ∎
(c) is a statement about the state that is measured when the questions arrive. It does not bound what voices can do
who start with one maximally entangled pair and may communicate before the game, as section 4 allows: one voice
measures with the operators diag(cos s, sin s) and diag(sin s, cos s), tells the outcome, and after the second
outcome both flip their qubit; either way they now hold cos s |00> + sin s |11>, the state of (d) (third review, Astra).
Where the 1.36 percentage points of exact C major come from: 0.96 with the strategy of T7 unchanged (T9), 0.37 more
from re-tuning the angles on the same maximally entangled pair, and the last 0.03 from biasing the answers. The best
strategy known collects 0.0007 from the single-voice terms, mostly on B in the lower voice (which goes down 52% of
the time) and F in the upper voice (up 52% of the time), and gives up 0.0004 of correlation for it. Those two notes
are not where it is most biased: its state is partly entangled, so every answer is biased, most on D (the lower voice
goes up 53.3% of the time, the upper voice down 53.3%), where no bias is paid for, and on C in the lower voice and E
in the upper it leans slightly the unpaid way (E14 Part D; the observation is the third review's). Not claimed:
that 0.8654815265 is the exact optimum (it is bracketed within 7e-8 here, and within 2e-11 by the third review's own
certificate), or anything about maximally entangled states of higher dimension, whose answers can be biased (the
third review searched local dimensions 3 to 8 and found nothing above the bound of (a); a search, not a bound).
That a single-party term makes a partially entangled state optimal is the known behaviour of tilted Bell
inequalities: Acin, Massar and Pironio 2012 add beta <A1> to a CHSH expression and show that its largest quantum value
is reached by cos t |00> + sin t |11> with sin 2t < 1 whenever beta > 0 (the passage with this statement was read in
the paper's own text; the paper was not read in full). Their expressions have two settings per party; the value
here, with seven settings and four single-voice terms, is not computed there.
(E13 Part C, E14 Part D; tests: `test_exact_c_major_pays_for_biased_answers`,
`test_unbiased_strategies_stop_short_in_exact_c_major`)

**P10 (upper bounds that do not rely on a solver).** Write a level of the NPA hierarchy for a game with V equally likely
questions in affine form with integer data: moment matrix G(v) = G_0 + sum_k v_k B_k, probabilities p(v) = P v + p_0, and
V x (success probability) = c . v + c_0, where v lists the real parts of the moments. For ANY symmetric positive
semidefinite S and ANY vector mu >= 0, every quantum strategy satisfies

    V x (success probability) <= c_0 + <S, G_0> + mu . p_0 + sum_k |r_k|,    r = c + (<S, B_k>)_k + P^T mu.

*Proof.* For the moments v of a quantum strategy, G(v) is positive semidefinite, p(v) >= 0 and |v_k| <= 1. Then
c . v + c_0 = c_0 + <S, G_0> + mu . p_0 + r . v - <S, G(v)> - mu . p(v), and the last two terms are non-positive. ∎
The code takes S and mu from the solver's dual solution, rounds them to multiples of 2^-44, adds a multiple of the
identity to S until exact fraction-free elimination shows every leading principal minor positive (Sylvester's
criterion), and evaluates the right-hand side in integer arithmetic (`rulegame.certified_upper_bound`). A poor dual
solution only weakens the bound. The routine refuses a game whose questions are not exactly equally likely or whose
payoffs are not exactly 0 or 1: an earlier version tested this with a tolerance, and for a game perturbed by 1e-7 it
returned a bound for the uniform objective that lay below what an explicit strategy scores on the perturbed game
(second review; `test_integer_routines_refuse_a_game_whose_weights_are_only_nearly_uniform`). The dual matrices are
not stored: a bound is recomputed and rechecked whenever the script runs, and another solver proposal gives another
valid fraction. Together with explicit strategies this pins three values for which we know no closed form:

| game | classical | achieved | certified upper bound |
|---|---|---|---|
| exact C major (pitch classes) | 23/27 = 0.851852 | 0.8654815265 | 0.8654815970 |
| lower voice C3-C4, upper voice C4-C5, no limit on their distance | 26/35 = 0.742857 | 0.7462241097 | 0.7462244389 |
| lower voice E3-E4, upper voice C4-C5, at most a twelfth apart | 24/31 = 0.774194 | 0.7923569489 | 0.7923570355 |

"No strategy exceeds" always means no quantum strategy: a behaviour without signalling can win 24/27 in the first
game and 25/31 in the third (exact upper bounds of this package; the third review, Astra, shows that they are
reached). Each achieved value is confirmed by a strategy with rational entries next to the stored one, scored in
exact fractions after an exact test that its operators are positive (`rulegame.exact_strategy_value`; E10, E14 Parts C
and D): 0.865481526437, 0.7462241097 and 0.7923569489 are exact lower bounds.
(E9 Parts D and E, E10 Part D; tests: `test_exactly_checked_upper_bounds_on_games_with_known_values` and the three
game tests. On the games with known values the bound is correct and tight: CHSH, the magic square, and the generic
game, where it exceeds the closed form by 1e-11. Both second reviewers bounded the same three games with relaxations
and exactness proofs of their own; their bounds are valid, tighter and consistent with these: 0.8654815438, 0.7462241259
and 0.7923569672 (Astra), 0.8654815281, 0.7462241105 and 0.7923569492 (Fable), in the order of the table; see review2/.
The third reviews tightened them again with certificates of their own: 0.86548152648 and 0.79235694897 (Fable) and
0.865481528046 and 0.792356949931 (Astra) for the first and the third game; see review3/. This package keeps its own
bounds and reports theirs as theirs.)

## 7. Statistics of a measured game score

**P11 (testing a game score against a bound).** Let a game have V equally likely questions, each run with the same
number of independent shots, n shots in all, and let K be the total number of wins. Fix a bound beta in (0, 1) and a
level alpha, and let c_up be the smallest count with P(Bin(n, beta) >= c_up) <= alpha. If c_up >= n beta + 1, then for
every way of playing whose success probability is at most beta, whatever the success probabilities of the individual
questions, P(K >= c_up) <= alpha. Likewise, with c_low the largest count with P(Bin(n, beta) <= c_low) <= alpha: if
c_low <= n beta - 1, then P(K <= c_low) <= alpha for every way of playing whose success probability is at least beta.
*Proof.* K is a sum of n independent trials with success probabilities q_1, ..., q_n whose mean is the success
probability of the game, at most beta. Raise the q_i, none above 1, until their mean is beta; every trial can be
coupled so that it still wins whenever it won before, so P(K >= c_up) does not decrease. For independent trials with
mean exactly beta, P(K <= c) >= P(Bin(n, beta) <= c) for every integer c with n beta <= c <= n (Hoeffding 1956,
Theorem 4, inequality (26); the same theorem's inequality (24) is the mirror statement for c <= n beta - 1). With
c = c_up - 1 this gives P(K >= c_up) <= P(Bin(n, beta) >= c_up) <= alpha. The second statement is the first with wins
and losses exchanged. ∎
The condition is needed. Two questions, one shot each, success probabilities 0.0251 and 0, beta = 0.01255,
alpha = 0.025: c_up = 1 < n beta + 1, and P(K >= 1) = 0.0251 > alpha. The earlier version of P11 claimed the one-sided
Clopper-Pearson limit of the pooled counts without any condition; both second reviewers found this counterexample,
and the claim was wrong as stated. For the games here the condition holds by a wide margin (4096 shots per question):

| game | n | n beta | c_up |
|---|---|---|---|
| CHSH | 16,384 | 12,288 | 12,397 |
| magic square | 36,864 | 32,768 | 32,887 |
| generic diatonic game | 114,688 | 94,208 | 94,463 |
| exact C major | 110,592 | 94,208 | 94,440 |

What the analysis does (`states.pooled_test_thresholds`, `hardware/analyze_run.py`): a claim "holds" when K >= c_up and
"fails" when K <= c_low, each at alpha = 2.5%, and only if the condition of that test is met; otherwise it is
"inconclusive". The interval it prints is the ordinary two-sided Clopper-Pearson interval, for information. A game
whose circuits were run with different numbers of shots gets no verdict: an earlier fallback to a bootstrap interval
would have said "holds" for a classical CHSH strategy with probability (3/4)^5 = 24% when the four circuits have 1, 1,
1 and 2 shots (second review).
Sharper results exist. Mattner and Tasto 2015 show that the one-sided Clopper-Pearson limit fails for unequal success
probabilities only after a single observed success, give the optimal replacement there, and prove that the two-sided
interval is valid at confidence levels of 1/2 and above (read through an automatic account of the full text, not line
by line). Bancal and Sekatski 2022 give one-sided limits for the average of unequal success probabilities that are the
strictest possible monotonic ones (abstract read). Hoeffding's paper was read in full. The use made of it here is
his own: his Section 5 says that the usual one-sided and two-sided binomial tests keep their significance level as
tests of the average success probability when the probability varies from trial to trial, "very roughly" for levels
below 1/2. The condition of P11 is what "very roughly" leaves out: between n beta - 1 and n beta his Theorem 4 gives
a different extremum (inequality (25)), and the two-shot example above lies there. The tests check the conclusion by
exact convolution, and a reader who wants a proof on the page can use the following.

*Remark (a threshold that cites no theorem).* Let the trials have success probabilities q_1, ..., q_n with mean at most
beta, and let h > 0. Then E exp(hK) = prod_i (1 + q_i (e^h - 1)) <= (1 + beta (e^h - 1))^n, by the inequality between
the geometric and the arithmetic mean. Markov's inequality gives P(K >= c) <= e^(-hc) (1 + beta (e^h - 1))^n, and for
n beta < c < n the best h, e^h = c (1 - beta) / ((n - c) beta), gives

    P(K >= c) <= exp(-n D(c/n || beta)),      D(a || b) = a ln(a/b) + (1 - a) ln((1 - a)/(1 - b)),

which also holds at c = n: there the left side is prod_i q_i <= beta^n, and beta^n is the right side. So let c_el be
the smallest integer c with n beta < c <= n and n D(c/n || beta) >= ln(1/alpha), and c_el = n + 1 if there is none
(the test then never fires). The count c_el is reached with probability at most alpha by every way of playing whose
success probability is at most beta: no condition, no equal success rates, and nothing beyond these lines (it is the
standard Chernoff argument). The restriction to counts above n beta is part of the definition, because the bound was
derived only there: for n = 100 and beta = 1/2 the inequality between the two numbers also holds at c = 0, where
P(K >= 0) = 1 (third review, Astra; the earlier text left the restriction out, the code had it). The price is a larger count, about 2.72 standard deviations above n beta at alpha = 2.5% where
the binomial test asks for 1.96:

| game | n beta | c_up (binomial test, rests on Hoeffding 1956) | c_el (this remark) |
|---|---|---|---|
| CHSH | 12,288 | 12,397 | 12,438 |
| magic square | 32,768 | 32,887 | 32,931 |
| generic diatonic game | 94,208 | 94,463 | 94,560 |
| exact C major | 94,208 | 94,440 | 94,529 |

In the two-shot example above c_el = 2, and two wins have probability zero. The analysis says for every game whether
its count also reaches c_el (`states.elementary_threshold`, column `above_elementary_threshold`;
tests: `test_a_threshold_that_needs_no_cited_theorem_and_no_condition`,
`test_threshold_of_the_remark_after_p11_at_its_boundary`). Given fractions, the function decides the condition as a
comparison of integers. Given floating-point numbers it keeps a margin of 1e-9 on the exponent, which is safe and can
cost one count when the condition holds with equality: for n = 1 and beta = alpha = 1/40 the smallest count is 1 and
the floating-point routine returns 2 (third review, Astra). The four thresholds of the table are the same either way.
(tests: `test_pooled_test_keeps_its_level_when_circuits_have_different_success_rates`,
`test_the_condition_of_the_pooled_test_is_needed_and_is_checked`, `test_thresholds_of_the_games_at_4096_shots_per_circuit`,
`test_circuits_with_unequal_shot_counts_get_no_verdict`)
The limit accounts for shot noise only. It says nothing about drift between circuits, and a game score from two qubits
on one chip is not a Bell test (README, "Assumptions and limits").

## 8. Every cyclic consonance system

*Added after the first review; checked and corrected in the second.* T7 is one member of a family, and the family can be
solved at once.

**The family.** A scale of n >= 3 degrees in a circle, Z_n. A non-empty set C of interval classes is called consonant
and a subset P of C perfect; the other members of C are imperfect. The referee draws a degree l and an interval d in C
uniformly (n|C| verticals), tells the lower voice l and the upper voice u = l + d. The voices answer a, b in {+1, -1}
(one degree up or down). With d' = d + b - a the interval after the move, the move wins iff

- R1: d' is in C (the new vertical is consonant);
- R2: if d is in P then d' != d (a perfect consonance is not repeated);
- R3: if d' is in P then a != b (a perfect consonance is not entered by similar motion).

For d in C put s_d = 1 if d is imperfect and 0 if perfect; i_d = 1 if d - 2 is in C, else 0; o_d = 1 if d + 2 is in C,
else 0. Put kappa_d = s_d/2 - (i_d + o_d)/4 for d in C and kappa_d = 0 otherwise (the *interval profile* of the rules),
and kappa^(k) = sum_d kappa_d w^(kd) with w = exp(2 pi i/n).

**L12 (who wins).** The move wins iff a = b and s_d = 1, or (a, b) = (+1, -1) and i_d = 1, or (a, b) = (-1, +1) and
o_d = 1.
*Proof.* If a = b then d' = d, which is in C, and R2 and R3 both say that d is not perfect. If (a, b) = (+1, -1) then
d' = d - 2, which differs from d because n >= 3, so R2 holds, R3 does not apply, and R1 says i_d = 1. Likewise for
(-1, +1) with d + 2. ∎
In this family R3 never forbids a move that R2 allows: two voices that move one degree the same way keep their
interval class, so similar motion into a perfect consonance is always a repeated perfect consonance. The same holds
for stepwise motion in C major on actual pitches, where a generic fifth is perfect or the one diminished fifth, which
is never asked. It does not hold in general. In C melodic minor with intervals judged by semitones, E flat under B (a
minor sixth) moving down a step to D under A (a perfect fifth) is similar motion into a perfect consonance that
repeats nothing (second review); and once the voices may leap, R3 forbids many moves that R2 allows. So the family
has two independent restrictions, R1 and R2; R3 is kept because the games of E9 to E11 need it. Counted in E14 Part A:
dropping R3 changes no winning move in any of the 9,822 systems on 3 to 8 degrees, in exact C major, or in any of the
630 ranged stepwise games of E10; among the stepwise games on other collections it forbids 2 moves that R1 and R2
allow in melodic minor, 1 in harmonic minor, 1 in harmonic major, 2 in the pentatonic and 8 in the octatonic
collection (third review, Fable).
So the win indicator is s_d (1 + ab)/2 + i_d (1 + a)(1 - b)/4 + o_d (1 - a)(1 + b)/4
= [s_d/2 + (i_d + o_d)/4] + kappa_d ab + (i_d - o_d)(a - b)/4.

**T12.** For every behaviour without signalling, in particular every classical and every entangled strategy,

    P(win) = c0 + (1/(n|C|)) sum_{l in Z_n} sum_{d in C} kappa_d E(l, l + d),      c0 = (1/|C|) sum_{d in C} [s_d/2 + (i_d + o_d)/4],

where E(l, u) is the expectation of ab on the vertical (l, u). No term depends on one voice alone. Consequently

- (a) the classical value is c0 + (1/(n|C|)) max over a in {+1,-1}^n of sum_u |sum_l kappa_(u-l) a_l|;
- (b) the entangled value is c0 + (1/|C|) max_k |kappa^(k)|. It is reached with one maximally entangled qubit pair:
  for any k at which |kappa^(k)| is largest, the voice on degree j measures cos(t) Z + sin(t) X (outcome +1 = up) at
  t = 2 pi k j/n (lower voice) and t = 2 pi k j/n - arg kappa^(k) (upper voice).
  If kappa is identically zero (for example n = 3, C = P = {0}, where no move wins, or P empty and C everything, where
  every move wins) the score does not depend on the strategy; the argument of zero is undefined and any angles do.

*Proof.* Without signalling the mean of a depends on l alone, m_l, and the mean of b on u alone, m'_u. For fixed d,
u = l + d runs through Z_n as l does, so the single-voice terms add up to
(1/(4n|C|)) [sum_{d in C} (i_d - o_d)] [sum_l m_l - sum_u m'_u]. The first bracket is zero: sum_{d in C} i_d counts the
pairs (d, d') in C x C with d' = d - 2 and sum_{d in C} o_d counts the pairs with d' = d + 2, and swapping the two
entries of a pair maps one set onto the other.
(a) Mixtures of written plans do no better than the best plan, and for a given plan a of the lower voice the best
reply is b_u = sign(sum_l kappa_(u-l) a_l).
(b) Upper bound. Let the state be |psi> and the voices' observables A_l, B_u, with -1 <= A_l, B_u <= 1. The vectors
x_l = (A_l x 1)|psi> and y_u = (1 x B_u)|psi>, written out in real and imaginary parts, are real vectors of length at
most 1 with x_l . y_u = E(l, u). Let K be the n x n matrix K_(lu) = kappa_(u-l), and for each coordinate c let x^c in
R^n collect the c-th coordinates of x_0 .. x_(n-1), likewise y^c. Then
sum_(l,u) K_(lu) x_l . y_u = sum_c (x^c)^T K y^c <= ||K|| sum_c |x^c| |y^c| <= ||K|| sqrt(sum_c |x^c|^2) sqrt(sum_c |y^c|^2) <= n ||K||.
K is circulant, hence normal with eigenvalues kappa^(k) (k in Z_n), so ||K|| = max_k |kappa^(k)|.
Lower bound. On (|00> + |11>)/sqrt 2, the product of cos(t) Z + sin(t) X on one qubit and cos(t') Z + sin(t') X on the
other has expectation cos(t' - t). With the angles above E(l, l + d) = cos(2 pi k d/n - arg kappa^(k)), so
sum_d kappa_d E(l, l + d) = Re[exp(-i arg kappa^(k)) kappa^(k)] = |kappa^(k)| for every l. ∎
(experiment: E12 Part A, every system on 3 to 6 degrees and 200 random ones on 7 to 10, each game rebuilt from R1 to R3;
exactly checked upper bounds of P10 on 30 of them. tests: `tests/test_cyclic.py`)

What is known and what is specific. T12(b) is a corollary of a known bound. Epping, Kampermann and Bruss 2013 prove
that a correlation expression with real coefficient matrix g and M1, M2 settings is at most sqrt(M1 M2) times the
largest singular value of g (their Theorem 1, from Tsirelson's vectors), give a necessary and sufficient condition for
the bound to be reached (Theorem 2) and a sufficient one (Corollary 1): the rows of the singular vectors that belong
to the largest singular value all have the same length. A real circulant matrix meets it through its sine and cosine
singular vectors, and the same authors remark in 2014 (Example 4) that the condition holds for many circulant and
skew-circulant matrices. The upper-bound half of the proof above is their Theorem 1 written out. Cyclic settings with
planar optima are familiar from the chained Bell inequalities (Braunstein and Caves 1990 give the inequality and an
equally spaced strategy; Wehner 2006 proves that 2n cos(pi/2n) is the largest quantum value; it is Example 8 of Epping
et al. 2013) and from the odd cycle game (Cleve, Hoyer, Toner and Watrous 2004). Reading: Epping et al. 2013 in full and
the cited parts of the 2014 paper, in their own text; Wehner by its abstract; of Cleve et al. the section on the odd
cycle game and Corollary 9, in their own text; Braunstein and Caves through the second review's reading. The game itself is not an XOR game: after a fifth
or a sixth it matters *which* voice goes up. But its expected score is, by the cancellation, an affine function of an
XOR game's bias (question weights proportional to |kappa_d|, targets given by the sign of kappa_d), and that is all the
bound needs. What is specific here: the reduction from the rules (L12 and the cancellation, for every C and P), the
sign condition C12.1 (iii), the 'only if' of C12.2 with its parity criteria, and the count of all systems.
T7 is the case n = 7, C = {0, 2, 4, 5}, P = {0, 4}: kappa = (-1/2, 0, 0, 0, -1/4, 1/4, 0), c0 = 5/8,
|kappa^(k)| = 0.5000, 0.3570, 0.8854, 0.5255 for k = 0, 1, 2, 3 (and the same for 7 - k), and |kappa^(2)| = L.

*Scope.* T12(b), C12.1 (i) and (ii), C12.2 and C12.3 below use nothing about kappa except that it is real: they hold
for every real profile on Z_n, that is, for every correlation expression whose coefficient matrix is a real
circulant (pointed out by the second review, Fable, for C12.2 (i)). They are then statements about the largest value
of the correlation sum, sum_(l,u) K_(lu) x_l . y_u = n max_k |kappa^(k)|; an arbitrary real profile needs a scale and
an offset before that sum is a probability. Only C12.1 (iii) uses the rules. For instance, a
correlation game on an odd number n of settings whose weights and targets depend only on the difference of the two
questions has a quantum advantage exactly when the largest Fourier coefficient of its signed weights is not the
constant one. (E13 Part B: 2553 random real profiles on 3 to 12 points against brute force, no statement
contradicted; test: `test_the_criteria_hold_for_arbitrary_real_profiles`)

*Other referees.* *Added after the second review; recomputed by both third reviewers.* Let the referee draw the lower degree
uniformly and the interval class d with probability pi_d. The expansion before T12 gives, for every behaviour
without signalling,

    P(win) = c0(pi) + (1/n) sum_l sum_d pi_d kappa_d E(l, l + d) + (B/4)(m - m'),      B = sum_d pi_d (i_d - o_d),

with c0(pi) = sum_d pi_d [s_d/2 + (i_d + o_d)/4], m the lower voice's mean answer averaged over the degrees and m' the
upper voice's. If B = 0 (a *balanced* referee) the game is again a correlation game, and everything in this section
holds with the profile pi_d kappa_d: the entangled value is c0(pi) + max_k |sum_d pi_d kappa_d w^(kd)|. Equal
probabilities are balanced for every system: that is the cancellation in T12. For the counterpoint system
B = pi_fifth - pi_sixth, so the closed form survives any change of the question probabilities that keeps fifths and
sixths equally likely, however often octaves and thirds are asked. If B is not zero the game pays one voice for
leaning up and the other for leaning down, and it is no longer a correlation game; T9' shows the same effect in exact
C major, where one fifth is missing. (E13 Part B: four balanced referees, closed form against a semidefinite
program; test: `test_a_balanced_referee_keeps_the_closed_form`)
An unbalanced referee can remove the advantage altogether. Let octave, third, fifth and sixth be asked with
probabilities 1/4, 1/4, 7/20 and 3/20. Then B = 1/5 and c0 = 23/40, a written plan wins 17/20 (enumeration), and no
quantum strategy wins more: with G the Gram matrix of |psi> and the fourteen vectors A_l|psi>, B_u|psi>,
560 (P(win) - c0) = <W, G> for a symmetric matrix W (entries -5, -7/2 and 3/2 between a lower note and the upper note
an octave, a fifth and a sixth above it, +2 between |psi> and each lower note, -2 between |psi> and each upper note),
and Diag(y) - W is positive semidefinite for y = (28, 9, ..., 9), so <W, G> <= sum y = 154 = 560 (17/20 - 23/40).
The closed form of the balanced case, wrongly applied, would give 0.7946. The example and the bound are the third
review's (Fable); the check here is exact (`rulegame.unit_gram_bound_holds`, E14 Part E;
test: `test_a_referee_who_asks_fifths_more_often_than_sixths_leaves_no_advantage`).
The lower degree has to stay uniform. For question probabilities p_(lu) that depend on the pair of notes the
single-voice coefficient of the lower note l is sum_u p_(lu) (i_(u-l) - o_(u-l))/4, and that of the upper note u is
minus the corresponding column sum; equal totals of fifths and sixths do not make these vanish (third review, Astra).

Call D the set of *dominant frequencies*, the k at which |kappa^(k)| is largest (k is in D iff n - k is).

**C12.1 (when a written plan does as well).**
- (i) If 0 is in D there is no advantage: all voices move the same way (kappa^(0) > 0) or the two voices move opposite
  ways (kappa^(0) < 0). *Proof.* a = (1, .., 1), b = sign(kappa^(0)) a gives sum_(l,u) K_(lu) a_l b_u = n |kappa^(0)|. ∎
- (ii) If n is even and n/2 is in D there is no advantage. *Proof.* a_l = (-1)^l and b_u = +-(-1)^u give
  sum_(l,d) kappa_d (-1)^d = n kappa^(n/2) up to sign, and kappa^(n/2) is real. ∎
  (i) and (ii) are known in other words: Ramanathan, Kay, Murta and Horodecki 2014 observe that an anti-circulant
  game matrix has the all-ones vector, and for even size the alternating vector, as eigenvectors, and that an XOR
  game has no quantum advantage when one of them belongs to the eigenvalue of largest modulus. Reading one voice's
  degrees backwards turns a circulant matrix into an anti-circulant one.
- (iii) kappa_d <= 0 for perfect d and kappa_d >= 0 for imperfect d, and if all kappa_d have one sign then 0 is in D
  (|kappa^(k)| <= sum_d |kappa_d| = |kappa^(0)|). So an advantage needs a perfect consonance with kappa_d < 0, one that
  contrary motion can leave for a consonance, *and* an imperfect consonance with kappa_d > 0, one from which at most
  one of the two contrary motions reaches a consonance. There is none when P is empty (no ban on parallels: everyone
  moves up and always wins) and none when P = C.

**C12.2 (exact criterion).** Suppose kappa is not identically zero. The classical and entangled values agree iff some
b in {+1,-1}^n has a Fourier transform that vanishes outside D and K b/||K|| is again in {+1,-1}^n. Hence
- (i) n odd: there is an advantage iff 0 is not in D;
- (ii) n = 2 mod 4: there is an advantage iff neither 0 nor n/2 is in D;
- (iii) n = 4 mod 8: there is an advantage if D contains none of 0, n/4, n/2, 3n/4;
- (iv) n divisible by 4 and D = {n/4, 3n/4}: there is an advantage iff kappa^(n/4) is neither real nor purely imaginary.
(i) to (iv) are shortcuts. They leave open some systems with n even (ties that involve n/4, and n divisible by 8:
1488 systems on 8 degrees and 1368 on 12, E12 Part B); the general criterion decides those too. The sizes
|kappa^(k)| alone cannot decide in general: on 36 and on 48 degrees there are pairs of systems with the same size of
every Fourier coefficient, only n/4 and 3n/4 dominant, of which one has kappa^(n/4) = 10/4 (no advantage) and the
other (6 - 8i)/4 (an advantage). The construction is the second review's (Astra); E12 Part E rebuilds it and
`test_two_systems_with_the_same_fourier_sizes_and_different_answers` checks it.
*Proof.* For a, b in {+1,-1}^n, a^T K b <= |a| |K b| <= n ||K||, with equality iff |K b| = ||K|| |b| and a = K b/||K||.
For a normal matrix |K b| = ||K|| |b| iff b lies in the span of the eigenvectors whose eigenvalue has modulus ||K||,
here the Fourier modes with k in D. (i) A sum of an odd number of signs is odd, so b^(0) != 0 and 0 must be in D; the
converse is C12.1(i). (ii) b^(0) = S_0 + S_1 and b^(n/2) = S_0 - S_1 with S_0, S_1 the sums of b over the even and the
odd positions, n/2 signs each, an odd number: neither sum is zero, so b^(0) and b^(n/2) do not both vanish; the
converse is C12.1. (iii) The coefficients of b at 0, n/4, n/2, 3n/4 are the Fourier transform on Z_4 of the four sums
of b over the positions congruent to r mod 4, each a sum of n/4 signs, an odd number, hence non-zero. ∎
(iv) A vector of signs in the span of the modes n/4 and 3n/4 has the form (p, q, -p, -q, ...) with p, q = +-1, that
is b_u = Re(z i^u) with z = p - iq. Then (K b)_l = Re(z kappa^(n/4) i^l), the same form with z turned by
arg kappa^(n/4) and stretched by ||K||. Its entries all have modulus ||K|| iff that turn maps the square with corners
+-1 +- i to itself, that is iff the argument is a multiple of 90 degrees. ∎
(experiment: E12 Parts B and E, all 797,138 systems on 3 to 12 degrees with exact classical values: no statement
contradicted. (iii) is empty for n = 4 and covers 213,972 systems for n = 12. (iv) covers 976 systems on 8 degrees and
53,904 on 12; the 11,516 with kappa^(n/4) on an axis have no advantage and the other 43,364 all have one. tests:
`test_criteria_on_all_systems_of_twelve_degrees_including_the_case_n_equal_4_mod_8`,
`test_quarter_frequency_criterion_on_eight_degrees_against_all_pairs_of_plans`)
The general criterion has a direct antecedent. Ramanathan, Kay, Murta and Horodecki 2014 give a necessary and
sufficient condition for an XOR game to have no quantum advantage (their Theorem 1) and, as Corollary 2, the
sufficient condition that the singular vectors of the largest singular value have entries +1 and -1 only; they show
by an example that this is not necessary in general (read here in full, in the paper's own text). The 'if' direction
of C12.2 is their Corollary 2. What this family adds is the 'only if': the spectral bound is always attained (T12),
so a written plan can match it only through singular vectors of signs; and the parity arguments (i) to (iv), which
decide from n and D whether such vectors exist.

**C12.3 (the optimal correlations are forced).** Suppose D = {k, n - k} and 2k takes at least three values on the
circle, n/gcd(n, 2k) >= 3. Then there is an advantage, and every optimal entangled strategy, in any dimension, has
E(l, u) = cos(2 pi k (u - l)/n - arg kappa^(k)) for all n^2 pairs of degrees, asked or not. If its state is a pure
state of two qubits, that state is maximally entangled.
*Proof.* Equality in the chain of T12(b) needs, for every coordinate c: y^c in the span of the modes k and n - k, that
is y^c_u = alpha_c cos(t_u) + beta_c sin(t_u) with t_u = 2 pi k u/n; x^c = K y^c/||K||; and all vectors of length 1.
So y_u = cos(t_u) alpha + sin(t_u) beta, and |y_u|^2 = (|alpha|^2 + |beta|^2)/2 + (|alpha|^2 - |beta|^2)/2 cos(2 t_u)
+ (alpha . beta) sin(2 t_u) = 1 at three or more distinct angles 2 t_u, which forces |alpha| = |beta| = 1 and
alpha . beta = 0 (the functions 1, cos, sin are linearly independent on any three distinct points of the circle).
Then x_l = K y/||K|| = cos(t_l + g) alpha + sin(t_l + g) beta with g = arg kappa^(k), and x_l . y_u = cos(t_u - t_l - g).
The y_u lie on at least three different lines. A vector of signs in the span of the two modes would be the same
situation in one dimension (alpha and beta numbers of modulus 1 with product 0), which is impossible; so there is none,
and there is an advantage by C12.2. Two qubits: in its Schmidt basis the state is cos(s)|00> + sin(s)|11> with 0 < s <= pi/4 (a
product state wins no more than a written plan). Every y_u is a real combination of the x_l, so
(1 x B_u)|psi> = (H x 1)|psi> for a Hermitian H, which for this state means H = L B_u^T L^(-1) with L = diag(cos s, sin s).
Because |y_u| = 1 and both Schmidt coefficients are positive, B_u^2 = 1 (the reduced state has full rank and
1 - B_u^2 >= 0 has expectation zero), so B_u is +1, -1 or a reflection of trace zero.
For B_u^T = [[p, q], [q*, -p]] that matrix is [[p, q cot s], [q* tan s, -p]], Hermitian iff q = 0 or s = pi/4. If
s != pi/4 every B_u is +-1 or +-Z, and the y_u lie on at most two lines, a contradiction. ∎
(experiment: E12. Part B: 353,625 systems on 3 to 12 degrees meet the hypothesis and every one has an advantage.
Part D, an illustration that does not use this proof: over all Gram matrices of 14 unit vectors whose game value is
within s of the optimum, a semidefinite program found no correlation further than about 14.2 sqrt(s) from the forced
value, for s from 1e-3 to 1e-7; some solves at the two smallest s failed, and a failed solve can only hide part of a
range. Both second reviewers found the same numbers with their own programs. tests:
`test_forced_correlations_of_the_diatonic_optimum`,
`test_correlations_of_near_optimal_gram_matrices_close_in_on_the_forced_values`)
Uniqueness alone does not give a rate; the square-root behaviour is what the numbers show, not a consequence of the
proof. It also shows how weak the statement is away from the optimum: a win probability within 0.001 of it still
allows a correlation to be off by 0.45, while the whole gain over written plans is 0.025. That largest deviation is on
a pair of notes a seventh apart, which the referee never asks; among the intervals that are asked the largest is 0.35,
on a fifth (E14 Part F; third review, where an explicit two-qubit strategy with these deviations is given).
What is forced is the table of correlations, and only at the exact optimum. The directions themselves are fixed up
to a common rotation or reflection of their plane.
Not claimed: that a high score certifies the state of a real device (that needs a robust version and the usual
loophole-free conditions), or anything about states of higher dimension.
Earlier work of this kind. That an extremal correlation table fixes the strategy is Tsirelson's; for XOR games the
optimal and nearly optimal strategies are characterised in general (Slofstra 2011, Ostrev 2015; rigidity with
robustness, Miller and Shi 2013), and for the chained Bell inequalities, the nearest relatives of this game, the
state and measurements of the maximal violation are known to be unique in any dimension (Supic, Augusiak, Salavrakos
and Acin 2016, a self-test proved by a sum-of-squares decomposition). C12.3 claims less, for a different family: the
table of correlations in any dimension, the state only for pure two-qubit states, and no robustness. These papers
were named by the second review; here the introduction of Supic et al. and the abstracts of the others were read.
Ostrev's general characterisation is the preprint arXiv:1506.00607, "The structure of optimal and nearly-optimal
quantum strategies for non-local XOR games"; the journal article that grew out of it (Quantum Inf. Comput. 16, 1191,
2016) treats the CHSH(n) games and has another title, which the draft's first reference list mixed up (third
review, Astra).

**C12.3' (the quarter frequency).** *Found by the third review (Fable). The proof below was written out and checked
here, and has since been checked by the author, Ryan Lee (December 2026).* Suppose 4 divides n, D = {n/4, 3n/4}, and there is an advantage, that is (C12.2 (iv))
kappa^(n/4) is neither real nor purely imaginary. Then the conclusions of C12.3 hold with k = n/4: every optimal
entangled strategy has E(l, u) = cos(pi (u - l)/2 - arg kappa^(n/4)) for all pairs of degrees, and a pure two-qubit
state that reaches the optimum is maximally entangled. Together with C12.3: whenever D is a single pair {k, n - k}
and there is an advantage, the optimal correlations are forced.
*Proof.* As in C12.3, y_u = cos(t_u) alpha + sin(t_u) beta with t_u = pi u/2, so the y_u are alpha, beta, -alpha,
-beta in turn, and their unit length gives only |alpha| = |beta| = 1. But the x_l have unit length too, and
x_l = K y/||K|| = cos(t_l + g) alpha + sin(t_l + g) beta with g = arg kappa^(n/4), so
|x_l|^2 = 1 + sin(2 t_l + 2g) (alpha . beta) = 1 +- sin(2g) (alpha . beta). Hence sin(2g) (alpha . beta) = 0, and
sin(2g) != 0 exactly when kappa^(n/4) is off both axes. Then alpha . beta = 0 and x_l . y_u = cos(t_u - t_l - g).
Two qubits: as in C12.3, if the state cos(s)|00> + sin(s)|11> is not maximally entangled every B_u is +-1 or +-Z, so
every y_u is +-|psi> or +-(1 x Z)|psi>. Two of the y_u are orthogonal, but <psi|(1 x Z)|psi> = cos(2s) != 0. ∎
If kappa^(n/4) is on an axis the correlations are not forced (alpha . beta is free), and there is no advantage.
"D is one pair" cannot be dropped: the third review gives a real profile on 7 points with two dominant pairs, an
advantage, and correlations that range over 1.86.
(E14 Part F: 656 systems on 8 degrees and 42,708 on 12 meet the hypothesis, which with the 353,625 of C12.3 makes
396,989 systems with forced correlations; among them the system with the largest gain of the census, whose optimum
is the CHSH strategy. For that system a semidefinite program finds every correlation within 4e-5 of the forced
value at the optimum; for an on-axis system a correlation can be off by 1.)

**C12.4 (the diatonic system: the circle of fifths).** For n = 7, C = {0, 2, 4, 5}, P = {0, 4}, D = {2, 5} and C12.3
applies. Going up a fifth (four degrees) turns the measurement direction by 2 pi * 2 * 4/7 = 2 pi/7 (mod 2 pi). So the
seven directions of a voice, in order round the circle, are the degrees in the order C G D A E B F, equally spaced by
360/7 = 51.4 degrees: the circle of fifths of the scale (six perfect fifths and the diminished fifth from B to F;
frequency 5 gives the same circle run the other way). The upper voice uses the same circle turned by -arg kappa^(2) = 174.36
degrees. Equivalently the forced correlation between a lower note and an upper note m fifths above it is
cos(2 pi m/7 + 174.36 degrees): the optimum is the lowest non-constant harmonic on the circle of fifths.
Computed, not proved in general (E12 Part D): the game has 14 optimal pairs of written plans, and each is the entangled
strategy cut by one direction, a_l = sign cos(t_l - t0) and b_u = sign cos(t'_u - t0). Each sends three or four
neighbours on the circle of fifths up and the remaining degrees down, and the upper voice does the opposite of the
lower voice on every degree.
Not every cut is optimal: turning the cutting direction through a full circle gives 28 different pairs of plans, of
which 14 win 23 verticals and 14 win 22 (E12 Part D).
How much of this is specific. On seven degrees every non-constant frequency orders the degrees round a circle: frequency
1 by scale steps, 2 by fifths, 3 by thirds. So every seven-degree system with an advantage has its optimum on one of
three circles: of the 1274, 329 on the circle of steps, 434 on the circle of fifths and 511 on the circle of thirds.
That an optimum lies on a circle is therefore arithmetic. What the counterpoint rules contribute is which circle and
which correlations: read round the circle of fifths, their profile is -1/2 at the octave, -1/4 one place on (the
fifth), +1/4 three places on (the sixth) and zero elsewhere, so the two perfect consonances are neighbours and the
sixth lies nearly opposite them; that is close to one cosine wave round the circle, which is frequency 2. Allowing
parallel fifths moves the optimum to the circle of steps, allowing parallel octaves to the circle of thirds (E12
Part C). The statement is about the generic game. In exact C major the same directions still win more than any
written plan (T9) but are no longer optimal.

**C12.5 (the odd cycle game inside the counterpoint game).** *Added after the second review; recomputed by both third
reviewers, whose corrections to its wording are included.*
In the odd cycle game on n vertices (Cleve, Hoyer, Toner and Watrous 2004; n odd) the referee names to each of two
players a vertex of a cycle: the same vertex, or a vertex and its neighbour on one side, each of these 2n ordered
pairs with the same probability; the players answer one bit each and must agree in the first case and differ in the
second. (A referee who also asked the neighbour on the other side would be another referee.) Its classical value is 1 - 1/(2n) and its entangled value cos^2(pi/4n) (their
Section 3.2 and Corollary 9, read here in the paper's own text; there the questions are uniform over the pairs (s, s)
and (s, s + 1), and the game is called a variation on the chained inequalities of Braunstein and Caves). On the
seven diatonic degrees, call the lower voice's degree l a vertex and the upper voice's degree u the vertex u - 5, so
that a sixth is 'the same vertex' and a fifth 'two neighbours' (the pairs (s, s - 1): the mirror image of their
definition, the same game after reading the cycle backwards), and let omega be the probability that the two
voices' answers win the odd cycle game on seven vertices. Then, for every behaviour without signalling:
- with parallel octaves allowed, that is, with the octave counted as an imperfect consonance (C = {0, 2, 4, 5},
  P = {4}; merely deleting R2 for octaves while R3 still treats them as perfect would change nothing in this game):
  P(win) = 5/8 + omega/4. The expected score is an affine function of the odd cycle score, a constant and a factor:
  classical value 5/8 + (13/14)/4 = 6/7, entangled value 5/8 + cos^2(pi/28)/4 = 0.871866. This is an identity between
  expected scores on the same behaviour, not between the games: question by question a sixth is won by three of the
  four moves and a fifth by one, not by "answer alike" and "answer differently";
- with the counterpoint rules (P = {0, 4}): P(win) = 1/2 + omega/4 - e/8, where e is the average over the seven
  degrees of the correlation of the two answers on an octave.
*Proof.* For P = {4} the profile is kappa = (delta_5 - delta_4)/4 and c0 = 3/4, and
omega = 1/2 + (1/28) sum_l [E(l, l + 5) - E(l, l + 4)]. The counterpoint rules add kappa_0 = -1/2 and lower c0 to 5/8. ∎
So the score is that of the odd cycle game plus a term for the ban on parallel octaves, and the two pull against
each other. On the cycle an octave joins vertices two apart, a pair that the odd cycle referee never asks; an
alternating colouring, which is what that game rewards locally, would colour them alike, and the ban wants them
different. A written plan cannot have both: the 14 optimal plans answer oppositely on every octave (e = -1) and win
the odd cycle game on only 11 of its 14 questions. The entangled optimum has e = -0.9952 and omega = 0.8878, where the
odd cycle game alone allows 13/14 = 0.9286 with a plan and 0.9875 with entanglement (E14 Part G). In the Fourier picture the octave term is the
constant -1/2 and the odd cycle term has size sin(pi k/7)/2 at frequency k, largest at k = 3; the angle between the
two is 9 pi/14 at k = 3 (they partly cancel: size 0.5255) and pi/14 at k = 2 (they add: 0.8854). The ban on parallel
octaves is therefore what moves the optimum from the odd cycle game's own circle, the circle of thirds, to the
circle of fifths, and it raises the gain over written plans from 1.47 to 2.49 percentage points.
(E13 Part A: both identities checked on all 2^14 pairs of written plans. Both sides are affine in the behaviour, and
written plans span the behaviours without signalling affinely (not convexly), so the identities hold for all of
those; tests: `test_parallel_octaves_allowed_is_the_odd_cycle_game`,
`test_the_counterpoint_game_is_the_odd_cycle_game_plus_an_octave_term`)

**Counts (E12 Parts B and C; exact classical values, closed-form entangled values).** Systems with an advantage:
6 of 26 (n = 3), 0 of 80 (4), 105 of 242 (5), 216 of 728 (6), 1274 of 2186 (7), 2016 of 6560 (8), 12597 of 19682 (9),
28295 of 59048 (10), 119724 of 177146 (11), 257256 of 531440 (12): 421,489 of 797,138 in all. No criterion of this
section is contradicted in any of them. How much each decides: C12.1 with C12.2 (i) and (ii), which is all that the
draft of the paper prints, decides 525,430 systems and is silent on 271,708, all on 8 or 12 degrees, of which 259,272
have an advantage; with C12.2 (iii) and (iv) 2,856 stay open (1,488 on 8 degrees, 1,368 on 12), and the general
criterion of C12.2, here the exact classical value, decides those (E14 Part I; the count is the third review's). On seven degrees the counterpoint system's gain of
2.49 percentage points is exceeded by 784 of the 2186 labelled systems and equalled by 27 others. Adding a constant to
every interval class only renames the upper voice's notes, so labelled systems overcount: up to that renaming there are
314 different games on seven degrees, 182 with an advantage, of which 112 gain more than the counterpoint system and 3
others the same (197 games, 101 with an advantage, if reading both scales downwards also counts as the same game).
Variants of the diatonic rules: parallel fifths allowed 13/14 against 0.9642; parallel octaves allowed 6/7 against
0.8719; all parallels allowed, or none, no advantage; the fourth admitted as a perfect consonance, no advantage; as an
imperfect one 4/5 against 0.8397. On twelve pitch classes with semitone steps the counterpoint system
(C = {0, 3, 4, 7, 8, 9}, P = {0, 7}) has no advantage: kappa^(0) = 3/2 is dominant.
Among the systems whose unison is a perfect consonance, as in every musical use, 373 of the 729 on seven degrees
have an advantage (51%; `results/e13_perfect_unison.csv` for 3 to 12 degrees; the count is the second review's).
The largest gain in the whole census is (sqrt 2 - 1)/5 = 8.28 percentage points, on 8 and on 12 degrees, for
C = {0, 1, 2, 4, 5} with P = {2}: classical value 4/5, entangled value 3/5 + sqrt(2)/5, kappa^(n/4) = 1 + i. Its
optimal strategy is that of the CHSH game (measurements a right angle apart for each voice, the upper voice's
turned by 45 degrees), and sqrt 2 is the CHSH ratio. Whether a system on more degrees gains more is not known.
(E13 Part E)

