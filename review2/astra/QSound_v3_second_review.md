# Second independent review of QSound v3

**Verdict — ready after the fixes below.**

The one-move diatonic optimum, the cyclic-family formula, all 797,138 classifications, and the forced diatonic correlations survived independent checks. P11 overstates one-sided confidence coverage, and the analyzer’s unequal-shot fallback can declare a classical CHSH strategy successful with probability at least 23.7%. The ranged search mislabels 16 near-equalities, but its main example is stronger than the archive alone shows: E3–E4 under C4–C5 provably has the largest gain of the 210 placements under a twelfth.

Reviewed 4 December 2026. The reviewed ZIP has SHA-256 `ec47eb6fea40ce45e2590eff0fb494a3dd12a540cda2c685a7353f552aff0f3a`. This identifies the copy I tested. No separate expected hash accompanied it. File and line references below refer to that ZIP. The archive contains a plan and proofs. Publication wording is necessarily a judgment about the plan. All computations in this review ran locally.

## Claim decisions

| Claim | Verdict | How checked | Required change |
|---|---|---|---|
| C10 · generic diatonic | Correct | Rebuilt the payoff from the moves, counted all 16,384 plan pairs, evaluated the planar strategy, solved a Gram SDP, checked the norm proof | State the private inputs, one move, and uniform sampling with the first win rates. |
| C11 · exact C major | Correct with changes | Compared every input and action with the generic game, scored both angle sets, enumerated plans, independently bounded the optimum | Call 0.8654815265 an achieved score rounded to ten places. Its partial entanglement is a property of the exhibited strategy. |
| C14 · pitch ranges and spacing | Correct with changes | Rebuilt all 630 games, checked every classical count and every available no-signalling count, rescored the exported winner, bounded every twelfth competitor | Retain the existence result and search provenance. Reclassify the 16 tolerance-only negatives and qualify numerical negatives in Part B. |
| C15 · cyclic family | Correct with changes | Independent rule-table enumeration and SDPs, proof audit, exact algebraic classification through 12, identical-spectrum examples at 36 and 48 | Require nonempty C, handle the zero profile, distinguish the general sign criterion from the parity shortcuts, credit prior equality criteria. |
| C16 · geometry and optimal plans | Correct with changes | Checked the equality proof including the pure-state step, stressed all pair types by SDP, enumerated all plan pairs and all generic cut sectors | The forced object is the correlation table. Give coordinates relative to a common choice of plane and orientation. State which cuts win 23. |
| P10 · exact upper bounds | Correct with changes | Followed integer arithmetic through the final fraction, constructed a differently parameterized relaxation and rational Gram certificates, broke the near-uniform weight guard | The proved statement for uniform questions stands. Reject unequal weights exactly or carry their exact values into the objective. Export checkable certificate data if claiming an archived proof object. |
| P6′ · finite-shot entropy witness | Correct with changes | Entropy chain rule, maximization over the confidence set, original sparse null, fresh product-state test, archived counts, zero-acceptance input | Keep the common-filter and trusted-basis conditions. Handle zero accepted shots and state the endpoint conventions for m. |
| P11 · pooled one-sided limit | **Wrong as stated** | Exact two-trial counterexample, exact heterogeneous classical CHSH convolutions, fixed-null tail checks, published coverage theorems | Replace the universal one-sided statement. The standard two-sided 95% equal-shot interval has a separate validity theorem. Remove the uncalibrated unequal-shot verdict. |
| T9 · hand calculation | Correct | Recomputed both subtractions from the raw predicate and the Born probabilities | Preserve the hand proof. It already establishes a C-major advantage without optimization. |
| P8 · long passages | Correct | Reconstructed both transition graphs, checked positive matrix powers, Perron laws, marginal entropies, and the conditioning argument | Say linear-order growth and a lower asymptotic rate. The exact entropy rate and an increment for each successive length are open here. |
| Earlier finding 1 · separable false witness | **Resolved** for the entropy decision | Replayed the precise fourth null draw. Its new upper bound is 7.169925 bits against a threshold of 3.584963 | P11 and the unequal-shot game fallback are separate defects introduced or retained in the replacement analysis. |
| Earlier finding 2 · spacing | **Resolved** for the original objection | Reproduced the four declared-placement caps and the positive under a twelfth; audited all placements | The new census has its own tolerance-label problem. |
| Earlier finding 3 · solver values as upper bounds | **Resolved** for the headline games | Recovered the old below-achievable solver numbers as diagnostics and supplied fresh rational upper bounds above the witnesses | The weighted-input bug and absence of serialized dual matrices concern broader use and replay. |
| Earlier finding 4 · survey narrative | **Partly resolved** | Counted the E9 CSVs and checked the chromatic and spelling cases | The split and total are corrected. Scope “diatonic only” to the named E9 specifications and identify both undecided rows. |
| Earlier finding 5 · product visibility | **Resolved** | Checked the full-set product state, tolerance branch, CSV and printed table | The result now reads “never.” |
| Earlier finding 6 · labels | **Partly resolved** | Rechecked the block condition, Fourier counterexample, cut and KL labels, dynamic-program output, simulated-snapshot labels and bootstrap settings | Correct the Fourier converse, residual cut wording and the small number of overbroad descriptions detailed below. |

## Errors and their consequences

### 1. Two different statistical failures have different consequences for the archive

**P11, `PROOFS.md:246–255`, `qharmony/states.py:144–155`.** Give a referee two equally likely questions and take one independent shot on each. Their success probabilities are 0 and 251/10,000. The true game mean is 0.01255. On one observed win the nominal 97.5% lower Clopper–Pearson endpoint is $1-\sqrt{0.975}=0.0125791171$. It exceeds the mean with probability **0.0251**. Two trials suffice. Hoeffding's tail comparison requires a threshold at least one count beyond the mean in the direction used. Equal numbers of shots per circuit do not supply that hypothesis for every possible mean. The standard deviation in the proof is also not a property known for every game or every null.

**The default archived decisions survive.** For 4,096 shots per question the counts below are the thresholds for an upper-tail rejection of the classical null. Each lies beyond the region that causes the counterexample. For any smaller null mean one can increase the Bernoulli parameters coordinatewise to the boundary mean, which can only increase the rejection probability.

| Game | Total shots | Mean wins at classical boundary | Reject from | Binomial tail at cutoff |
|---|---:|---:|---:|---:|
| CHSH | 16,384 | 12,288 | 12,397 | 0.024887 |
| Magic square | 36,864 | 32,768 | 32,887 | 0.024413 |
| Generic diatonic | 114,688 | 94,208 | 94,463 | 0.024733 |
| Either exact-C-major strategy | 110,592 | 94,208 | 94,440 | 0.024858 |

There is a cleaner justification for what the equal-shot analysis actually prints. The published Theorem 1.3 of Mattner and Tasto proves coverage of the ordinary **two-sided** Clopper–Pearson interval for independent, possibly heterogeneous trials at the 95% level. Their Remark 1.9 gives a two-trial failure of the one-sided assertion. Cite this distinction directly. If a universal one-sided limit is wanted, use a bound proved for the Poisson-binomial mean. The unequal-shot case also changes how the circuit means must be weighted to estimate the uniform-question game. [Hoeffding](https://doi.org/10.1214/aoms/1177728178) · [Mattner and Tasto, published paper](https://www.math.uni.wroc.pl/~pms/files/35.2/Article/35.2.8.pdf) · [Bancal and Sekatski](https://arxiv.org/abs/2212.12558)

**Unequal-shot false discovery, `hardware/analyze_run.py:69–76`, `qharmony/suite.py:376–398`.** Use the classical mixture of four optimal CHSH plans, each losing a different question. Resample the plan independently per shot. Each question wins with probability 3/4. Take 1, 1, 1, and 2 shots. With probability $(3/4)^5=243/1024$, every shot wins. The actual package bootstrap then gives **[1,1]**, triggering “holds.” This lower bound on the false-positive rate is already 23.73%. Changing `--alpha` also has no effect on this fallback's fixed bootstrap percentiles. Valid options include an inconclusive verdict for unsupported sampling, or simultaneous per-question lower limits averaged with referee weights. For comparison, with eight equal shots per question I got exact one-sided false-pass probabilities 0.006708 for the uniform local mixture, 0.001103 for loss probabilities (0.7,0.2,0.1,0), and zero for a deterministic optimal plan.

### 2. The ranged search separates large gains from small ones, but its “no” category includes both zero and unresolved positive gains

`experiments/e10_spacing_limit.py:149–156`, `RESULTS.md:384–394`, `PLAN.md:93`, `README.md:140–145`. Lower A3–A4, upper F4–F5, major tenth is a concrete example. Its classical count is 24/29. The CSV prints the upper count as 24.000003/29 and labels it “no.” That interval admits a positive gap. A tolerance on a continuous optimum cannot prove equality. Part B also labels the shared two-octave strict game under a tenth “no” using a floating level-1 objective alone (`RESULTS.md:370`).

| Maximum separation | Reported positive witnesses | Exact equality by a perfect plan or verified no-signalling upper | Only an upper within $10^{-6}$ of classical | Other unresolved |
|---|---:|---:|---:|---:|
| No additional cap | 24 | 181 | 2 | 3 |
| Perfect twelfth | 12 | 194 | 4 | 0 |
| Major tenth | 17 | 182 | 10 | 1 |

I regenerated every question set, dead-end count and classical count. For the no-signalling values I checked rational LP dual feasibility with integer arithmetic. The 53 positive counts in the first column are the archive's search outcomes. I independently rescored the selected twelfth witness and the previously exported unlimited adjacent-octave witness. The archive does not export a distinct strategy for each of the 53 rows. “We found 12 positive placements under a twelfth” is supportable. “Exactly 12 placements have any advantage” exceeds the evidence.

**The superlative can be supported independently.** I converted the exported rounded coefficients to a valid state and exact rational projectors. They reach at least **0.792356948944019**, giving the E3–E4/C4–C5 placement a gain above 0.01816340055. Among the 209 competitors, rational no-signalling bounds put 204 at or below a gain of 1/58. For the remaining five, separate rational level-1 bounds put every gain below 0.017222. Thus this placement really maximizes the quantum-minus-classical gap within these 210 choices under a twelfth. The archive's strategy search alone ranked achieved gains. `PLAN.md:226–227`, `README.md:161–164`, and `RESULTS.md:384–394` correctly identify the search as retrospective. I found no statement presenting E3–E4 as the preselected example. The chronology claimed for the original C3–C4 choice is an author report.

### 3. The exact-bound routine can certify a smaller number than an explicit quantum strategy

`qharmony/rulegame.py:359–361,372–374,492–495`. Perturb the generic game by adding $10^{-7}$ to each third's question probability and subtracting $10^{-7}$ from each fifth's. The probabilities still sum to one. The uniformity guard accepts them through `np.allclose`, then builds the uniform objective. The unchanged generic measurement strategy scores **0.846349926379905**. The package returned a certified upper of **416895871687181/492581209243648 ≈ 0.846349523416289**. Require exactly equal positive weights for this API, or compute from the actual rational weights. Performing the final arithmetic exactly cannot correct an incorrectly encoded objective.

**For the stated uniform 0/1 games P10 is sound.** The sign of both multipliers in the residual identity is correct. The moment entries are real parts of bounded words, the real Gram matrix is PSD, and all probabilities used are nonnegative. Commutation across parties, orthogonality and idempotence within a projective measurement, simultaneous word reversal for real parts, and normalization of the last outcome are valid. General POVMs can be dilated locally. Removing a dominated outcome is valid for this maximization: local reassignment of its positive effect to a dominating outcome weakly increases the score for each remote outcome. That last observation transports the bound to the original game even when the reduced program no longer represents every original behavior.

There **is** floating-point arithmetic after the initial dual rounding. An approximate eigenvalue proposes a diagonal shift at lines 472–475. Once the shifted integer matrix is accepted by exact Bareiss elimination, the principal-minor test, residual and final fraction use integers. Clipping of the nonnegative multipliers and numerical proposals introduce no unverified sign or positivity assumption into the accepted certificate. The next representable float toward $+\infty$ is used for display. The JSON saves the completed fraction, level, and solver status. It omits the dual matrix and multipliers needed to replay that exact fraction without solving again.

I independently used binary reflection words and rounded a square-root factor to make a rational Gram multiplier $LL^T$. Thus this calculation does not depend on the package's projector-word builder or integer PSD test. The following upper decimals are rounded **up** at the last digit.

| Game | Classical | Explicit strategy, rounded | Archive certified upper | Independent rational upper |
|---|---:|---:|---:|---:|
| Generic | 23/28 | 0.846349523405 | 0.8463495235 | 0.8463495240 |
| Exact C major | 23/27 | 0.865481526464 | 0.8654815970 | **0.8654815438** |
| E3–E4 / C4–C5, twelfth | 24/31 | 0.792356948944 | 0.7923570355 | **0.7923569672** |
| C3–C4 / C4–C5, no added cap | 26/35 | 0.746224109679 | 0.7462244389 | **0.7462241259** |

The companion prints the exact independent fractions. Different solver proposals can produce different valid fractions. The generic analytic optimum is stronger than either generic numerical certificate. For C11 and the ranged games say “we know no closed form”; `README.md:158–160` currently implies nonexistence and extends the narrow brackets to “the ranged games” generally.

### 4. A Fourier converse was reversed, and a rule-redundancy statement escapes its proper scope

**Fourier support, `PROOFS.md:67–70`, `PLAN.md:83`, `tests/test_theory.py:325`, `REVIEW_RESPONSE.md:123`.** For a specified translation $t$, the equivalence is exact:

$$
 C+t=C \quad\Longleftrightarrow\quad
 \widehat{1_C}(k)=0\ \text{for every }k\text{ with } kt\not\equiv0\pmod n .
$$

The inverse transform proves the reverse direction. The package's example $\{0,1\}\subset\mathbb Z_{12}$ has one missing frequency. Its other nonzero frequencies include 1, so its support is not contained in the annihilator of any nonzero period. The example disproves an inference from a single zero. The statement that the actual converse fails is false. My first review was insufficiently precise about this distinction.

**Similar motion, `PLAN.md:118–120`, `PROOFS.md:281–283`.** R3 is redundant in the abstract cyclic family and in both headline seven-degree C-major games. A counterexample to “on the pitch-class circle” in general is the archive's semitone-only melodic minor. In C melodic minor, E♭ under B is admitted as an eight-semitone consonance. Both move down one degree to D under A, a seven-semitone perfect fifth. R3 forbids entry into this new perfect interval. A ban on repeating the same perfect interval permits it. Add the scale and interval predicate to the redundancy statement. In the family one can transparently present two independent restrictions and explain the historical third rule.

### 5. Smaller defects that change the meaning of a result or its reproducibility

- **Zero accepted shots.** A single 12-tone note-basis shot at raw index 255 puts both registers outside the code. `qharmony/suite.py:257` divides by zero and `:221` raises `ZeroDivisionError`. I reproduced the exception. Return an inconclusive result with zero accepted shots. For P6′ give $1\le m<d$, plus the trivial case $m=d$. For a common filter and positive retained counts the conditional-binomial construction is valid. Comparing different filter operations across settings can fake a violation, as the proof acknowledges.
- **Zero profile and empty C.** At $n=3,C=P=\{0\}$, no action wins and the profile vanishes. The value formula gives zero, but `arg(0)` in `PROOFS.md:294–296` is undefined. Any angle works. With all intervals imperfect and consonant every move wins and the same issue arises at value one. `PLAN.md:94` should say **nonempty** C, as the formal definition already does.
- **Uniqueness and a rate.** `RESULTS.md:535` says the square-root behavior “must” follow from the correlations being forced. Uniqueness on a compact feasible set gives convergence without supplying an exponent. For instance, maximizing $-t^4$ forces $t=0$ but allows $|t|=\epsilon^{1/4}$. If a rate is wanted for this game, prove a quantitative bound using its spectral gap and the unit-vector constraints. Report the SDP numbers as illustrative. The $10^{-6}$ and $10^{-7}$ rows in the archive had failed solves.
- **Other wording.** `RESULTS.md:316` needs expected products (E(l,u)) for an arbitrary no-signalling behavior. Products of local means omit the correlation. `PLAN.md:146` says the “other scales” are provably negative despite the undecided repeat-enabled chromatic game. `RESULTS.md:493` gives competition rank 785; 784 systems have a larger gain and **28 tie** here. `RESULTS.md:27` still shortens the prefix-cut statistic to “largest cut entropy.” At `:36` the KL minimizer *need not* minimize TV; inequality of the two minimizers in every row has not been established.
- **A music-source detail.** `PLAN.md:117` and `README.md:180` call a tenth “the norm.” The cited chapter prefers staying within an octave where possible, permits brief excursions beyond a tenth, and sets a perfect twelfth as the outer limit. A **hard major tenth** is an author-selected sensitivity analysis. The distinction matters because the game counts both the original and resulting vertical. [Open Music Theory, first-species counterpoint](https://viva.pressbooks.pub/openmusictheory/chapter/first-species-counterpoint/)

## Why the cyclic claims survive

**From the rules to T12.** For each initial interval, expand its four-entry win table in the binary basis $1,a,b,ab$. With a uniform starting degree, the sum of a given player's marginal is the same around each translated diagonal. The coefficients of those marginals sum to zero because swapping the ends of a consonant interval-class pair interchanges inward and outward steps. This holds for every no-signalling table, including biased marginals. It need not hold for an individual question, a signalling table, or an arbitrary weighting. In the generic game the constant is 5/8 and the only nonzero entries of the interval profile are −1/2 at the octave, −1/4 at the fifth and +1/4 at the sixth.

For an arbitrary state, purify if needed. A binary POVM defines a Hermitian contraction. Applying the lower or upper contraction to the purified state, then taking real and imaginary parts, gives vectors of norm at most one with the observed cross inner products. Cauchy–Schwarz bounds the score contribution by $n\lVert K\rVert_2$. A circulant matrix is unitarily diagonalized by the DFT, so this norm is the largest Fourier magnitude even if the matrix is asymmetric. The phase in the supplied upper-voice angle has the correct **minus** sign for the package's positive-exponent transform. The real planar construction on a Bell pair attains the bound. A larger local dimension, a mixed state or nonprojective measurements cannot improve the value.

**Equality tests.** For a nonzero profile, a sign vector b must lie entirely in the top right singular subspace and $Kb/\lVert K\rVert_2$ must be another sign vector. These two conditions together are necessary and sufficient. A DC tie allows constant signs, and an even-scale Nyquist tie allows alternating signs. Coefficients of one sign give a DC maximum, so both a genuinely negative perfect coefficient and a genuinely positive imperfect coefficient are necessary for advantage. Simply having both types of consonance is insufficient.

For odd n the sum of n signs is nonzero. For n congruent to 2 modulo 4 the sums over the even and odd sites are odd, so the DC and Nyquist components cannot both vanish. For n congruent to 4 modulo 8 the four residue-class sums are odd. Their four-point Fourier transform cannot vanish identically. These establish the two equivalences and the **one-way** third condition as printed. The general sign test still decides every case. The shortcut can leave a case open even when a more detailed spectral argument settles it.

| n | Labeled systems | With advantage |
|---:|---:|---:|
| 3 | 26 | 6 |
| 4 | 80 | 0 |
| 5 | 242 | 105 |
| 6 | 728 | 216 |
| 7 | 2,186 | 1,274 |
| 8 | 6,560 | 2,016 |
| 9 | 19,682 | 12,597 |
| 10 | 59,048 | 28,295 |
| 11 | 177,146 | 119,724 |
| 12 | 531,440 | 257,256 |
| **Total** | **797,138** | **421,489** |

The independent count uses the integer matrix $4K$. Classical equality forces its spectral norm to be an integer, because its action on signs then has entries equal to the norm up to sign. For the candidate integral cases, I checked the required sign condition directly unless DC or Nyquist already gave a witness. Rational cosine enclosures and cyclotomic remainders certify the comparisons and ties. Through nine degrees I also maximized all classical values over sign plans up to rotation and global flip. For all 1,076 systems at three through six degrees and 48 additional seeded systems at seven through twelve degrees I scored **every pair** of plans from the raw four-outcome payoff and solved a separate, full unit-vector Gram SDP. The largest SDP-to-formula discrepancy was $3.59\times10^{-9}$. The 353,625 instances satisfying the forced-correlation hypothesis all had an advantage.

Singleton perfect consonances can give an always-lost question, and single imperfect consonances allow both voices to move together. With P empty a common upward step wins every question. With P=C the profile is nonpositive; DC gives a classical optimum even if several frequencies tie. A full C can have both types and still have no advantage. At n=4 inward and outward land at the same interval class, but both differ from the start. At n=2 contrary moves return to the original class. For C=P={0} R2 forbids every move while the n≥3 formula would award success to opposite answers. The size restriction is substantive.

**What the tables do and do not establish about Fourier magnitudes.** At n=8 take C={0,2}, P={0} and then add degree 1 to C as imperfect. Both games have exactly the dominant indices {2,6}. The first has classical and entangled value 3/4. The second has classical 2/3 and entangled 0.73570226. Padding to n=12 gives {3,9} and the same two outcomes. These are examples with the **same dominant indices**. They have different Fourier magnitudes, so counts like `RESULTS.md:485,489` alone do not establish the stronger wording at `PROOFS.md:342`.

I independently verified the stronger reading as well. The verifier constructs such pairs at n=36 and n=48. On an otherwise empty circle use the six-label word (perfect, imperfect, perfect, perfect, imperfect, imperfect). Place three copies starting at $3+s$, for $s\in\{1,n/3,2n/3\}$. In the second system place them at $3-s$. The two integer profiles $4\kappa$ have identical cyclic autocorrelations at **every lag**, hence identical indexed Fourier magnitudes. In each game only $n/4,3n/4$ dominate. At $n/4$ the coefficients are respectively $10$ and $6-8i$. Signs in this real two-dimensional subspace have the repeating form $(a,b,-a,-b)$ with $a,b\in\{-1,1\}$. A phase rotation preserves a square vertex precisely at multiples of 90°. The first system attains classical equality and the second has an advantage. The verifier checks the autocorrelations and the exact two-dimensional top eigenspaces with integer principal minors. This verifies an existence claim about the full magnitudes. It does not make every scale divisible by eight undecidable from its own spectrum.

For the named variants I find 13/14 versus 0.96415658 when only the octave is perfect, 4/5 versus 0.83965974 with an imperfect fourth added, and exactly 2/3 for both values in the specified twelve-tone semitone-step game. The census samples all **labeled** choices of absent, imperfect or perfect at every index except the all-absent word. It includes rotations, reflections, nonmusical choices, systems without an octave and games with dead ends. “1,274 of the 2,186 formal labelings on seven degrees” is an appropriate population statement.

## Forced correlations, classical cuts, and the music

The equality proof in `PROOFS.md:352–367` is valid. With a unique conjugate dominant pair, each coordinate sequence of Bob's Gram vectors is a combination of sine and cosine at that frequency. Unit length at three distinct doubled angles forces the two coefficient vectors to be orthonormal. Equality then determines Alice's vectors from Bob's. This fixes their pairwise correlations even for inputs of probability zero. Orthogonal changes of Gram coordinates, qubit basis choices, ancillary systems and the reflection of the diagram do not change those numbers.

For a pure state on two qubits an advantage excludes Schmidt rank one. Equality of all vector norms implies that each local contraction squares to the identity on the full Schmidt support. This supplies the step implicit in the text before treating an observable as ±I or a traceless reflection. The real-span relation gives a Hermitian Alice operator intertwining each of Bob's operators through the positive diagonal Schmidt matrix. If the Schmidt coefficients differ, hermiticity forces Bob's operators to be diagonal in that basis. The vectors would occupy at most two lines, contrary to the geometry. Thus maximal entanglement is necessary under the stated two-qubit, pure-state hypothesis. The arbitrary-dimension assertion here concerns correlations. A physical coordinate frame or robust self-test would require a further statement.

| Allowed win-probability loss | Largest numerical deviation of a correlation from its forced value |
|---:|---:|
| 0.001 | 0.45249249 |
| 0.00001 | 0.04501810 |
| 0.0000001 | 0.00449134 |

I optimized both signs for all seven offsets, with no translation symmetry imposed on the Gram matrix. Translating a whole feasible matrix makes those extrema equal for all seven input pairs at a given offset. This covers all 49 pairs, including the 21 that are never asked. Rescaling Gram coordinates outside the two optimal modes kept the near-boundary programs tractable. These are numerical checks of the exact proof.

The profile selects $k=2,5$, with magnitudes 0.500000, 0.357004, **0.885398**, 0.525470 at k=0,1,2,3. Since $2\cdot4\equiv1\pmod 7$, adding a generic fifth advances one of seven equally spaced angles. Every seven-degree system using this Fourier mode admits that order. What is specific here is that the payoff selects precisely this conjugate pair, forces the relative phase **174.361816°**, and fixes each cross-voice correlation. Call the ordering **diatonic fifths**. It includes B–F, a diminished fifth. The statement applies to generic C major. T9 borrows these measurements in exact C major, where they are already demonstrably suboptimal.

All 14 maximizing plan pairs have opposite answers on the two sides and consecutive three- and four-degree arcs in fifths order. For each there exists a common direction that thresholds both sets of measurement vectors to that plan. Sweeping a generic common cut gives **28** distinct plan pairs, 14 win 23 and the other 14 win 22. A single hyperplane cut therefore need not be optimal. The normalized geometry gives a concrete comparison within this particular payoff, without a claim about how listeners perceive fifths.

## T9, P8, E11 and the earlier-review numbers

**T9.** In zero-based note indices the entire question (6,3) disappears. At surviving question (0,2) only action (−1,+1) disappears. No other input-action entry changes. The two lost win contributions are 0.4243213417 and 0.0151906223. Subtraction from 23.6977866553 gives 23.2582746913/27, or **0.8614175812**, compared with 23/27. Thus the inherited strategy alone establishes a 0.9566-point gain. The optimized exact-C-major witness gives a 1.3630-point gain. “1.4–2.5 points” describes the best reported pitch-circle scores rounded to tenths, and does not describe every witnessing strategy.

**P8.** I rebuilt the two graphs from pitch and transition rules. With 8 or 15 notes per voice I get 14 or 55 valid verticals, 135 or 971 directed transitions, and Perron roots 9.84038994 or 19.58612671. Respectively, $T^2$ and $T^4$ have all entries positive. Weighting each successor by its number of completions gives the finite-horizon law. Conditioning each voice additionally on the other voice's past lowers the two marginal conditional entropies in the chain-rule lower bound. The bulk conditional mutual informations are **1.2196449200** and **1.2269040734** bits. The result is a lower bound on the liminf of the line entropy divided by length. For the upper bound the per-step ceilings are $\log_2 8$ and $\log_2 15$. T9 and P8 originated in the earlier review. Fresh computation and proof checks reduce that anchoring risk, but do not turn this into a second human expert's review.

**E11.** Each entry below is (number of questions, best classical wins, exact no-signalling upper in wins). A rational feasible LP dual checked each no-signalling upper.

| Scale | Semitones, step only | Semitones, repeat allowed | Spelled, step only | Spelled, repeat allowed |
|---|---|---|---|---|
| Major | (27,23,24) | (27,23,24) | (27,23,24) | (27,23,24) |
| Melodic minor | (27,26,26) | (27,26,26) | (25,23,23) | (25,23,23) |
| Harmonic minor | (29,26,26) | (29,28,28) | (25,23,23) | (25,23,23) |
| Harmonic major | (29,26,26) | (29,28,28) | (25,23,23) | (25,23,23) |

**The old script still reproduces its numbers.** I ran `review/verify_qsound_review.py` against v3, including its optional package bootstrap. Its generic, inherited C-major, optimized C-major and adjacent-octave strategies score respectively 0.8463495234, 0.8614175812, 0.8654815265 and 0.7462241097. Their strategy-specific white-noise visibility crossings remain 0.887414, 0.958731, 0.942211 and 0.976974. On the declared adjacent placement the caps of 12, 16, 19 and 24 semitones give respectively 14/21, 22/27, 24/31 and 26/35 classical, with no-signalling counts 14, 22, 24 and 26.5. Four dead ends occur in the unlimited game. The new twelfth winner has two, F3–C4 and E4–B4, and a no-signalling value of 25/31. Its modeled visibility crossing is 0.888790 for this strategy.

On the old product null the fourth draw still gives the descriptive bootstrap interval [3.570521,3.583602] and the stress experiment still gives 56/350 false passes **if the discarded decision rule is used**. The actual v3 witness upper on precisely those draws is **7.169925**. The replacement proof splits by membership in a predeclared prediction set and maximizes the conditional-entropy bound up to error rate $1-m/d$. This justifies the clamp even when the observed upper limit lies past the entropy maximum. Two one-sided 2.5% errors give the per-witness 95% guarantee. In an additional qubit product test with 32 shots per basis the false-pass probability is exactly $2^{-64}$.

| Simulated snapshot | Upper W, consonances | Upper W, fifths |
|---|---:|---:|
| Boston | 3.692704 | 1.666961 |
| Kingston | 5.008196 | 3.497358 |
| Sherbrooke | 5.773915 | 4.882109 |
| Torino | 5.702586 | 4.695057 |

At $\log_2 12=3.584963$, only Boston and Kingston fifths pass among these eight conditional checks. The earlier noisy consonance result does not pass in Boston. All four files say simulated and have null job IDs. The snapshot experiment replays existing counts, and uses the 300-resample default for its descriptive bootstrap. The old numeric solver deficits for exact C major and adjacent octaves remain visible as solver diagnostics. They no longer apply to the upper-bound column. The full twelve-note relation gives a product state and “never,” and the block criterion now requires disjoint vertex sets on both sides. The length-eight dynamic program's (1760,130) is a count of completions and a count of rule checks. The report no longer promises an emitted line. For a uniform sample one needs suitable suffix counts or equivalent backward conditioning.

## Prior art and the claim the paper can make

I found no earlier source specifying this private-note referee, deriving these four diatonic payoff rows and giving their value or the 14 maximizing plans. The relevant novelty claim is the **construction and analysis of this musical game**. Several parts of the mathematical solution follow directly from earlier work.

| Claims touched | Closest overlap and defensible wording | Sources and reading depth |
|---|---|---|
| C10, C15 | The singular-value upper bound, its tightness criterion, and a constant-row-length sufficient condition predate this work. The real sine/cosine singular vectors of any real circulant meet the condition. Applying the DFT once the profile is known is routine. The paper derives the profile and the cancellation from the musical move rules. | [Epping, Kampermann and Bruß, Theorems 1–2 and Corollary 1](https://arxiv.org/pdf/1306.3805), full-text sections. [Their follow-up, Example 4 and its circulant discussion](https://arxiv.org/pdf/1402.0378), full-text section. |
| C10, C15 | Chained Bell inequalities and the odd-cycle game already give cyclic binary settings and planar optima. The diatonic functional has a different support and weights. Individual fifth and sixth questions distinguish the two opposite answers, while the **total expected objective** is affinely equivalent to an XOR bias. For a nonzero profile choose input weights proportional to the absolute entries and XOR targets from their signs. | [Braunstein and Caves](https://doi.org/10.1016/0003-4916%2890%2990339-P), abstract. [Wehner](https://doi.org/10.1103/PhysRevA.73.022110), abstract and SDP result. [Cleve et al.](https://arxiv.org/abs/quant-ph/0404076), abstract and odd-cycle material. [2025 experimental odd-cycle study](https://doi.org/10.1103/PhysRevLett.134.070201), abstract. |
| C12.1, C12.2 | The criterion using matching sign singular vectors has a direct antecedent. Ramanathan et al. give necessary and sufficient conditions for no quantum advantage in XOR games, explicitly treat maximum singular vectors consisting of signs, and discuss anti-circulant examples. Here spectral saturation for the whole family makes that simple sign condition both necessary and sufficient. The residue-class arguments specialize it further. | [Ramanathan, Kay, Murta and Horodecki, Theorem 1 and Corollary 2](https://arxiv.org/pdf/1406.0995), full-text sections. |
| C15 | Cyclic group actions have already been used to generate Bell inequalities and nonlocal games. That construction starts from orbits of events. More general linear-game spectral bounds also use Fourier/block-circulant matrices. Specify the contribution at the level of the musical payoff. | [Güney and Hillery](https://arxiv.org/abs/1412.7940), abstract. [Ramanathan, Augusiak and Murta](https://arxiv.org/abs/1502.02974), theorem context and Fourier example. |
| C16 | Equality in an operator-norm bound and uniqueness of a rank-two Gram configuration have substantial antecedents. Rigidity and quantitative self-testing are established fields. Miller–Shi's binary-input hypotheses differ from seven inputs per party. The package establishes this exposed optimizer explicitly, with an exact pure-two-qubit conclusion. | [Epping et al., Appendix A](https://arxiv.org/pdf/1306.3805), full-text section. [Thinh, Varvitsiotis and Cai](https://doi.org/10.1103/PhysRevA.99.052108), abstract. [Miller and Shi](https://doi.org/10.4230/LIPIcs.TQC.2013.254), theorem scope. [Wang, Wu and Scarani](https://arxiv.org/abs/1511.04886), abstract. |
| C10, C11, C14 | Samory et al. extract 24 rules and count valid musical lines. They explicitly motivate game-theoretic composition. I found no private-input referee or entangled strategy in their model. Souma's EWL model fits contextual outcomes in Bach Inventions 8 and 13 and uses CHSH-related objectives. Calling QSound the first quantum game about counterpoint would be incorrect. | [Samory et al.](https://www.icmc14-smc14.net/images/proceedings/PS3-B07-TheCounterpointGame.pdf), model and rule tables. [Souma](https://doi.org/10.1140/epjs/s11734-026-02577-4), model, fitted pieces and results in full text. |
| C15, C16 and background P4 | Lewin's interval functions, Quinn's harmonic qualities, Amiot's Fourier-space theory, and Yust's treatment of weighted pitch distributions and fifths geometry establish extensive precedent. Replacing a pitch-set indicator by real weights does not introduce a new transform. What I did not find is this signed rule profile arising as the correlation coefficients of this counterpoint game. Distinguish a Fourier direction on seven generic degrees from the usual fifths coordinate of twelve pitch classes. | [Lewin](https://doi.org/10.2307/842856), bibliographic and historical cross-check. [Quinn](https://doi.org/10.1353/pnm.2006.0010), bibliographic and historical cross-check. [Amiot](https://doi.org/10.1007/978-3-319-45581-5), book record and [DFT chapter abstract](https://doi.org/10.1080/17459737.2018.1453952). [Yust, distributions](https://doi.org/10.1080/09298215.2019.1606833), abstract, and [fifths geometry](https://people.bu.edu/jyust/tonnetzTopologyRev.pdf), full-text passages. |
| P6′, P11 | The entropy proof is a list-prediction version of the usual Fano argument. Binomial confidence limits per setting are standard. Earlier work explicitly disproves the universal P11 claim and distinguishes it from two-sided coverage. | [Clopper and Pearson](https://doi.org/10.1093/biomet/26.4.404), publication record. [Hoeffding](https://doi.org/10.1214/aoms/1177728178), central-interval theorem. [Mattner and Tasto](https://www.math.uni.wroc.pl/~pms/files/35.2/Article/35.2.8.pdf), Theorem 1.3 and Remark 1.9. [Bancal and Sekatski](https://arxiv.org/pdf/2212.12558), formulation and scope. |

Search terms covered cyclic and circulant XOR/correlation games, singular-vector saturation, chained and odd-cycle Bell tests, group actions, rigidity, quantum games in music, counterpoint rule formalization, and Fourier pitch-class distributions and fifths. The search included recent counterpoint and quantum-music work through the review date. The literature supports “to our knowledge this particular game has not been analyzed.” It cannot establish first-ever priority for every equivalent game under relabeling.

### Reference-by-reference check of the README

All 48 linked entries and the unlinked Fux treatise have an identifiable publication or source. The reading levels below describe **this** review. “Text” means I inspected the indicated definitions, result, rules or examples in the source. “Abstract” means the abstract or an equivalent author/publisher summary. “Record” verifies bibliographic identity or broad subject only. I do not claim a cover-to-cover reading of any book or paper. Each numbered row refers to its line in the archived README.

| Line | Work | Access | What the citation supports |
|---:|---|---|---|
| 178 | [Samory et al.](https://www.icmc14-smc14.net/images/proceedings/PS3-B07-TheCounterpointGame.pdf) | Text | 24 extracted rules and a validity-space algorithm. Their stated motivation is game-theoretic. |
| 179 | [Souma](https://doi.org/10.1140/epjs/s11734-026-02577-4) | Text | EWL strategies, CHSH contexts, two Bach Inventions. Direct prior art for quantum games in counterpoint. |
| 180 | [Open Music Theory](https://viva.pressbooks.pub/openmusictheory/chapter/first-species-counterpoint/) | Text | Outer perfect twelfth supported. Refine the description of the tenth as discussed above. |
| 183 | [Putz and Svozil](https://doi.org/10.1007/s00500-015-1835-x) | Abstract | Conceptualizing and rendering quantum music. Background. |
| 184 | [Dobrian and Hamido 2024](https://doi.org/10.48550/arXiv.2404.13140) | Abstract | Harmony and chords in superposition. Background. |
| 185 | [Dobrian and Hamido 2025](https://doi.org/10.48550/arXiv.2505.20565) | Abstract | Quantum simulation for compositional decisions, including harmony. |
| 186 | [de Dios Rodríguez et al.](https://doi.org/10.48550/arXiv.2509.08892) | Abstract | Artistic translation of quantum correlations into sound. |
| 187 | [Carney](https://doi.org/10.48550/arXiv.2509.18340) | Abstract | Tonal centrality between two musicians and qubit instrumentation. Relevant to musical interaction. |
| 188 | [Seo and Montiel](https://doi.org/10.48550/arXiv.2601.04592) | Abstract | Density-matrix recurrent models of polyphonic musical context. |
| 189 | [Kirke 2026](https://doi.org/10.48550/arXiv.2604.20882) | Abstract | Melody/harmony generation with an HHL architecture and a Fourier oracle. A distinct objective. |
| 190 | [Abdyssagin and Coecke](https://doi.org/10.48550/arXiv.2510.05391) | Abstract | Categorical interpretation of entanglement for musical concepts. |
| 191 | [Blencowe, Casey and Tan](https://doi.org/10.48550/arXiv.2504.04624) | Abstract | Quantum soundscape experiments and sonification. |
| 192 | [Kirke 2019](https://doi.org/10.48550/arXiv.1902.04237) | Abstract | Prior application of Grover search to rule-based composition. README abbreviates the published title. |
| 193 | [Kirke 2020](https://doi.org/10.1080/09298215.2020.1749672) | Abstract | Hybrid multi-agent architecture for interactive music. |
| 194 | [Miranda and Basak](https://doi.org/10.48550/arXiv.2110.12408) | Abstract | Foundations and early quantum computer music experiments. |
| 195 | [Miranda, ed.](https://doi.org/10.1007/978-3-031-13909-3) | Record | Edited book. Full title includes “Foundations, Methods and Advanced Concepts.” |
| 196 | [Arya et al.](https://doi.org/10.48550/arXiv.2201.10557) | Abstract | Quantum annealing for composition. |
| 197 | [Itaboraí et al.](https://doi.org/10.48550/arXiv.2309.12254) | Abstract | Variational optimization and sonification for chord progressions. |
| 200 | [Gao et al.](https://doi.org/10.1103/PhysRevX.12.021037) | Abstract | Quantum correlations and basis-enhanced generative modeling. Background. |
| 201 | [Berta et al.](https://doi.org/10.1038/nphys1734) | Abstract | Entropic uncertainty with quantum memory, applicable to P6. |
| 202 | [Schneeloch et al.](https://doi.org/10.1103/PhysRevA.87.062103) | Abstract | Measured entropic steering inequalities. A direct predecessor of the two-setting witness. |
| 203 | [Maassen and Uffink](https://doi.org/10.1103/PhysRevLett.60.1103) | Abstract | Entropic uncertainty for incompatible measurements. Use the separate equality reference below for cosets. |
| 204 | [Abdelkhalek et al.](https://doi.org/10.48550/arXiv.1509.00398) | Text | Fourier-group equality states and annihilator subgroups. Supports the coset statement when specialized to an indicator. |
| 205 | [Ruskai](https://doi.org/10.1063/1.1497701) | Abstract | Equality in the accessible-information Holevo bound requires commuting ensemble states. |
| 206 | [Garnerone, Giorda and Zanardi](https://doi.org/10.1088/1367-2630/14/1/013011) | Text | Bipartite state from a normalized adjacency matrix. Direct predecessor of the rule-state construction. |
| 207 | [Clauser, Horne, Shimony and Holt](https://doi.org/10.1103/PhysRevLett.23.880) | Abstract | CHSH Bell benchmark. |
| 208 | [Cirel’son 1980](https://doi.org/10.1007/BF00417500) | Abstract | Quantum correlation bounds for Bell inequalities. |
| 209 | [Cleve, Høyer, Toner and Watrous](https://doi.org/10.1109/CCC.2004.1313847) | Abstract and example | Private questions, XOR games and the odd-cycle example. |
| 210 | [Tsirel’son 1987](https://doi.org/10.1007/BF01663472) | Text summary | Two-domain correlation geometry and extremal correlations. |
| 211 | [Braunstein and Caves](https://doi.org/10.1016/0003-4916%2890%2990339-P) | Abstract | Chained correlation inequalities. |
| 212 | [Epping, Kampermann and Bruß](https://doi.org/10.1103/PhysRevLett.111.240404) | Text | Singular-value bound **and tightness**. Both matter here. |
| 213 | [Navascués, Pironio and Acín 2007](https://doi.org/10.1103/PhysRevLett.98.010401) | Abstract | Semidefinite outer bounds on quantum correlations. |
| 214 | [Navascués, Pironio and Acín 2008](https://doi.org/10.1088/1367-2630/10/7/073013) | Abstract | Hierarchy and convergence. Finite levels are relaxations. |
| 215 | [Mermin](https://doi.org/10.1103/PhysRevLett.65.3373) | Abstract | No-hidden-variables constructions underlying the contextuality benchmark. |
| 216 | [Peres](https://doi.org/10.1016/0375-9601%2890%2990172-K) | Abstract | Incompatible measurement assignments. Historical contextuality reference. |
| 217 | [Aravind](https://doi.org/10.1119/1.1773173) | Abstract | Two-party quantum correlations supporting the magic-square background. |
| 218 | [Brassard, Broadbent and Tapp](https://doi.org/10.1007/s10701-005-7353-4) | Text | Two-player pseudo-telepathy and the magic-square game. |
| 221 | [Clopper and Pearson](https://doi.org/10.1093/biomet/26.4.404) | Record | Exact binomial limits. The ordinary binomial reference supplies no heterogeneous one-sided theorem. |
| 222 | [Hoeffding](https://doi.org/10.1214/aoms/1177728178) | Text | Fixed-mean tail comparison in its stated range. P11 extrapolates beyond it. |
| 223 | [Paninski](https://doi.org/10.1162/089976603321780272) | Abstract | Finite-sample entropy-estimation bias. The package-specific false-pass rate comes from the null experiment. |
| 226 | [Lewin](https://doi.org/10.2307/842856) | Record and historical cross-check | Interval functions for pitch collections. Use later references for Fourier-space formulations. |
| 227 | [Quinn](https://doi.org/10.1353/pnm.2006.0010) | Record and historical cross-check | Equal-tempered harmonic qualities. The cited item is Introduction and Part I; use a precise section or later parts for any particular DFT equation. |
| 228 | [Amiot 2016](https://doi.org/10.1007/978-3-319-45581-5) | Record and chapter abstract | Fourier space for periodic musical material. |
| 229 | [Amiot 2020](https://doi.org/10.1080/17459737.2020.1777592) | Abstract | Entropy of Fourier coefficients. The precise squared, non-DC convention was checked in Favali’s equations. |
| 230 | [Favali](https://doi.org/10.5937/ZbAkU2008112F) | Text | Equations 2–4 describe the normalization in the musical application. Keep the convention explicit. |
| 231 | [Mandereau et al.](https://doi.org/10.1080/17459737.2011.608819) | Abstract | Z-relation and homometry for musical distributions. |
| 232 | [Turyn](https://doi.org/10.2140/pjm.1965.15.319) | Text | Character sums for difference sets, the relevant equality criterion. |
| 233 | [Clough and Myerson](https://doi.org/10.2307/843615) | Abstract | Generic and specific intervals in diatonic systems. |
| 234 | [Fux](https://digital.wienbibliothek.at/wbrobv/content/titleinfo/4118035) | Record | The 1725 treatise exists. Cite a specific modern operational rule set for the exclusions and exceptions used in the game. |

## Scope, title and readiness

**Lead with C10, prove it through C15, and make C16 the musical payoff.** The title *A Nonlocal Game for Stepwise Diatonic Counterpoint* still fits. In the first page, name the classical comparator as a shared-randomness strategy with no communication, give the four win rows, and state 82.1429% versus 84.6350%. Use the family proof once. Specializing it gives the diatonic number and explains why the fifths diagram appears. T9 then tests how much survives real interval spelling. A short final paragraph can put the preselected negative and the search-discovered positive ranged example side by side.

For four to six pages, the seven-part outline in `PLAN.md:131–154` is too crowded. Give the census one sentence, put the complete parity classification, exact bounds, placement search and sensitivity plots in the supplement, and move P6′, P8, the hardware protocol, Grover and noise thresholds out of the main narrative. A brief paragraph can connect the game to the rule-state work. The two Fourier transforms act on different objects. The rule-state transform takes a consonance indicator to Schmidt probabilities; the game transform takes the signed win-table coefficient to an optimal correlation score. One does not prove the other.

For Ryan's committed topic, the defensible description is an **analysis of harmonic rules using an entanglement-assisted coordination game**. An example of the contribution in one sentence is “I derived the payoff from stepwise counterpoint rules and used Fourier analysis to determine how much a shared entangled pair improves coordination when each voice knows only its own note.” Describe the FFT as a classical calculation of the optimum and the Bell measurements as the quantum strategy. The game is a one-move abstraction with hand-specified consonance classes. There are no data here on listeners, composition quality, quantum speedup, or physical-device performance.

## Reproducibility and limits of this review

- **Package runs.** Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, CVXPY 1.9.4, Clarabel 0.11.1, Qiskit 2.6.3, Aer 0.18.4, and IBM Runtime 0.52.1. `python -m pytest tests` passed **76/76** in 367 seconds, with nine warnings. They include solver-accuracy warnings and a pytest-plugin deprecation. `python experiments/e12_cyclic_family.py` finished in **41 seconds** in a separate unpacked copy. The family-by-size, seven-degree and variants CSVs were byte-identical. Numerical dual-proposal diagnostics changed slightly, as expected. All five figures were inspected. Figures 4 and 5 agree with the headline scores, Fourier maximum, circle order and census. Figure 5's “exact values” combines closed forms, integer plan optima and rounded plot labels; the independent verifier additionally checks classification decisions algebraically.
- **Independent code and order.** The companion imports no QSound code. It contains copies of three input strategies and sufficient snapshot counts so it runs outside the repository. I read the rules, proof statements, and the first review and its script as requested. I built the new cyclic table, all-pair enumeration and Gram tests before inspecting the cyclic implementation. The archive's reference numbers were visible in the brief. The old verifier informed the context for the Born, range and statistics checks, and I inspected parts of the package's analysis and moment code before completing all of my new tests. The report therefore claims independent computations and alternative representations, not a fully blinded compute-before-reading sequence for every claim. I did not consult another second-review report.
- **Evidence boundaries.** I did not rerun all stochastic searches in E1–E11, all compiler/noise simulations, or the 53 individual variational witness optimizations. I checked every E10 classical/NS baseline and bounded every rival to the twelfth winner. The comparative optimality of winners under the other two caps was outside that check. I did not regenerate the precise unpublished dual matrices behind each archived fraction. The separate rational certificates establish the headline inequalities. Numerical Gram ranges do not certify a global robust self-testing rate. I did not seek a larger-dimensional state-identification theorem, a closed form for the C-major optimum, or an exact asymptotic slope for P8.
- **Musical and historical limits.** The named theoretical works, the contemporary quantum-music literature, and the textbook rule support the comparisons stated above. The corpus search cannot exclude all equivalent prior games. Some background citations were verified bibliographically or from abstracts, with their access level shown individually. Agreement with one textbook convention does not establish historical universality. There is no drafted manuscript to inspect for additional wording, and there was no physical-device run.

Run the companion with the command below. It requires Python with NumPy, SciPy, SymPy, CVXPY, Clarabel and SCS. It needs no archive, provider, account or network. The default run includes all classifications, all 630 ranged games, rational certificates and numerical sensitivity tests. The `--quick` option skips the expensive portions.

~~~bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 python verify_qsound_v3.py
~~~
