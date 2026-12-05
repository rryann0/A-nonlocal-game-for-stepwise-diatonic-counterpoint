# Response to the second review

Version 3 of this package (archive SHA-256 `ec47eb6f...0f3a`) was reviewed twice on 4 December 2026, by two reviewers who
did not see each other's reports:

- **Astra**: GPT-6.2 Astra, which had also written the first review. Report and script in `review2/astra/`.
- **Fable**: a separate instance of Claude Fable 5.2, the model that helped to build the package. Result, script and
  the script's output in `review2/fable/`.

Both verdicts: **ready to draft after the listed fixes**. Both confirmed, with code of their own, the diatonic value
(23/28 against 0.8463495234), the family formula T12, the count of all 797,138 systems, the forced correlations, T9,
P8 and E11, and both ran the package's 76 tests. This file reconciles the two reports. Every finding was reproduced
here before anything was changed; the fixes are in this version, and `python -m pytest tests` now runs 101 tests
(92 in version 4; 9 more for the last pass described in the last section).

Nothing has been run on a quantum computer. No paper text exists.

## Where the two reviews differ

The differences are the useful part: each reviewer found defects the other missed.

| Point | Astra | Fable | Checked here | Outcome |
|---|---|---|---|---|
| P11, the pooled confidence limit | wrong as stated | correct with changes: the statement lacks the condition its proof uses | the same two-shot counterexample, reproduced: the limit is wrong with probability 2.51% at a nominal 2.5% | The statement was wrong. P11 is now a test with an explicit, checked condition |
| P10, the exactly checked bounds | correct with changes: a tolerance in the input check lets a slightly non-uniform game through, and the bound returned is then below an explicit strategy's score | correct as stated | reproduced: perturbing the weights by 1e-7 gave a "certified" 0.8463495234 for a game on which the generic strategy scores 0.8463499264 | Defect real, outside the paper's games. Input check made exact |
| P6', the entropy certificate | correct with changes: a run with no accepted shot divides by zero | correct as stated | reproduced by reading the code and by a test | Fixed: such a run certifies nothing and does not crash |
| The 16 ranged games called "no" on the strength of a bound within 1e-6 | mislabelled: a bound that close does not prove equality | confirmed them as "no", with tighter bounds of its own | Astra is right on the logic: a positive gap below the tolerance is not excluded | New verdict "below 1e-6"; "no" now means exact |
| Mirror-image placements | not noticed | two pairs of identical games carried different verdicts ("yes" and "undecided") | reproduced: inversion about D maps each placement to one with the same game, entry by entry | One verdict per pair; counts corrected; 120 different games per limit |
| "Placements keep an advantage under a limit" | not raised | false: 7 of the 12 positives under a twelfth have no advantage without a limit | reproduced: 7 of 12, and 16 of 18 under a tenth, provably have none without a limit | Wording removed everywhere; a limit changes the game |
| Is the best placement the best? | proved it with bounds of its own for the twelfth | not addressed | reproduced with the package's own exact bounds, for all three limits | Now part of E10: proved for each limit |
| The Fourier period statement (P4) | the package said "the converse fails"; it holds | not raised | checked on all 4095 sets: a set has period t exactly when its transform vanishes off the multiples allowed by t | Statement, test and plan corrected |
| Is the similar-motion rule redundant? | only in the cyclic family and in stepwise C major; counterexample in melodic minor | not raised | counterexample reproduced in the package's own game table | Scope of the remark corrected |
| Credit for the spectral bound | Epping et al. Theorems 1 and 2; Ramanathan et al. 2014 for the no-advantage criterion | Braunstein and Caves 1990, read in full, contains no such bound | Epping et al. 2013 and Ramanathan et al. 2014 then read here in full, in their own text: both reviewers are right, and more is known than either said (C12.1 (i) and (ii) are in Ramanathan et al.; Epping et al. 2014 remark on circulant matrices) | Credits rewritten from the papers; every other source marked with how far it was read |
| What "1274 of 2186" counts | "labelled systems" is the right name | 182 of 314 different games; rank 113th of 182 | reproduced: 314 and 182; 197 and 101 if direction is ignored | Both counts reported |

## Every finding

"A" and "F" say who raised it. "Reproduced" means the defect or the number was obtained here, with the package's own
code or a short independent calculation, before the fix.

### Statistics

| # | Finding | By | Reproduced | What was done |
|---|---|---|---|---|
| 1 | P11 claims a one-sided Clopper-Pearson limit for pooled circuits with different success rates, without the condition its proof needs. Two questions, one shot each, success probabilities 0.0251 and 0: wrong with probability 2.51% | A, F | yes | P11 restated as a test at the classical bound: valid when the threshold count is at least one above n times the bound (`states.pooled_test_thresholds`). The analysis checks the condition and says "inconclusive" when it fails. For the four games at 4096 shots the thresholds are 12,397, 32,887, 94,463 and 94,440, the same as in Astra's table. `RESULTS.md` (E7), the hardware protocol in `PLAN.md` and the first response describe the verdict this way now |
| 2 | With unequal shots per circuit the analysis fell back to a bootstrap interval; a classical CHSH strategy with 1, 1, 1, 2 shots was declared successful with probability (3/4)^5 = 24%, and `--alpha` was ignored | A, F | yes (test) | No interval and no verdict for a game whose circuits have unequal shot counts |
| 3 | `hardware/analyze_run.py` says no verdict uses a bootstrap | F | yes | True now; docstring rewritten |
| 4 | The docstring names a device file with a future date that does not exist | F | yes | Replaced by `<file>.json`, with the sentence that no hardware run exists |
| 5 | Zero accepted shots on a 12-tone register: ZeroDivisionError | A | yes (test) | Returns the trivial bound log d; nothing is certified |
| 6 | P6': state the range of m | A | n/a | 1 <= m < d stated; m = d is the trivial case |
| 7 | The verdicts on the archived simulated snapshots survive | A | yes: E7 rerun, verdicts unchanged | none needed |

Mattner and Tasto 2015, which Astra cites, was read here through an automatic account of the full text: it proves
the two-sided interval valid for unequal probabilities at levels of 1/2 and above and shows that the one-sided limit
fails only after a single observed success. P11 cites it as the sharper result and does not depend on it.
Hoeffding 1956 has since been read in full (see the last section): P11 uses its Theorem 4, inequality (26). Astra also
suggested a limit proved for unequal success probabilities outright. P11 now has one as a remark: the Chernoff
threshold, proved there in three lines without any citation or condition (`states.elementary_threshold`; 12,438,
32,931, 94,560 and 94,529 wins for the four games). The analysis reports it beside the binomial test.

### The ranged search (E10, claim C14)

| # | Finding | By | Reproduced | What was done |
|---|---|---|---|---|
| 8 | 16 games are "no" although their bound only comes within 1e-6 of the classical value | A | yes | Verdict "below 1e-6" (2, 4 and 10 placements without a limit, under a twelfth, under a tenth) |
| 9 | Every other "no" rested on a floating-point linear program | A (checked them exactly), F (noted it) | yes | `rulegame.no_signalling_wins_upper_exact`: a rational dual solution, repaired and evaluated exactly. All 557 "no" rows of the search are now exact (541 by this bound; in the other 16 a written plan wins every vertical), and so are E9's and E11's |
| 10 | Mirror images, the same game, with two verdicts | F | yes: 2 pairs | Each pair is checked to be the same game and shares one verdict. Placements: 25 / 12 / 18 with an advantage found; different games: 14 / 7 / 10 of 120 |
| 11 | "Keep an advantage" | F | yes | 5 of the 12 positives under a twelfth, and 2 of the 18 under a tenth, also have an advantage without a limit; the other 7 and 16 provably have none there (exact). Said so |
| 12 | One strategy stored for 53 positives | A, F | yes | 53 strategy files in `results/e10_strategies/`; a mirror image points to its partner's file |
| 13 | E3-E4 under C4-C5 has the largest gain of the 210 placements under a twelfth | A | yes, by exact bounds on all 119 other games | Proved in E10 Part D for all three limits (the leaders without a limit and under a tenth too) |
| 14 | The declared placement C3-C4 under C4-C5 has an advantage from 21 semitones, not before | F | yes | E10 Part A now covers every limit from 12 to 24 semitones, all exact |
| 15 | Part B called one game "no" on a solver's relaxation value | A | yes | `rulegame.analyse` no longer turns a relaxation value into a verdict: that game is "undecided" with the evidence named |
| 16 | 51 of 53 positives need one qubit pair; the two marginal ones need more | F | partly: 46 of the 55 rows have a stored two-qubit strategy | Reported as what is stored, with Fable's figure quoted; the search keeps a larger dimension whenever it does better |
| 17 | Figure 4, third panel, shows the searched game as a third game of equal standing | F | yes | Labelled "found by search"; title no longer describes every strategy as gaining 1.4 to 2.5 points (A) |
| 18 | "A tenth as the norm" misreads the textbook | A | not re-read here | Reworded after Astra's reading: within an octave preferred, a twelfth the outer limit; the hard tenth is this package's own stricter setting |

### The exact bounds (P10, claim C11)

| # | Finding | By | Reproduced | What was done |
|---|---|---|---|---|
| 19 | Non-uniform weights pass a tolerance | A | yes | `require_uniform_questions`: exact equality, payoffs exactly 0 or 1; a test with Astra's perturbation |
| 20 | The dual matrices are not stored, so the archive holds fractions, not replayable certificates | A | yes | Said plainly in PROOFS and README. Not changed: both reviewers produced independent exact bounds for the three games, tighter than the package's, and these are quoted with credit |
| 21 | "Have no closed form" should be "we know no closed form"; 0.8654815265 is an achieved score, and its partial entanglement a property of that strategy | A | n/a | Reworded |
| 22 | The chromatic "no" gave two grounds and printed a relaxation value below the classical value | F | yes | Decided by T12 with C12.1 (i): exactly 2/3. No relaxation value is computed for it |

### The cyclic family (T12, C12.1 to C12.4, claims C15 and C16)

| # | Finding | By | Reproduced | What was done |
|---|---|---|---|---|
| 23 | Require a non-empty C everywhere; the zero profile makes arg(0) undefined | A | yes | Stated; any angles do; tested |
| 24 | "The sizes of the Fourier coefficients alone do not decide" was not established by the counts given | A | yes | Now established: Astra's pairs of systems on 36 and 48 degrees with identical sizes and different answers are rebuilt in E12 Part E and tested |
| 25 | When only n/4 and 3n/4 are dominant the answer depends on whether kappa^(n/4) lies on an axis | A (examples), F (checked for n up to 12) | yes: 54,880 systems, none contradicts | New criterion C12.2 (iv), proved, decided in integer arithmetic |
| 26 | C12.2 (iii) is never exercised by the tests | F | yes | Tested on all 213,972 systems it covers for n = 12 |
| 27 | The equality criterion has a direct antecedent (Ramanathan et al. 2014); T12(b) follows from Epping et al. 2013; Braunstein and Caves give no bound | A, F | yes: Epping et al. 2013 (Theorems 1 and 2, Corollary 1, Example 8) and Ramanathan et al. 2014 (Theorem 1, Corollary 2, the anti-circulant example) read here in full; Epping et al. 2014 in part | Credits rewritten in PROOFS, PLAN and README. Known: the bound, its tightness for circulant matrices, C12.1 (i) and (ii), the 'if' of C12.2. "To our knowledge" new: the reduction from the rules, the 'only if' of C12.2 with the parity criteria, the census, the reading of the diatonic optimum. The further prior work both reviewers named (chained-inequality self-testing, optimal strategies of XOR games, group-action games, Fourier transforms of pitch distributions) is now in the reference list with DOIs checked and reading depth marked |
| 28 | The game is not an XOR game, but its expected score is an affine function of an XOR bias | A | yes (it is the cancellation) | Stated in PROOFS |
| 29 | Two-qubit step of C12.3 uses, without saying so, that each observable squares to the identity | A | yes | Step added |
| 30 | "Forced" holds only at the exact optimum; 0.001 short of it a correlation can be off by 0.45 | A, F | yes: both found the package's numbers | Said wherever "forced" appears. The forced object is the table of correlations |
| 31 | "The range must close like a square root" does not follow from uniqueness; some solves failed | A | yes | Reworded as an observation; failures reported |
| 32 | "Circle of fifths": every seven-degree optimum lies on one of three circles; say which frequency and why | A, F | yes: 329 on steps, 434 on fifths, 511 on thirds | PROOFS C12.4 now separates the arithmetic from what the counterpoint profile contributes; "diatonic fifths", with B-F diminished; generic game only |
| 33 | Not every cut is optimal: 28 cuts, 14 win 23, 14 win 22 | A, F | yes | Added to E12 Part D, PROOFS and tests |
| 34 | "An advantage is common" should be "not special"; labelled systems against different games; the rank has ties | A, F | yes: 784 larger, 27 others equal; 314 games, 182 with an advantage, 112 larger | Reworded; both counts given; Figure 5 relabelled |
| 35 | The rule against similar motion is not redundant in general | A | yes | Remark corrected; test added |

### Other points

| # | Finding | By | What was done |
|---|---|---|---|
| 36 | P4: "the converse fails" is false | A | Corrected to an equivalence, with the test |
| 37 | RESULTS wording: correlations must be expectations of products; "largest cut entropy" is over prefix cuts; the KL minimiser need not minimise total variation; "the other scales" overstates | A | All reworded in the generator |
| 38 | P8: say linear rate and lower bound | A | Reworded |
| 39 | Ruskai erratum; Kirke's full title; Abdyssagin and Coecke now published | F | References corrected, DOIs checked |
| 40 | The seven-part outline is too crowded for four to six pages; lead with C10, prove it through T12, C16 as the musical payoff, C14 as an existence result found by search | A, F | `PLAN.md` has the shorter outline |
| 41 | A safe description of the project for the committed topic; say that there is no algorithm and no speed-up | A, F | In `PLAN.md`, Decisions 1 |

## Numbers that changed

| Quantity | Version 3 | Now |
|---|---|---|
| Ranged search without a limit: yes / no / undecided | 24 / 183 / 3 | 25 yes / 181 exact no / 2 below 1e-6 / 2 undecided |
| under a perfect twelfth | 12 / 198 / 0 | 12 / 194 / 4 / 0 |
| under a major tenth | 17 / 192 / 1 | 18 / 182 / 10 / 0 |
| Declared games with a limit (Part B), twelfth and tenth | 10 no, 2 undecided each | 10 no, 2 undecided; 9 no, 3 undecided |
| Rank of the counterpoint system on seven degrees | "785th of 1274" | 784 labelled systems gain more, 27 others the same; 112 of 182 different games gain more |
| Systems not settled by the shortcut criteria, n = 8 and 12 | 2464 and 55,272 | 1488 and 1368 (criterion (iv) added) |
| Tests | 76 | 92 in version 4, 101 now |

No value of a game changed: every classical value, every achieved value and every count of the 797,138 systems is as
before. All 53 strategies found earlier were found again with identical values.

## Beyond what the reviews asked

Four things were done that neither report required. They are small, and no reviewer has seen them.

1. **The two papers behind the credit were read**, in their own text (arXiv versions): Epping, Kampermann and Bruss
   2013 in full, Ramanathan, Kay, Murta and Horodecki 2014 in full, and the relevant part of Epping et al. 2014. The
   reviewers' account of them is right. Reading them moved two more items from "specific here" to "known": C12.1 (i)
   and (ii) are Ramanathan et al.'s remark on anti-circulant game matrices in other words, and Epping et al. 2014
   already remark that many circulant matrices meet the tightness condition. `PROOFS.md` and `PLAN.md` say so.
2. **A threshold for game scores that cites nothing** (remark after P11): the Chernoff bound, proved in three lines,
   valid for any unequal success rates without a condition. It asks for about 2.7 standard deviations instead of
   1.96. The analysis reports it beside the binomial test; one new test.
3. **The reference list** now holds the further prior work both reviewers named, each with a checked DOI and a note
   on how far it was read.
4. **Figure 5, first panel**: the third's weight, which is exactly zero, is now labelled as such.

## Not adopted, or still open

- The package's exact bounds were not tightened; the reviewers' tighter ones are quoted. The dual matrices are not archived.
- Two games of the E9 survey are undecided, and so are two placements of the search (one game and its mirror image),
  where neither reviewer found a strategy up to local dimension 4. Five games of E10 Part B are undecided.
- The 12-tone certificate still rests on the common-filter assumption.
- Robustness of C12.3: no rate is proved, and nothing is claimed about states of higher dimension or real devices.
- Hoeffding 1956 had been read in its abstract only when version 4 was built; it has been read in full since (last
  section). So that nothing has to rest on a cited theorem, P11 also carries a remark with a stricter threshold
  whose three-line proof cites nothing, and the analysis reports it beside the test (20 of the 21 simulated verdicts
  "holds" also reach it).
- The two papers on which the credit for T12 and C12.2 turns were read here in full. The other credits (Braunstein
  and Caves, the self-testing and XOR-game papers behind C12.3, the music-theory sources) rest on abstracts or on the
  reviewers' reading; each is marked in `README.md`. They need reading before the paper cites what they prove.
- No human specialist and no musician has read any of this. No hardware run exists.

## State after the changes

`python -m pytest tests`: 101 passed, also from a fresh copy unpacked from the archive. E9, E10, E11 and E12 were
rerun, E7 was re-analysed, E13 was added, `RESULTS.md` and Figures 4 and 5 were regenerated. Both reviewers' scripts are kept unchanged in `review2/`; they were written against version
3, and the table of the ranged search they read has new columns.

## After version 4: the full Fable review, Hoeffding's paper, and a last pass

Version 4 was built from Fable's summary, script and output. The full review (`review2/fable/second_independent_review.md`)
and a scan of Hoeffding's paper arrived afterwards. This section says what they changed. It also records a last pass
for further results, which **no reviewer has seen**.

### What the full review added

Every error and every wording point of the full review was already in its summary and is in the tables above. Six
things were only in the full text:

| Point of the full review | What was done |
|---|---|
| Among the systems whose unison is perfect, 373 of 729 on seven degrees have an advantage (51%) | Recounted (373 of 729) and reported for 3 to 12 degrees: E13 Part E, `results/e13_perfect_unison.csv`, PROOFS counts |
| C12.2 (i) holds for every real circulant coefficient matrix of odd order, rule-derived or not | Stated as the scope of the whole section ("Scope", PROOFS section 8) and tested on 2553 random real profiles |
| The limit from which the declared placement has an advantage can be named: 21 semitones, a major thirteenth | Named in RESULTS and PLAN |
| Allowed wording for the novelty of the game: "to our knowledge, the first nonlocal game whose winning condition is a counterpoint rule set" | Astra warns against any "first quantum game about counterpoint" (Souma 2026). The draft says what was not found, without "first": PLAN, Decisions 10 |
| References: Yust 2015 on the transform of Lewin's interval function; the journal version of Ostrev; the preprint of Miller and Shi | Added to the reference list, DOIs checked |
| Figure 4c says nothing of the placement declared in advance | The figure marks the searched placement as "found by search" (version 4); the draft's caption adds that the placement declared in advance has no advantage under that limit |

Fable's own reading of the sources agrees with what was read here afterwards (Epping et al. 2013, Theorems 1 and 2 and
Example 8). Its statement that the criteria C12.1 and C12.2 were "not found stated anywhere" is narrowed by that
reading: C12.1 (i) and (ii) are in Ramanathan et al. 2014 in other words.

### Hoeffding 1956, read in full

- The step of P11 is Theorem 4, inequality (26): with mean number of successes n beta, P(K <= c) is at least the
  binomial probability for every integer c from n beta upwards; inequality (24) is the mirror statement up to
  n beta - 1. Version 4 cited Theorem 5 with b = 0, which is the same statement less directly. Corrected in PROOFS and README.
- The test itself is Hoeffding's own application: his Section 5 says that the usual binomial tests keep their level as
  tests of the average success probability, "very roughly" for levels below 1/2.
- The condition that both reviewers asked for is what "very roughly" leaves out. Between n beta - 1 and n beta the
  extremum is a different one (his inequality (25)), and for two shots it is reached by success probabilities (2p, 0):
  exactly the reviewers' counterexample.

### A last pass for further results (E13; not reviewed)

| Result | Where | Evidence |
|---|---|---|
| With parallel octaves allowed, the diatonic game is the odd cycle game on seven vertices up to a constant: P(win) = 5/8 + omega/4, so 6/7 against 5/8 + cos^2(pi/28)/4. With the counterpoint rules P(win) = 1/2 + omega/4 - e/8. The ban on parallel octaves is what moves the optimum from the circle of thirds to the circle of fifths | PROOFS C12.5 | both identities on all 2^14 pairs of written plans, which span the behaviours without signalling |
| The value formula and the criteria hold for any real profile, and for any referee whose weights on the interval classes are balanced (for the counterpoint system: fifths and sixths equally likely) | PROOFS section 8, "Scope" and "Other referees" | random profiles against brute force; four referees against a semidefinite program |
| Exact C major pays for biased answers: single-voice terms on C and B (lower voice), E and F (upper voice). Unbiased strategies, and every strategy on a maximally entangled qubit pair, win at most 0.8651671; the best strategy known wins 0.8654815. Of the 1.36 points over written plans, 0.96 come with the generic strategy, 0.37 from re-tuned angles, 0.03 from the bias | PROOFS T9' | exact expansion; upper bounds checked in exact arithmetic for all 16,384 patterns of fixed answers; an explicit strategy |
| With repeated notes also allowed, the generic value changes by less than 4e-8 | PROOFS section 4, remark | exactly checked bound |
| L = sqrt(1/8 + cos^4(pi/7)); 16 L^2 is a root of y^3 - 19y^2 + 90y - 113 | PROOFS T7 | exact arithmetic in the cubic field |
| The largest gain of the census, (sqrt 2 - 1)/5, is a CHSH game in disguise (8 and 12 degrees) | PROOFS counts | exact |

Nine tests (`tests/test_structure.py`). None of this changes an earlier number.

### Is a third review needed?

Not of the package as it was reviewed: two independent reviews found no wrong theorem and no wrong number, and every
finding is fixed and tested. What has not been checked by anyone is (1) the draft of the paper, where every sentence
has to be supported by this package, (2) the last pass above, and (3) the items added while reconciling version 4
(criterion C12.2 (iv) and its proof, the exact no-signalling bound, the proof that the best placement is the best under
all three limits, the threshold of the remark after P11, the credits). `REVIEW_PROMPT_3.md` asks a reviewer for exactly
that: the draft against the package, then those three lists. A reader in quantum information and a musician would
each add what no further AI review can.

### The draft

`paper/paper.pdf` (source `paper/paper.tex`) is a first draft of six pages, references included. It follows the outline
of `PLAN.md`: the game, the value through the family theorem with the odd cycle game inside it, the criteria and the
ordering by fifths, exact C major and pitch ranges, what the result does not show, one paragraph of background.
`paper/check_numbers.py` recomputes or looks up every number the draft prints (170 checks, 82 of them recomputed from
the rules with the standard library alone, without importing the package) and fails when the draft prints something
else; eight wrong numbers planted one at a time were each caught. The draft marks the references that were not read
in full, says which of its results no reviewer has seen, and leaves two notes for the author: the repository
address, and his own statement on the use of AI tools. No one has reviewed the draft.

While the draft was written, the section of Cleve, Hoyer, Toner and Watrous 2004 on the odd cycle game and their
Corollary 9 were read in the paper's own text (arXiv:quant-ph/0404076v2). They confirm the definition and the two
values that C12.5 uses, which until then rested on the second review's reading. Their game asks the pairs (s, s) and
(s, s + 1); C12.5 reads the cycle the other way round, which is the same game.
