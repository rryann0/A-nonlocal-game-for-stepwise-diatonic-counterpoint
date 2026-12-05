# Response to the third review

The first draft of the paper and version 5 of this package (archive SHA-256 `a15f415b...9af2`) were reviewed twice on
5 December 2026, by two reviewers who did not see each other's reports:

- **Fable**: a separate instance of Claude Fable 5.2, the model that wrote the proofs and the code. Report, scripts and
  their output in `review3/fable/`. Verdict: "Not as it stands; yes after the required changes", as a preprint
  that says what it is. Eleven required changes (R1 to R11) and fourteen optional ones (O1 to O14).
- **Astra**: GPT-6.2 Astra. Report, scripts and output in `review3/astra/`. Verdict: "post after revision". Ten
  required changes (A1 to A10 below, in the order of its report) and a number of notes.

Neither found a wrong theorem, lemma, corollary or proposition, and neither found a wrong number in a numbered
statement. Both recomputed, with code that shares nothing with the package, the generic value, the odd cycle
identities, exact C major with its three bounds, the census of 797,138 systems, the 630 ranged games and the proof
that the best placement is the best. One number of the draft was wrong: "120 different games per limit" (R5, A3).
The other required changes are to what the draft said around correct results: sentences that claimed more than the
package supports, qualifications lost in compression, credit, gaps in three proof sketches, and the account of
methods and review.

Every finding was reproduced here with the package's own code before anything was changed. All required changes are
made, and most optional ones. This file lists each finding, what was found when it was checked here, and what was
done; the last sections say what was not adopted and what is left for the author. The new checks are experiment E14
(`experiments/e14_third_review.py`, `RESULTS.md` E14) and thirteen tests (`tests/test_review3.py`);
`python -m pytest tests` now runs 114 tests and `python paper/check_numbers.py` 209 checks.

Nothing has been run on a quantum computer. All three rounds of review were done by AI models; no human specialist
has read this work.

## Where the two reviews differ

They contradict each other nowhere. Each found things the other missed.

| Point | Fable | Astra | Checked here | Outcome |
|---|---|---|---|---|
| How many different games the 210 placements hold | 116, 108 and 99 (no limit, twelfth, tenth): placements that ask the same verticals with the same winning moves are one game | the 120 are mirror classes; literal tables of one member per class leave at most 119, 119 and 95, and both voices in C3-C4 is the same table as both voices in D3-D4 | both counts reproduced exactly (E14 Part B). A third comparison that contains both (notes numbered in pitch order, unasked notes ignored) gives 115, 107 and 83 | "120" is the number of mirror classes. The draft says so and gives "at most 107 different games" under a twelfth. Every coinciding class is an exact "no", so no count of advantages changes; the 7 games with an advantage under a twelfth differ pairwise in verticals or classical value |
| "no strategy exceeds 0.8654816" and "0.7923571" | bounds confirmed; wording not questioned | false as worded: a behaviour without signalling wins 24/27 and 25/31 | the package's own exact no-signalling bounds are 24/27 and 25/31 (E14 Part D) | Astra is right. "No quantum strategy exceeds" in both places |
| Proposition 3(iii), the maximally entangled pair | argument complete; needs only what the statement says | say when the pair is held: with communication before the game one Bell pair becomes the partly entangled state | both are right: the proof is about the state that is measured, and the conversion is a standard one | Statement reworded ("strategies in which the voices measure..."), one sentence on prior communication added; PROOFS T9' gives the conversion |
| References | all DOIs resolve to the works named | the Ostrev entry has the journal's pages and the preprint's title | reproduced: the article's first page has another title (the CHSH(n) games); the registry record of its DOI carries the preprint's title, which the draft had copied | Astra is right. The preprint, which has the general result, is cited by its own title |
| The threshold of the remark after P11 | derivation right, the eight thresholds reproduced | the definition is wrong at the boundary (c = 0 qualifies for n = 100, beta = 1/2) and the code can return one count too many (n = 1, beta = alpha = 1/40) | both cases reproduced | Both are right. Definition corrected in PROOFS; the function now decides exactly when given fractions; the four thresholds are unchanged |
| Hoeffding 1956 | could not open it | read Theorem 4 with (24) and (26) in the author's technical-report version; directions and ranges as P11 uses them | the journal article was read here in full earlier, from the scan the author supplied | P11 stands; two independent readings of the theorem now agree |
| The games with leaps | not recomputed | inspected the code: 2,593,080,000 and 445,906,944 plans on the smaller side, so an integer program is used | plan counts reproduced exactly; six games in all use the integer program (E14 Part C) | Methods corrected; see A5 |
| Souma 2026 | restore the CHSH-type payoff and the missing rule-derived winning condition | name the precise difference: no referee drawing private notes and scoring moves; "without a referee" alone obscures what an EWL game has | the paper (open access) was read here through an account of its full text; both descriptions hold | Sentence rewritten; it is called the closest precedent |
| Found by one reviewer only | the extension of Proposition 2 (O1); the unbalanced referee with no advantage (O7); the biases of the best strategy (O8); the order of the work (O11) | the unqualified bounds (A1); the time of the Bell pair (A2); the threshold (A9); the Ostrev reference (A10); the general formula for unequal question probabilities | | all adopted |

## Fable's required changes

"Reproduced" means that the defect or the number was obtained here, with the package's own code, before the fix.

| # | Finding | Checked here | What was done |
|---|---|---|---|
| R1 | "The advantage is 1.4 to 2.5 percentage points" and the title of Fig. 1c leave out the one ranged game fixed in advance (0.34 points, none under a twelfth) and the other eleven placements under a twelfth (0.16 to 1.56) | reproduced: 0.3367 points as an exact score; 0.16 to 1.56 from the table of E10 | Section 6 names the games: 2.49, 1.36 and 1.82 points, then "the placement declared in advance gains 0.34 points without a limit and nothing under a twelfth"; Section 5 gives 0.34 and "the other eleven gain 0.16 to 1.56 points". Fig. 1c now shows five games, the declared placement twice (no limit: +0.3; under a twelfth: none), and is titled "The gain depends on the game" |
| R2 | "the classification ... agrees with the criteria in every case": Proposition 1 as printed decides 525,430 of the 797,138 systems and is silent on 271,708; the Introduction's "says when entanglement helps" has the same problem | reproduced exactly: 525,430 and 271,708, of which 259,272 have an advantage; 2,856 open to all criteria (E14 Part I) | The census sentence now says that 421,489 have an advantage, that no criterion is contradicted, what the printed proposition decides and what stays open. Introduction: "criteria for when entanglement helps, complete when the number of degrees is not divisible by 4". After Proposition 1: "When 4 divides n the proposition says only when there is no advantage" |
| R3 | Souma's paper is described too thinly | confirmed against the paper | See the table above. The reference carries no dagger because its full text was read, though through a tool's account of the open-access article and not line by line: an exact wording should still be checked in the paper |
| R4 | Methods and AI statement: red notes open; list of unreviewed parts incomplete and now out of date; "every finding was reproduced and fixed" not audited | the list was incomplete as he says | Methods rewritten: an accurate account of the classical calculations and of exact scores (A5), the order of the work (O11), three rounds of review with the third named as by the model that wrote the proofs, "findings reproduced, errors fixed, response files list every finding including the suggestions not adopted", "No human specialist has yet read this work". The two red notes stay: they are the author's |
| R5 | "120 different games per limit" is 116, 108 and 99 | reproduced exactly | See the table above. Corrected in the draft, `RESULTS.md`, `PLAN.md` and `results/e10_summary.json` (E10 rerun; the key is now `mirror_classes_by_limit`, with `different_games_at_most_by_limit` beside it) |
| R6 | Two lost qualifications in Section 6: the chromatic game with repeated notes is undecided; with leaps, the shared two-octave range is undecided under a twelfth | reproduced: under a twelfth and a tenth the best plan found wins 50 of 51 and 46 of 47, and the games are undecided (E14 Part C) | "none on the chromatic scale when both voices must move by a semitone"; "Without a limit on the distance there is none when the voices may leap and repeat notes"; the two undecided games are named |
| R7 | Credit: the cited papers do not contain "a tightness condition that circulant matrices meet" as a general statement | agrees with `PROOFS.md`, which had it right | Related work: bound "with a necessary and sufficient condition for the bound to be reached" (Epping et al. 2013, Tsirelson). Section 3: the real-circulant case "is a one-line check" (the 2014 paper "remarks it for many circulant matrices"), "and the proof above shows attainment directly" |
| R8 | No source for "pays for biased answers"; cite Acin, Massar and Pironio 2012 | the passage with the tilted expressions and their maximising state was read here in the paper's own text | One sentence in Section 5 with the citation; dagger on the reference, and the draft note says which passage was read |
| R9 | Gaps in the sketches of Propositions 1(iii), 2 and 3(iii) | each gap is real; `PROOFS.md` had the missing lines | Proposition 1: "since K is normal". Proposition 2: why there is an advantage, the relation (1 x B_u)\|psi> = (H_u x 1)\|psi>, B_u^2 = 1. Proposition 3: why projective measurements suffice, that a fixed answer is uncorrelated with an unbiased one, and "choices of the notes with fixed answers" in place of "patterns of fixed answers" |
| R10 | "is the odd cycle game up to a constant" and "contains": the relation is a constant and a factor, between expected scores, not between games | agrees | Abstract: "the expected score is an affine function of the score in the odd cycle game". Section 3: "an identity between expected scores, not between games: a sixth is won by three of the four moves and a fifth by one". Same correction in `PROOFS.md` C12.5, `PLAN.md` and `RESULTS.md` |
| R11 | Rule R3 does nothing in the games of Sections 2 to 5 | reproduced: 0 of 9,822 cyclic systems, 0 in exact C major, 0 of 630 ranged games; 2, 1, 1, 2 and 8 moves in the other collections (E14 Part A) | Section 2: "In this game R3 never decides a move", with the reason. Section 6: the exceptions to R3 matter "only in the survey", and "The choice that makes the game is that both voices must step, which is no rule of the species" |

## Fable's optional changes

| # | Suggestion | What was done |
|---|---|---|
| O1 | Proposition 2 holds whenever D is one pair and there is an advantage; the new case is k = n/4 | Adopted as C12.3' in `PROOFS.md`, with the proof written out and checked here, the counts reproduced (656 systems on 8 degrees, 42,708 on 12; 396,989 with C12.3) and a numerical check on two systems (E14 Part F). The draft mentions it in one sentence. Since checked by the author, Ryan Lee (December 2026) |
| O2 | The bound for unbiased strategies is attained | Adopted with numbers of this package: exact score 0.865167014011, exact bound 0.865167014383. The draft says "to nine digits" |
| O3, O4, O5 | Tighter brackets: exact C major and the best placement to eleven digits; the four placements "below 10^-6" below 2 x 10^-11; repeated notes 7 x 10^-12 | Not adopted as numbers of this package (see "Not adopted"). `PROOFS.md` P10 reports them as the reviewers' |
| O6 | The deviation of 0.45 is on a pair that is never asked; 0.35 among those asked | Reproduced (0.4525 on a seventh, 0.3523 on a fifth) and adopted |
| O7 | A referee who asks fifths 35% and sixths 15% leaves no advantage | Reproduced and certified exactly here (multipliers 28 and 9; `rulegame.unit_gram_bound_holds`); one clause in Section 6, a paragraph in `PROOFS.md`. His finding that a small imbalance keeps the advantage was not recomputed |
| O8 | "52% on B and F" is true and selective | Adopted: "Its answers are biased on every note, most on D ..., where no bias is paid for" |
| O9 | e and the odd cycle score at the entangled optimum | Adopted: e = -0.995, 0.888 |
| O10 | Nothing is known for maximally entangled states of higher dimension | Adopted as a sentence that nothing is claimed. His search was not repeated |
| O11 | Say in advance of what | Adopted: Section 5 ("declared before any game was computed") and three sentences in Methods on the order of the work, with "The archive cannot prove this order" |
| O12 | "octave", not "octave or unison"; say in Section 2 that this is one move without a cantus firmus; number the degrees alike in text and figure | Adopted; Fig. 1a now labels the degrees C to B |
| O13 | Mazzola's counterpoint model; Drmota et al. 2025; Miller and Shi's proceedings version | The first two are cited with daggers (records and the publisher's description only). Miller and Shi stays an arXiv citation: its arXiv record names no journal and no registry record of a proceedings version was found |
| O14 | Rename the column `measured` in the E7 tables; correct the two phrases at their sources; Hoeffding "read in full" | Column renamed to `simulated` and E7 re-analysed; phrases corrected. The statement about Hoeffding stands: the scanned article was read here in full |

## Astra's required changes

| # | Finding | Checked here | What was done |
|---|---|---|---|
| A1 | Specify "quantum strategy" in both upper bounds | reproduced (see the first table) | Done in both places and in `PROOFS.md`, `RESULTS.md` |
| A2 | Proposition 3(iii): identify the state at the time of the questions; add the two facts of the mask argument; the 2^14 are masks | agrees | Done (see the first table and R9) |
| A3 | Name the equivalence relation behind each census; distinguish the shortcut tests from enumeration | reproduced: 119, 119, 95; 314 and 182 up to translations of the interval labels; 1,488 and 1,368 open to the shortcuts | Seven degrees: "labellings that differ by a rotation of the interval labels (a renaming of the upper voice's notes) as one game". Ranges: mirror classes, and at most 107 games. The census sentence separates what the criteria decide from the exact classical values |
| A4 | Abstract and Sections 1, 2, 6: name the model and the denominators; the fifths ordering belongs to the diatonic case; tritones; which examples supply "1.4 to 2.5" | agrees; 421,489 of 797,138 reproduced | Abstract opens with the question, says "one move of two-voice, note-against-note counterpoint", "At the diatonic optimum", and "Most variants have none: 22 of the 30 games surveyed, and 194 of 210 placements ...". Section 2 says there is no cantus firmus and that both voices must step. Section 6: "so is the tritone once intervals are exact (the generic game counts B-F as a fifth)". For the range see R1 |
| A5 | Methods overgeneralise: some classical values come from an integer program; the general enumerator sums floating weights; brackets do not exist for every game; the leader's side of the "largest gain" comparison used a floating tolerance | reproduced: plan counts as he gives them; six games use the integer program | New routine `classical_wins_exact` counts in integers: all 630 games of the search and 48 of the 54 survey games recounted, no difference. The six others are the shared range C3-C5 with leaps: one has a plan that wins every round (checked by scoring it), five are reported as undecided, so no verdict rests on the solver. New routine `exact_strategy_value` scores a strategy with rational entries in exact fractions after exact positivity tests: every stored strategy is confirmed (smallest exact gain 3.6e-06 of a win), and the three leader comparisons are now between fractions (1.7595773 against 1/58, 1.8163378 against 1/58, 1.3547058 against 1/74, in points). Methods no longer claims a bracket for every game |
| A6 | Odd cycle paragraph and Table 2: the question law; an affine rescaling of the expected score; "parallel octaves allowed" removes the octave from P for both rules; distance two is never asked | agrees with Cleve et al., Section 3.2, read here earlier | "each of these 2n ordered pairs equally often"; "(the octave counted as imperfect, P = {4})"; caption of Table 2: "'Allowed' means that the interval is counted as imperfect"; "a pair that the odd cycle referee never asks and that an alternating colouring would colour alike" |
| A7 | The visibilities are for white noise with the displayed measurements; not a device-independent requirement | agrees | "If the pair is mixed with white noise and the measurements are kept, an advantage remains above a visibility of about 0.887"; Section 6: "These are not thresholds for a device-independent test" |
| A8 | Proposition 2 sketch; domain and normalisation in Section 7 | agrees | See R9. Section 7: "0 < \|S\| < N" and "normalised to sum to one" |
| A9 | The threshold of the remark after P11 at its boundary | both cases reproduced | See the first table. Test: `test_threshold_of_the_remark_after_p11_at_its_boundary` |
| A10 | Make the draft verifiable: repository and revision, the author's own account, review chronology, "every finding ... fixed", the red notes, the daggers, the Ostrev reference | Ostrev reproduced | Chronology, wording and reference corrected. The repository address, the author's account and the reading of the daggered references cannot be done by editing; they are listed below |

Astra's notes that led to changes: rounded decimals now carry an approximation sign; norm bars in Proposition 1;
"27 Pr[win] is the expectation of this expression" in Proposition 3(ii); Samory et al.: "the model they study has no
players with private information and no payoff"; the in-figure phrases of Fig. 2a ("the same direction pays",
"opposite directions pay") and the voice named in Fig. 2c; "best entangled strategy known" for the open markers of
Fig. 1c; written plans span the no-signalling behaviours affinely, not convexly (`PROOFS.md`, `RESULTS.md`);
"within 0.001 of the optimum" instead of "0.001 short"; a real profile needs a scale and an offset (`PROOFS.md`,
Scope); the general single-voice coefficients for unequal question probabilities (`PROOFS.md`, Other referees); the
table of E12 Part C printed 0.8464 for 0.846350 by rounding twice, and now prints six digits; E8 is named a separate
companion experiment in `PLAN.md`.

## Not adopted

- **The reviewers' tighter certificates** (O3, O4, O5 and the corresponding lines of Astra's report). The draft keeps
  "no quantum strategy exceeds 0.8654816" and "0.7923571", "below 10^-6" and "less than 4 x 10^-8", which are what
  this package's own certificates show. The reviewers' sharper numbers are theirs, are valid as far as their own
  exact checks go, and are reported as theirs in `PROOFS.md` P10. Nothing in the paper needs the extra digits.
- **Astra's suggestion to move the C-under-E example into the abstract or Section 2.** Left where it is, at the start
  of the section on exact C major.
- **Astra's suggestion to store the rational certificates.** They are recomputed and rechecked whenever a script
  runs; a stored certificate would need a reader of its own.
- **Bamps and Pironio 2015** as a second source on tilted inequalities: listed in `README.md`, not cited.
- **A page limit.** The changes that both reviews required made the draft longer: it is now seven pages, six of text
  and one of methods and references. Both reports end with the same advice for a four-page venue, and `PLAN.md`
  (decision 13) records it; no cut was made here.

Not recomputed here: Fable's search over maximally entangled states of local dimension 3 to 8, his statement on
small imbalances of the referee, and either reviewer's tighter certificates. The reviewers' scripts were read, not
run: every reproduction above uses this package's code.

## New in this version

| What | Where | How it was checked |
|---|---|---|
| C12.3': forced correlations at the quarter frequency whenever there is an advantage (found by Fable) | `PROOFS.md` section 8 | proof written out here; counts by enumeration; two numerical examples. Since checked by the author, Ryan Lee (December 2026) |
| An unbalanced referee can leave no advantage: 17/20 for plans and for quantum strategies (found by Fable) | `PROOFS.md`, Other referees; Section 6 of the draft | enumeration in fractions; exact first-level bound |
| Exact scores for explicit strategies; integer counts for written plans | `qharmony/rulegame.py`; E10, E14 | 53 stored strategies and the games quoted in the draft; 678 games recounted |
| At most 115, 107 and 83 different games among the 210 placements | E10 Part C, E14 Part B | name-free signatures; both reviewers' counts reproduced |
| The bound for unbiased strategies in exact C major is attained to nine digits | `PROOFS.md` T9'; E14 Part D | exact score against an exact bound |
| What Proposition 1 as printed decides: 525,430 of 797,138 systems | E14 Part I | from the exact census |

## What is left for the author

1. The two red notes in the draft: the repository address, with an identifiable revision, and his own account of
   what he designed, read, checked or changed. Both reviewers say the second has to be his and true in detail.
2. Two human readings before posting, which both reviewers ask for and no further AI review replaces: a reader in
   quantum information for Sections 3 and 4 and for novelty, and a counterpoint teacher for Section 2 and the rule
   choices. C12.3' has since been checked by the author, Ryan Lee (December 2026).
3. The references marked with a dagger, to be read before submission.
4. The preprint server's current rules on endorsement and on AI-generated text.
5. Whether seven pages are acceptable where the paper is going, and if not, which cut to make.
6. Wherever the committed topic is described: the paper covers "entanglement as a model for harmonic
   relationships" and contains no quantum algorithm. Both reviewers say that the "No algorithm" paragraph should stay.

A fourth review by an AI model is not recommended. Three rounds have stopped finding errors in the mathematics, and
one of the two reviewers of the second and third rounds is the model that wrote the proofs.
