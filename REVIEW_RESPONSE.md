# Response to the independent review

> **Later corrections.** The second review (`review2/`, `REVIEW2_RESPONSE.md`) corrected three statements made in this
> file: that placements "keep" an advantage under a spacing limit (a limit changes the game; most of the positives under
> a limit have no advantage without one), that the converse of the Fourier period statement fails (it holds), and the
> unconditional claim about the pooled confidence limit (it needs a condition). The lines below are marked.
>
> The rest of this file is left as it was written after the first review. Its counts for the ranged search and its
> list of open points are those of that time; the current ones are in `REVIEW2_RESPONSE.md` and `RESULTS.md`. Where it
> says that no reviewer has seen something, that was true then: all of it has since been examined in the second review.

The review (`review/QSound_independent_review.md`, by GPT-6.2 Astra, 4 December 2026) examined the first version of
this package. Before anything was changed, each of its findings was checked twice: with the reviewer's own script
(`review/verify_qsound_review.py`) and with separate code. Every substantive finding held. This file lists each one, how
it was confirmed, and what was changed. The last two sections say what was added beyond the review and what is still
open, including the parts that no reviewer has seen.

## Summary

| | Review's finding | Confirmed? | What was done |
|---|---|---|---|
| 1 | The finite-shot entanglement certificate can pass a product state | yes | procedure replaced (PROOFS.md P6'); game scores moved to exact binomial limits as well (P11); all verdicts recomputed |
| 2 | The ranged example loses its advantage under a standard spacing rule | yes | spacing rule added to the code; new experiment E10; a search then found placements that have an advantage under that rule (not "keep": see the note at the top) |
| 3 | The printed "upper bounds" are solver outputs and lie below achieved values | yes | wording fixed everywhere; real upper bounds added, checked in exact integer arithmetic (P10) |
| 4 | The survey narrative contradicts its own tables | yes | text corrected; counts are now generated from the tables |
| 5 | A product state is given a visibility threshold of 1.0 | yes | returns "never"; thresholds described as crossings |
| 6 | Six labels describe a different computation | yes, all six | each corrected |
| | Verdicts "correct with changes" on C3, C4, C6, C7, C8, C11, C12, C13 | yes | see the table of claims in `PLAN.md` |
| | Prior art: Samory et al., Souma, Amiot, Garnerone et al. and others | checked | credited in `PLAN.md` ("What is new and what is not") and `README.md`; no claim to a first quantum counterpoint game |
| | Scope: a short paper on the game; move or cut the rest | adopted as the recommendation | `PLAN.md` |

## The six errors

### 1. The statistical certificate

*Finding.* Entropies were estimated from the table of counts with the Miller-Madow correction, and a claim passed when
a bootstrap interval lay below the bound. A product state (voice A on one note, voice B diagonal in the Fourier basis
with one heavy and eleven rare outcomes) has W = log2 12 exactly, yet the package's own code gave the interval
(3.5706, 3.5840), entirely below 3.5850. The review reports 56 false passes in 350 trials of this stress test; its script
gives 58 of 350 here.

*Check.* Reproduced with the reviewer's script and the package's own `suite.bootstrap`: W estimate 3.570385, interval
(3.570551, 3.584029). A separate test on a 4-level product state fired only once in 200 trials, so the failure belongs
to sparse, high-dimensional tables; but one valid counterexample is enough.

*Change.* The certificate no longer estimates an entropy. It bounds each conditional entropy by the share of shots that
fall outside the outcomes the rule predicts, with exact one-sided binomial limits (the repair the review proposed;
statement and proof in PROOFS.md P6'). The numbers the review computed with this method on the archived counts were
reproduced to six decimals. The 12-tone version states its common-filter assumption. In the same spirit the game scores
no longer use a bootstrap either: they use an exact binomial calculation on the pooled wins (P11). (This sentence first
said that the pooled interval is valid whatever the success probabilities of the circuits; that needs a condition:
see the note at the top.) `suite.bootstrap`
remains only for descriptive statistics, with a warning in its documentation.

*Effect on the simulated-snapshot predictions (E7).* Certified 95% upper bounds on W, to be compared with the bound for
unentangled voices in the last column; an entry in bold is below it.

| rule state | Sherbrooke | Torino | Kingston | Boston | bound |
|---|---|---|---|---|---|
| Z4 parallel thirds | **1.490** | **1.899** | **1.086** | **0.481** | 2 |
| Z4 imperfect consonances | 2.058 | 2.234 | **1.734** | **1.389** | 2 |
| Z4 no tritone | 2.568 | 2.829 | 2.297 | **1.918** | 2 |
| Z8 third, sixth or unison | 3.914 | 4.346 | 3.898 | **2.503** | 3 |
| Z8 parallel step | 3.256 | 4.114 | 3.300 | **1.153** | 3 |
| 12-TET fifths | 4.882 | 4.695 | **3.497** | **1.667** | 3.585 |
| 12-TET consonances | 5.774 | 5.703 | 5.008 | 3.693 | 3.585 |

No decohered control is certified on any snapshot. The games: the generic game and C major with optimised angles
clear their classical bounds on all four snapshots; C major with the generic game's angles on Boston only. These are
simulations of noise models. Nothing has been run on a device.

Tests: `tests/test_statistics.py` (the bound against random distributions; coverage of the limits; a product state with
W = log2 N exactly, on which the certificate must fire in at most 5% of trials; the review's state; the pooled limit by
exact convolution; verdicts end to end).

### 2. The spacing rule

*Finding.* The ranged games order the voices and test consonance modulo the octave but let the voices be up to two
octaves apart. With the textbook outer limit of a perfect twelfth (and with a tenth, or an octave), the best written
plan for the example "lower voice C3-C4, upper voice C4-C5, both move by step" already reaches the no-signalling value:
14/21, 22/27, 24/31. No advantage of any kind remains.

*Check.* Reproduced with the package's own game constructor after adding the rule: 21, 27, 31 and 35 verticals, and
classical value equal to the no-signalling value at 12, 16 and 19 semitones. The spacing convention was read in the
source the review cites.

*Change.* `counterpoint.FirstSpecies` and `rulegame.private_note_game` take an optional largest distance, applied to
the vertical that is asked and to the vertical that is answered. E9 now says that its ranged games have no such limit,
and E10 reports the limit's effect. See "Beyond the review" for what E10 then found.

### 3. Upper bounds that were not upper bounds

*Finding.* The numbers printed as NPA upper bounds were the objective values a solver returned; for exact C major and
for the ranged game they were below the achieved values (by 1.3e-8 and 6.8e-8), which an upper bound cannot be.

*Check.* Confirmed from the result files.

*Change.* Three kinds of number are now kept apart in the code, in `RESULTS.md` and in `PROOFS.md`: achieved,
certified, and relaxation value. The review suggested "a validated dual feasible point with an outward-rounded error
allowance". That is implemented (`rulegame.certified_upper_bound`, PROOFS.md P10): the solver's dual solution is rounded
to rationals, made exactly feasible, and the bound is evaluated in integer arithmetic, with positive definiteness
checked by exact elimination. The entangled values are now bracketed:

| game | achieved | certified upper bound | width |
|---|---|---|---|
| generic diatonic game (closed form 0.8463495234) | 0.8463495234 | 0.8463495235 | 1e-11 |
| exact C major | 0.8654815265 | 0.8654815970 | 7e-8 |
| C3-C4 under C4-C5, no spacing limit | 0.7462241097 | 0.7462244389 | 3e-7 |

So "optimality of the C major value is open" becomes "the value is 0.8654815 to seven digits; a closed form is open".
Solver status is stored with each row. Warnings are no longer needed for any conclusion, and the README says why.

### 4. The survey narrative

*Finding.* Part A is 2 yes, 9 no, 1 undecided (not "ten have no advantage"); Part B is nine rule/scale specifications
on eight pitch collections; "none of the other scales" is too strong because the chromatic scale with repeated notes
is undecided; the three positives with repeated notes inherit the strategies of those without.

*Change.* All corrected in `PLAN.md`, `README.md`, the E9 docstring and `RESULTS.md`, where the counts are now computed
from the tables. The wording is "all positive variants use the diatonic collection". The repeat-enabled strategy
behind the value 0.746618 is now exported (`results/e09_adjacent_octaves_repeats_strategy.json`).

### 5. The visibility threshold of a product state

*Change.* `states.witness_threshold` returns "never" when W is not below its bound without noise (with a tolerance),
and the table calls the other entries crossings: the claim needs a larger visibility.

### 6. Labels

| Location | Change |
|---|---|
| P3, C3 | "complete blocks whose note sets are disjoint on both sides"; the counterexample (I = 0.2516, E = 0.5500) is in PROOFS.md and in the tests |
| P4, C4 | a period confines the Fourier support (the added claim that the converse fails was wrong: see the note at the top; {0, 1} in Z_12 only shows that one vanishing coefficient is not enough); "additive energy" now names sum r(d)^2 |
| E1 | "largest contiguous-cut entropy" (the 8-qubit line graph state has 4 ebits across even/odd); "distance to the minimum-KL fit", stated to be an upper bound on the smallest distance |
| E8, C13 | dynamic programming "counts all valid lines"; the two cost columns are in different units; no end-to-end speed-up shown or claimed; Kirke 2019 credited |
| README, PLAN, C12 | every mention of a device says "simulated snapshot"; what a real run would and would not show is in the future conditional |
| E7 | one resample count (300), used only for descriptive statistics; replaying archived counts is distinguished from simulating; a real run now records software versions, calibration time and submission order, and can shuffle the circuits in rounds (`--rounds`) |

## The independent mathematical checks

- **C6, growth of the voice cut.** The review supplied a proof that the entanglement between the two lines grows
  linearly. It is adopted as P8, and its two constants were recomputed here: 1.219645 and 1.226904 bits per step.
  The uniform sampler is now described as a chain with horizon-dependent transitions.
- **A shorter proof for C major.** The generic game's pair and angles already win 23.258275/27 in exact C major.
  Adopted as T9, recomputed (closed form to 3e-16), added to the circuits' analysis: the 28 generic circuits also
  score C major, at no extra cost on hardware.
- **Amiot's Fourier entropy.** E = h(k/N) + (1 - k/N) H_m, checked here on all 4094 proper subsets of Z_12 (largest
  error 3e-15). Stated in PROOFS.md and RESULTS.md, with the consequence that the entropy bounds and extremes of C5 are
  statements about a published quantity.
- **E5 wording.** The field is renamed `no_perfect_classical_plan`; the three-cue values are called achieved.
- **Musical caveats.** Spacing: E10. Spelling of intervals in non-diatonic scales: E11 confirms the review's numbers for
  harmonic minor (29 verticals become 25, classical value 23/25 equals the no-signalling value) and finds the same for
  melodic minor and harmonic major. Direct fifths, unisons, cadences: listed in `PLAN.md` for a musician's check.
- **Robustness to the question distribution.** The half-gap argument (total variation below 0.0125) is quoted in
  `PLAN.md` with credit.
- **Provenance.** That Part A was fixed in advance is a statement the archive cannot prove; the README now says so.

## Prior art

Read here before crediting (through automatic accounts of the full texts): Samory et al. 2014, Souma 2026, and the
counterpoint source for the spacing limit. Amiot 2020 was read as abstract and notes only; Favali 2020 could not be
opened, so the normalisation of the Fourier entropy rests on the review's reading and on the exact identity above.
The other references are cited for standard statements and marked "(not read in full)" in the README. Every DOI was
resolved and matched to title, first author and year.

Consequences: no claim to the first quantum game for counterpoint (Souma); "counterpoint as a game" is not new
(Samory et al.); the rule-state results P1 to P6 are presented as known results applied to musical relations; what is
claimed as apparently new is the private-note payoff derived from the rule set, its exact values, and the instance
results.

## Beyond the review

Three things were added that the review did not ask for. No reviewer has seen them.

1. **A search under the spacing limit (E10).** The review showed that one placement of the ranges loses its advantage.
   The question that follows is whether ranged games with a spacing limit ever have one. Of 210 placements
   searched, 12 have an advantage under a perfect twelfth and 17 (18 after the second review) under a major tenth
   (24 without a limit). The largest under a twelfth: lower voice E3-E4, upper voice C4-C5, 24/31 = 77.42%
   against 0.792357 = 79.24%, certified optimal within 1e-7. This is a search, reported with every
   game it covered; it shows existence, not frequency.
2. **Exactly checked upper bounds (P10)**, described under error 3.
3. **Exact binomial limits for game scores (P11)** and shuffled rounds for a hardware run.

## Still open

- A closed form for the entangled value of exact C major (the value is known to seven digits).
- Two games of the E9 survey are undecided (two octaves shared, strict rules; chromatic with repeated notes), and so are
  4 of the 630 games of the E10 search (three without a limit, one under a tenth) and 4 of the 24 declared games with a
  spacing limit (E10 Part B). In each a relaxation leaves room for an advantage and no strategy was found.
- The 12-tone certificate rests on a common-filter assumption that this package cannot remove.
- Novelty of T7 rests on two literature searches. A specialist should confirm it.
- A musician should check the rule choices.
- No hardware run exists.

## For a second look

A reviewer who wants to check only what is new since the review should look at:

- `rulegame.certified_upper_bound` and `_positive_definite_exact`: is the inequality of P10 right, is every quantity
  that enters the final bound exact, and does the moment program include every constraint it relies on?
- `experiments/e10_spacing_limit.py`: the placement E3-E4 under C4-C5 with a twelfth. Rebuild the game from the rule
  text, enumerate the classical value, and score `results/e10_best_under_twelfth_strategy.json` with the Born rule.
- `states.fano_bound`, `certified_entropy_upper`, `binomial_lower`, and their use in `suite.py` and
  `hardware/analyze_run.py`: P6' and P11, and the claim that pooling circuits with different success rates is valid.
- T9 and P8 in `PROOFS.md`.

## Added after this response was written

- E12 and section 8 of `PROOFS.md`: the diatonic game is one member of a family (any consonant and perfect interval
  classes on a cyclic scale) whose entangled value has a closed form (T12), with criteria for an advantage (C12.1,
  C12.2), forced optimal correlations (C12.3) and the circle-of-fifths reading of the diatonic optimum (C12.4).
  `qharmony/cyclic.py`, `experiments/e12_cyclic_family.py`, `tests/test_cyclic.py`, Figure 5. None of it has been
  reviewed.
- `REVIEW_PROMPT_2.md` is the brief for the second review. It covers the list above ("For a second look") and puts
  the family result first.

