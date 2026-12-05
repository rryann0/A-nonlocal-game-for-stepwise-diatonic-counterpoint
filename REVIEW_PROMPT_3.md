# Brief for a third review: the draft against the package

You are asked to review a six-page draft, `paper/paper.pdf` (source `paper/paper.tex`), against the package that
is supposed to support it. The author is Ryan Lee, a high-school senior working independently. The package has had
two rounds of independent review (`review/`, `review2/`; what was found and what was done about it is in
`REVIEW_RESPONSE.md` and `REVIEW2_RESPONSE.md`). The draft has had none. Please do not review the whole package
again. Review the draft, and the three kinds of material listed below that no reviewer has seen.

Nothing in this work was run on a quantum computer. If any sentence, caption or file name suggests otherwise, that
is a finding.

## What you have

- `paper/paper.pdf`, `paper/paper.tex`: the draft. Two red notes in it are for the author (the repository address
  and his own statement about the use of AI tools). A dagger in the reference list marks a source that was not read
  in full while the draft was prepared.
- `paper/check_numbers.py`: recomputes or looks up every number in the draft and fails if the draft prints
  something else (`python paper/check_numbers.py`, a few seconds, standard library only: 170 checks, 82 of them
  recomputed from the rules without importing the package).
- `PROOFS.md` (statements and proofs), `RESULTS.md` (every table), `PLAN.md` (claims C1 to C17 with the evidence
  for each, the credits, the rule choices), `README.md` (how to reproduce, the reference list with what was read).
- The code: `qharmony/`, `experiments/`, `tests/` (`python -m pytest -q tests`: 101 tests, three to four minutes).

## What no reviewer has seen

1. **The draft itself.**
2. **The last pass** (claim C17 in `PLAN.md`; experiment E13; `tests/test_structure.py`):
   - C12.5: with parallel octaves allowed the game is the odd cycle game on seven vertices up to a constant,
     P(win) = 5/8 + omega/4, and with the counterpoint rules P(win) = 1/2 + omega/4 - e/8;
   - T9': in exact C major the single-voice terms do not cancel; unbiased strategies, and every strategy on a
     maximally entangled pair of qubits, win at most 0.8651671; the best strategy known wins 0.8654815;
   - the remarks "Scope" (any real profile), "Other referees" (question weights) and "Repeated notes";
   - the exact form L = sqrt(1/8 + cos^4(pi/7)); the count of systems whose unison is perfect (373 of 729); the
     largest gain of the census.
3. **What was added while answering the second review**, which its reviewers therefore did not see: the proof of
   C12.2 (iv); the exact no-signalling bounds of E10; the proof that the best placement is the best of the search
   for all three limits; the remark after P11 (a threshold from the Chernoff bound, `states.elementary_threshold`);
   the credits as rewritten from the papers themselves (Epping, Kampermann and Bruss 2013 and 2014; Ramanathan,
   Kay, Murta and Horodecki 2014; Supic et al. 2016; Hoeffding 1956, Theorem 4, inequalities (24) and (26)).

## What to do

**A. The draft against the package.** For every statement in the draft, find its counterpart in `PROOFS.md` or
`RESULTS.md` and say whether the draft claims the same thing, less, or more. The draft compresses; these are the
places where compression could have changed a claim:

- Theorem 1 and its proof (PROOFS.md T12): the hypotheses n >= 3 and C non-empty, the case of a zero profile;
- Proposition 1 (C12.1 and C12.2 (i), (ii)); the draft sends n divisible by 4 to a supplement;
- Proposition 2 and its sketch (C12.3), and the sentence about a strategy 0.001 short of the optimum;
- the paragraph on the ordering by fifths (C12.4), in particular what is proved and what is enumerated;
- Proposition 3 and its sketch (T9, T9'), and the sentences that follow it;
- the two paragraphs on pitch ranges (E9 Part E, E10), in particular "provably", "no strategy exceeds" and the
  account of what was fixed in advance and what was found by search;
- Section 6, sentence by sentence (E9, E11, E13 Part D);
- the abstract and the introduction: does any sentence promise more than the body delivers?

Run `paper/check_numbers.py`, then trace at least ten numbers of your own choice by hand to their source, and say
which.

**B. The proofs as printed.** Read Lemma 1, Theorem 1, Corollary 1, Propositions 1 to 3 as a referee would, without
the package. Is each proof or sketch correct, and is each gap one that a reader can close? Name any step you could
not follow.

**C. The unreviewed mathematics, checked with your own code.** Do not rely on the package's routines for this.

- C12.5: both identities on all 2^14 pairs of written plans; the values 6/7 and 5/8 + cos^2(pi/28)/4.
- T9': the expansion of the number of wins in exact C major; a bound of your own on strategies with unbiased
  answers; the argument that a strategy on a maximally entangled pair of qubits cannot beat it (two-outcome
  measurements on a qubit, projective measurements suffice, fixed or unbiased answers, all 2^14 patterns). Is the
  argument complete? Does it need an assumption that is not stated?
- "Scope": try to break the criteria with real profiles that do not come from rules.
- "Other referees": the single-voice term for unequal question probabilities.
- "Repeated notes": the bracket for the generic game with three answers per voice.
- The remark after P11 and the citation of Hoeffding's Theorem 4.

**D. Novelty and credit.** The draft says: "To our knowledge, counterpoint rules have not been posed before as the
winning condition of a nonlocal game", and credits the bound, the tightness condition and part of Proposition 1 to
earlier work. Search again, including work from 2026. Then check that each source says what the draft says it
says: Epping et al. for the bound and its tightness; Ramanathan et al. for no advantage when the top singular
vectors are vectors of signs; Supic et al. for uniqueness at the maximal violation of the chained inequalities;
Cleve et al. for the odd cycle game and its two values; Samory et al. and Souma for counterpoint as a game. The
draft says nothing about tilted Bell inequalities, although exact C major is a game with single-party terms whose
best known strategy uses a partially entangled pair: should it cite one, and which? Say for each source how much
of it you read.

**E. Presentation and framing.** Title, abstract, figure captions (Figure 1c shows a game found by search next to
two that were not), the paragraph "No algorithm". The topic the author has committed to is "quantum algorithms for
music theory analysis, with entanglement as a model for harmonic relationships"; the draft opens with the second
half of that phrase and states that it contains no quantum algorithm. Is that the right balance? Are the musical
terms used correctly (vertical, generic interval, first species, similar and contrary motion), and are the rule
choices of Section 6 and of "The rules used" in `PLAN.md` ones a counterpoint teacher would accept?

**F. Length.** The draft is six pages with references. If a venue allows four, what should go to a supplement?

## What to return

1. For each numbered statement of the draft (Lemma 1, Theorem 1, Corollary 1, Propositions 1 to 3) and for each
   section: correct, correct with changes, wrong, or not checked, with the reason.
2. Required changes, in order of importance, each with the place in the draft.
3. Optional changes.
4. What you did not check, and how much of each source you read.
5. A verdict in one paragraph: can this be posted as a preprint as it stands, after the required changes, or not?
6. Your scripts and their output.

Please do not rewrite the draft. Point to the sentence and say what is wrong with it.

## If you are a human reader

Two short readings would do more than another automatic review.

- **Quantum information** (half an hour): Sections 3 and 4. Is Theorem 1 with its credit a fair account of what is
  known? Has this game, or the family, appeared before? Is Proposition 2 worth stating next to the self-testing
  literature?
- **Music theory or counterpoint teaching** (half an hour): Section 2, Table 1, Section 6, and "The rules used" in
  `PLAN.md`. Are the rules the ones you teach? Which of the simplifications would you object to first?
