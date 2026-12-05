# Scope, outline and experiment plan

Revised on 4 December 2026 after the independent review (`review/`). What the review found and what was done about each
point is in `REVIEW_RESPONSE.md`; this file is the plan that results. Extended later the same day by E12 and section 8
of `PROOFS.md` (the whole cyclic family of such games). Everything added after the first review was then reviewed by
two reviewers working separately (`review2/`: GPT-6.2 Astra again, and a separate instance of Claude Fable 5.2). Both
judged the package ready to draft after fixes. `REVIEW2_RESPONSE.md` lists every finding and what was done about it;
this file includes the changes. A last pass after that review (E13; claim C17 below) added the relation to the odd
cycle game, the account of exact C major and a few exact facts. A first draft of the paper followed (`paper/`), and on
5 December 2026 the same two reviewers, again separately, read that draft against the package and recomputed the last
pass (`review3/`). Neither found a wrong theorem or a wrong number in a numbered statement; both asked for changes to
what the draft says around them. `REVIEW3_RESPONSE.md` lists every finding and what was done; this file and the
draft include the changes. The draft is now seven pages (six of text, one of methods and references), and
`paper/check_numbers.py` checks every number in it.

Recommended title: **A Nonlocal Game for Stepwise Diatonic Counterpoint** (the reviewer's proposal; the title is Ryan's
decision, see "Decisions").

Topic as committed: quantum algorithms for music theory analysis, with entanglement as a model for harmonic
relationships. The paper stays inside that description. It asks what entanglement can model about the harmonic
relationship between two voices, and answers with one statement that is proved, one that is computed to seven digits,
and a clear account of where the effect is absent.

Status: everything in this folder was built from scratch. No earlier circuit, draft or dataset is used. **Nothing has
been run on a quantum computer.** The hardware part is a protocol, a noise model and a rehearsal on simulated device
snapshots. Three rounds of review are done and their fixes are made; all three were by AI models, the third by GPT-6.2
Astra and by Claude Fable 5.2, the model that wrote the proofs. What the work has not had is a reading by a human
specialist in either field, and that, not a fourth AI pass, is what should come before posting.

## The result in one paragraph

A referee draws one consonant vertical on the diatonic scale and tells each voice only its own scale degree. Each voice
moves one step up or down, and the pair wins if the move obeys first-species rules (consonant arrival, no parallel
perfect consonances, no similar motion into a perfect consonance). Any pre-agreed plan, with or without shared
randomness, wins at most 23 of the 28 verticals (82.14%). Two voices that share one maximally entangled qubit pair win
84.63% on average, exactly 5/8 + (1/4) sqrt(1/8 + cos^4(pi/7)), and nothing quantum does better.
The best measurements turn by 4 pi/7 per scale step: a Fourier mode of the scale. In exact C major (27 verticals) the
same pair and angles win 86.14% against 23/27 = 85.19%, by a calculation that can be done by hand, and the best
entangled strategy wins 86.548%, known to seven digits. With real pitch ranges and the textbook limit on the distance
between the voices, the advantage exists for some placements of the two ranges and not for others.

The diatonic game is one member of a family that is solved at once (T12; added after the first review, checked in the
second). Take n scale degrees in a circle and call any non-empty set of interval classes consonant and any subset of it
perfect. With the same rules, no term of the success probability depends on one voice alone, so the entangled value is
a closed form: a constant plus the largest Fourier coefficient of the rule's *interval profile*, reached with one
maximally entangled qubit pair. The bound behind this is a known one; what is derived here is that every such rule set
falls under it. An advantage needs a perfect consonance that rewards contrary motion and an imperfect one that rewards
similar motion (necessary, not sufficient), and for an odd number of degrees it exists exactly when the profile's
largest Fourier coefficient is not the constant one. Having an advantage is not special: of the 2186 labellings of
seven interval classes 1274 have one (182 of 314 games once renamings of the upper voice's notes are counted once), and
112 of those games gain more than the counterpoint system. On twelve pitch classes with semitone steps the
counterpoint system has none. What the theorem gives is the reason for the diatonic advantage and its shape: at the
exact optimum the correlations between the voices are forced; the profile's dominant frequency is 2, which orders the
seven degrees by fifths (C G D A E B F, with the diminished fifth from B to F), each fifth turning the measurement by
one seventh of a circle. On seven degrees every optimum lies on the circle of steps, of fifths or of thirds; the
counterpoint rules select the fifths because their two perfect consonances are neighbours there and the sixth lies
opposite. The 14 best written plans are cuts of that circle into an arc that moves up and an arc that moves down
(not every such cut is optimal: 14 of the 28 are).

What the game is made of (E13, added after the second review). The best-known game of this cyclic kind, the odd cycle
game, is inside it: with parallel octaves allowed (the octave counted as imperfect) the expected score is an affine
function of the score in the odd cycle game on seven vertices, 5/8 + omega/4 (6/7 against 5/8 + cos^2(pi/28)/4), and
the counterpoint rules add one term, the ban on parallel octaves, which is what moves the optimum from the circle of
thirds to the circle of fifths. This is an identity between expected scores, not between the games. In exact C major the single-voice terms no
longer cancel: the game pays the lower voice for leaning up on C and down on B and the upper voice for leaning up on
F and down on E, the notes around the missing diminished fifth. Voices who measure a maximally entangled qubit pair
cannot collect that and stop at 86.517% (exact bound, attained to nine digits); the best strategy known, 86.548%,
biases its answers with a pair that is not maximally entangled. This is the known behaviour of tilted Bell
inequalities (Acin, Massar and Pironio 2012). Of the 1.36 points gained in exact C major, 0.96 come with the generic strategy unchanged, 0.37
from re-tuning the angles and 0.03 from the bias.

## What is new and what is not

Prior work was searched for here, before the first review, and by the reviewers in both reviews. A search that finds
nothing is evidence about the search; priority would need a specialist's check.

| Part | Status | Credit |
|---|---|---|
| The private-note game whose payoff is the first-species rule set, its classical value 23/28, its entangled value in closed form, the 14 optimal plans (T7) | apparently new | method is standard: the singular-value bound and its tightness condition, Epping, Kampermann and Bruss 2013 (Theorems 1 and 2, Corollary 1; read here in full), after Tsirelson. Closest earlier games: the chained Bell inequalities (Braunstein and Caves 1990; bound by Wehner 2006) and the odd cycle game (Cleve et al. 2004). The second review found no earlier analysis of this game |
| The whole family: any consonant and perfect interval classes on a cyclic scale give a circulant correlation problem; closed-form entangled value, criteria for an advantage, forced correlations at the optimum, the ordering by fifths (T12, C12.1 to C12.4) | to our knowledge new as a reduction and a census; T12(b) itself is a corollary of a known bound, and C12.1 (i), (ii) and one direction of C12.2 are known in other words | Epping, Kampermann and Bruss 2013 for the bound and its tightness, with their 2014 remark that many circulant matrices meet the tightness condition; Ramanathan, Kay, Murta and Horodecki 2014 for no quantum advantage when the top singular vectors are vectors of signs (their Corollary 2, with the all-ones and alternating vectors of anti-circulant matrices; read here in full); for C12.3, the uniqueness of the optimal strategy of the chained Bell inequalities (Supic et al. 2016) and the general theory of optimal strategies of XOR games (Slofstra 2011, Ostrev 2015, Miller and Shi 2013). Specific here: the reduction from the rules, the 'only if' of C12.2 with the parity criteria, the census, the reading of the diatonic optimum. Fourier coefficients of pitch-class sets and of weighted pitch distributions are standard in music theory (Lewin, Quinn 2006, Amiot 2016, Yust); here the transform is of a signed rule profile on seven generic degrees, not the usual fifths coordinate of twelve pitch classes |
| Exact C major: analytic advantage with the same pair (T9); optimum 0.8654815 bracketed by a strategy and an exactly checked bound (P10) | apparently new | NPA hierarchy for the bound: Navascues, Pironio and Acin 2007, 2008 |
| The odd cycle game inside the counterpoint game (C12.5); exact C major as a game that pays for biased answers, with the bound for unbiased strategies and for a maximally entangled qubit pair (T9') | to our knowledge new as observations about this game; recomputed by both third reviewers | the odd cycle game and its values: Cleve, Hoyer, Toner and Watrous 2004 (an experiment: Drmota et al. 2025, record only). That a game with single-party terms is best played with a partially entangled pair is the behaviour of tilted Bell inequalities: Acin, Massar and Pironio 2012 (the passage with the tilted expressions and their maximising state was read in the paper's own text; the draft cites it) |
| The survey: 30 games (E9), 630 ranged games with spacing limits (E10), spelling check (E11) | new instance results | |
| "Counterpoint as a game" | not new | Samory et al. 2014, "The Counterpoint Game": 24 rules extracted from treatises, valid cantus firmi and counterpoints enumerated. "Game" is a framing word there (the model they study has no players, private information or payoff; their conclusion mentions penalties as a possible objective) |
| Counterpoint rules from a division of the interval classes into consonances and dissonances, varied | not new | Mazzola's counterpoint model (Agustin-Aquino, Junod and Mazzola, *Computational Counterpoint Worlds*, 2015; not read here, cited with a dagger at the third review's suggestion). Its rules come from another construction; the census of E12 has not been compared with it |
| "A quantum game for two-voice counterpoint" | not new | Souma 2026 fits an Eisert-Wilkens-Lewenstein quantum game to two of Bach's Inventions: two harmonic contexts per voice (tonic and dominant) as settings, "chord tone or not" as outcome, a CHSH expression as payoff, players' moves passing through a joint entangling and disentangling gate (read here through an account of the open-access full text). No referee who draws private notes, no win condition derived from counterpoint rules. It is the nearest precedent and the draft now says what it does. **No "first quantum counterpoint game" claim can be made.** |
| A Bell test turned into music | not new | de Dios Rodriguez et al. 2025 |
| Rule states: P1, P2 | known | adjacency-matrix states, Garnerone, Giorda and Zanardi 2012 |
| I <= E with equality for block rules: P3 | known | Holevo bound and its equality condition (Ruskai 2002) |
| Schmidt spectrum = Fourier power of the interval set; Z-related sets equally entangled: P4 | known in other words | circulant diagonalisation; homometry, Lewin 1959, Quinn 2006, Mandereau et al. 2011, Amiot 2016 |
| The entanglement entropy of an interval rule | a rescaling of a published quantity | E = h(k/N) + (1 - k/N) H_m with H_m the entropy of Fourier coefficients of Amiot 2020. Identical rankings at fixed size. |
| Bounds of P5 and their equality cases | known | Maassen and Uffink 1988; equality cases Abdelkhalek et al. 2015; difference sets Turyn 1965 |
| Two-basis certificate: P6 | known | Berta et al. 2010; as a steering criterion, Schneeloch et al. 2013 |
| CHSH and magic-square games with musical labels: C9 | known | Clauser et al. 1969; Mermin 1990, Peres 1990; Brassard et al. 2005 |
| Grover search for musical rules: C13 | known | Kirke 2019 |

What the rule-state material adds to the known results is a reading, not a theorem: the published Fourier entropy of a
pitch-class set is the entanglement between two voices bound by that set as a rule, it bounds what their measured notes
can show, and it can be tested with a second measurement basis.

## Claims and the evidence for each

Proofs are in `PROOFS.md`; numbers are in `RESULTS.md`. "Review" is the verdict of the independent review on the
earlier version; "now" is the state after the changes.

| # | Claim | Kind of evidence | Review | Now |
|---|-------|------------------|--------|-----|
| C1 | Measuring a rule state returns only allowed note pairs; one voice's note leaves the other in a superposition of exactly its allowed options | proof + exhaustive check | correct | unchanged; background |
| C2 | The rule state is a product state iff the rule is a rectangle; Schmidt rank = rank of the relation matrix | proof + randomized check | correct | unchanged; background |
| C3 | I <= E, with equality exactly for block rules: complete blocks whose note sets are disjoint on both sides | proof + check on every 3 x 3 relation and all 4095 interval sets | correct with changes | wording fixed (disjoint as sets of pairs is not enough); counterexample in tests |
| C4 | For an interval rule C on Z_N the Schmidt probabilities are \|C^(k)\|^2 / (N\|C\|); reduced state = interval function; Z-related sets and complementary hexachords are equally entangled; a set has period t exactly when its transform vanishes at every k with kt != 0 mod N | proof + exhaustive check in 12-TET | correct with changes | statement now an equivalence (an earlier version wrongly said the converse fails; second review); "additive energy" used correctly; credited; E shown to be a rescaling of Amiot's Fourier entropy |
| C5 | log2(N/\|C\|) <= E(C) <= h(\|C\|/N) + (1 - \|C\|/N) log2(N - 1); lower bound reached exactly by cosets, upper bound exactly by cyclic difference sets (none non-trivial in 12-TET) | proof + exhaustive check | correct | "reached, not at every size" stated; credited |
| C6 | First-species counterpoint as a transition system; the uniform distribution over passages is a Markov chain with horizon-dependent transitions; entanglement between the two lines grows linearly with length (between 1.22 and log2 K bits per step), between past and future it saturates | exact enumeration; transfer matrix; proof P8 | correct with changes | growth law now proved (argument supplied by the review, numbers checked); sampler described correctly |
| C7 | Three common gate patterns (uniform bits whatever the entanglement; only CZ pairs correlate; a controlled-rotation network equals a classical Bayesian network in the measured basis) | proof + exact statevector | correct with changes | two labels fixed (contiguous cuts only; distance to the minimum-KL fit). Not in the short paper |
| C8 | Two-basis certificate: W < log2 N only for entangled voices; a decohered control with identical notes fails it | theorem + exact + noise model | correct with changes; **the finite-shot procedure was wrong** | finite-shot certificate replaced by P6' (exact binomial limits); 12-tone version stated with its common-filter assumption. Not in the short paper |
| C9 | Stylised games: CHSH as a rule about relative motion (3/4 against 0.854); a magic-square score that cannot be written down but can be performed | enumeration + exact | correct | known results with musical labels; not in the short paper |
| C10 | **The diatonic stepwise game** (generic intervals): classical 23/28; entangled 5/8 + (1/4)\|1/2 + (w - w^3)/4\| = 0.846350, reached with one maximally entangled pair; no-signalling 7/8 | proof (T7) + brute force over all 2^14 plans + explicit circuit + exactly checked upper bound | correct; apparently new | unchanged; lead result |
| C11 | **Scope of that advantage.** Exact C major: 23/27 against 0.861418 analytically (T9) and 0.8654815265 achieved by an explicit strategy (certified within 1e-7; no closed form is known, and the partial entanglement of that strategy is a property of the strategy shown). Of the 30 games of E9: 6 yes, 22 no, 2 undecided; among those specifications all positive ones use the diatonic collection (E12 shows other interval systems with an advantage) | exact classical values; linear programs; explicit strategies; exactly checked upper bounds | correct with changes | counts and wording fixed; analytic C major proof added; "upper bounds" are now real upper bounds |
| C12 | Noise model: the error rate at which each quantity crosses its bound; predictions for four simulated device snapshots | exact density-matrix sweep; simulated snapshots | correct with changes | recomputed with the new statistics; every mention of a device says "simulated" |
| C13 (optional) | Grover search for a valid line against dynamic programming | exact | correct with changes | described as a comparison of different units with no speed-up shown. Not in the short paper |
| C14 | **Pitch ranges and the spacing limit.** With lower voice C3-C4 and upper voice C4-C5 (declared in advance) the stepwise game has an advantage only if the voices may be 21 semitones (a major thirteenth) or more apart; under a twelfth it has none in any theory without signalling (exact). A limit changes the game and can create an advantage as well as remove one. A search of 210 placements of two ranges under three limits (120 mirror classes per limit, since mirror images are the same game; at most 115, 107 and 83 different games, because classes can coincide) found an advantage in 25 placements without a limit, 12 under a perfect twelfth and 18 under a major tenth (14, 7 and 10 mirror classes; under the two limits these are 7 and 10 different games); only 5 of the 12 and 2 of the 18 also have one without a limit, and the other 7 and 16 provably have none there. 'No advantage' is exact in 181, 194 and 182 placements; 2, 4 and 10 are only bounded (any advantage below 1e-6), and 2, 0 and 0 are undecided. The largest gain under a twelfth is 24/31 = 0.774194 against 0.792357, certified within 1e-7 (lower voice E3-E4, upper voice C4-C5), and it is proved to be the largest of the 210 placements under that limit | exact classical values; exactly checked no-signalling bounds; explicit strategies, all stored; exactly checked upper bounds | first review found the first half; second review: correct with changes | counts, labels and wording corrected (E10 rerun): bounded is no longer called 'no', mirror images share a verdict, 'keep an advantage' removed, best placement proved best. Third review: correct, except that "120 different games" was the number of mirror classes; corrected, classical values recounted in integers, every stored strategy confirmed by an exact score, the three "largest gain" comparisons made in fractions (E10 rerun, E14) |
| C15 | **Every cyclic consonance system.** For n >= 3 degrees in a circle, any non-empty set C of consonant interval classes and any subset P of perfect ones, the stepwise game has entangled value c0 + max_k \|kappa^(k)\|/\|C\|, with kappa the rule's interval profile, reached with one maximally entangled qubit pair (T12). An advantage needs a perfect consonance with a negative and an imperfect one with a positive coefficient; for n odd it exists iff frequency 0 is not dominant, with matching statements for n = 2 mod 4, n = 4 mod 8 and for a dominant quarter frequency (C12.1, C12.2). All 797,138 labelled systems on 3 to 12 degrees classified, 421,489 with an advantage: 1274 of 2186 on seven degrees (182 of 314 games up to renaming the upper voice's notes); the counterpoint system on twelve pitch classes with semitone steps has none. The criteria that the draft prints decide 525,430 of the systems; all criteria together leave 2,856 to the exact classical value | proof; closed form against games rebuilt from the rule text (1276 systems); exactly checked upper bounds on 30; exhaustive classification with exact classical values | second review: correct with changes (both reviewers recounted all 797,138) | zero profile and non-empty C stated; fourth criterion and same-spectrum examples added; credits corrected; labelled systems and different games told apart. Third review: correct; the draft's sentence "agrees with the criteria in every case" replaced by what holds (no criterion contradicted; how many each decides) |
| C16 | **The diatonic optimum orders the notes by fifths.** At the exact optimum the table of correlations is forced (C12.3); a pure two-qubit state that reaches it is maximally entangled. The dominant frequency is 2, so the measurement directions are the scale degrees in the order C G D A E B F, equally spaced (the scale's fifths, B-F diminished), the upper voice's circle turned by 174.36 degrees. Every seven-degree optimum lies on the circle of steps, fifths or thirds (329, 434, 511 systems); the counterpoint profile selects the fifths. The 14 optimal written plans are cuts of that circle into arcs of three and four degrees; 14 of the 28 cuts are optimal | proof (C12.3, C12.4); enumeration of all pairs of plans and all cuts; semidefinite illustration | second review: correct with changes | 'forced' limited to the exact optimum (within 0.001 of it a correlation can be off by 0.45 on a pair that is never asked, 0.35 on one that is); the two-qubit proof completed; 'circle of fifths' worded as what it is. Third review: correct; the sketch in the draft completed; an extension found (C12.3': the same conclusion at the quarter frequency when there is an advantage, 43,364 more systems), since checked by the author, Ryan Lee (December 2026) |
| C17 | **What the game is made of.** With parallel octaves allowed the expected score of the diatonic game is an affine function of the odd cycle game's on seven vertices, P(win) = 5/8 + omega/4; with the counterpoint rules P(win) = 1/2 + omega/4 - e/8 (C12.5). The value formula and the criteria hold for any real profile and for any balanced referee (for the counterpoint system: fifths and sixths equally likely). A referee who asks fifths more often than sixths can remove the advantage altogether (5, 5, 7, 3 twentieths: 17/20 for plans and for quantum strategies). Exact C major pays for biased answers on C, B (lower voice) and E, F (upper voice); unbiased strategies, and every strategy in which the voices measure a maximally entangled qubit pair, win at most 0.8651671, against 0.8654815 for the best strategy known (T9'). With repeated notes allowed the generic value changes by less than 4e-8. L = sqrt(1/8 + cos^4(pi/7)) | identities checked on all 2^14 pairs of plans; random profiles against brute force; upper bounds checked in exact arithmetic for all 16,384 choices of the notes with fixed answers; exact arithmetic in the cubic field | third review: correct with changes to the wording (both reviewers recomputed every part) | added in the last pass (E13, 9 tests). Wording corrected: an identity of expected scores, not of games; the question law of the odd cycle game; the state measured when the questions arrive; the unbalanced referee and the idle rule R3 added (E14, 13 tests) |

Second review, 4 December 2026, two reviewers who did not see each other's reports. Both: C10 correct; C14, C15, C16
correct with changes; T9 and P8 correct; verdict "ready after fixes". They differ on C11, P10 and P6' (Astra: correct
with changes; Fable: correct as stated) and on P11 (Astra: wrong as stated; Fable: correct with changes; the same
counterexample). In each case the stricter reading was right or the defect was reproduced, and all changes are made.
Details in `REVIEW2_RESPONSE.md`.

Third review, 5 December 2026, of the draft and of version 5, by the same two reviewers working separately. Fable:
every numbered statement correct as printed and every recomputed number right except the count "120 different
games"; "not as it stands; yes after the required changes", eleven of them, none touching a theorem. Astra: "post
after revision", ten required changes. They overlap on most points and contradict each other on none. All required
changes are made, most optional ones too; the two red notes in the draft and the human readings are Ryan's.
Details in `REVIEW3_RESPONSE.md`.

How C10, C11 and C14 came about, for the record. The question "do the real rules, rather than a stylised one, give
entangled voices an advantage?" was posed for twelve games fixed before any was computed (Part A of E9): 2 yes, 9 no,
1 undecided. The family without range limits (Part B) was chosen after seeing that, and is reported in full: nine
rule/scale specifications on eight pitch collections, with and without repeated notes (4 yes, 13 no, 1 undecided). The
review then showed that the ranged "yes" depended on a missing spacing rule; E10 was run after that, as a search, and
is reported in full. The order of these steps is a statement about how the work was done. The archive cannot prove it.

## The rules used

Verticals: consonant when the interval is 0, 3, 4, 7, 8 or 9 semitones modulo the octave (unison or octave, thirds,
perfect fifth, sixths); the fourth and the tritone are dissonant. Moves: the voices may not both stay; no parallel
perfect consonances; no similar motion into a perfect consonance. With pitch ranges: no unison, no crossing, melodic
intervals of 0, 1, 2, 3, 4, 5 or 7 semitones ("base"), without 0 ("strict"), or steps only ("stepwise"), and
optionally a largest distance between the voices (E10: a perfect twelfth or a major tenth).
On the pitch-class circle the voices are in different octaves, so equal pitch classes form an octave. "Generic
intervals" judges an interval by its size in scale steps (third, fifth, sixth, octave), "exact" by its size in
semitones, "spelled" (E11) by both.

Choices a musician should check, with what is known about each:

- **Spacing.** The textbook used (Open Music Theory) prefers the voices within an octave, allows brief excursions
  beyond a tenth and gives a perfect twelfth as the outer limit. The games use a hard limit of a twelfth; a hard major
  tenth is a stricter setting chosen here to test sensitivity, not that book's rule. It matters: see C14.
- **Similar motion into a perfect consonance** is forbidden without exception. Some teaching allows a fifth approached
  by step in the upper voice. In the stepwise C major games, generic or exact, this makes no difference: with both
  voices stepping in the same direction a perfect interval can only repeat, which is already forbidden. It does make
  a difference once the voices may leap, and in other scales judged by semitones (C melodic minor: E flat under B
  stepping down to D under A). E14 Part A counts it: no winning move changes in any cyclic system on 3 to 8 degrees
  or in any of the 630 ranged stepwise games; the rule forbids 2, 1, 1, 2 and 8 further moves in the melodic minor,
  harmonic minor, harmonic major, pentatonic and octatonic games. The draft now says so in its Section 2.
- **Both voices must step.** This is the choice that makes the game, and it is not a rule of the species: with leaps
  and repeated notes a written plan wins every round. A teacher is likely to object to it first (third review).
- **Unisons** are excluded whenever the voices share a range, including at a cadence; there are no cadence or phrase rules.
- **Spelling.** Judging non-diatonic scales by semitones counts an augmented second as a minor third. With the strict
  reading the three other seven-note scales still have no advantage (E11).
- **B under F** is called a fifth and treated as perfect in the generic game; the exact C major game repairs that.
- **On the circle** a third can close to an octave by contrary motion; a question carries no register.
- **Dead ends.** Hard range limits leave a few verticals with no legal move; they are asked and always lost.
- **The referee asks every valid vertical equally often.** The advantage of the generic game survives any change of
  these probabilities by less than 0.0125 in total variation (half the gap), by a one-line argument. The closed form
  itself survives any reweighting of the interval classes that keeps the lower degree uniform and fifths and sixths
  equally likely (PROOFS.md, "Other referees"); otherwise a single-voice term appears, as it does in exact C major,
  and the advantage can vanish (fifths 35%, sixths 15%: 17/20 either way).

## Paper outline (planned for four to six pages; the draft is seven, six of them text)

1. **The game** (page 1). What each voice knows (only its own note), one move, verticals drawn uniformly, the
   classical comparator (any written plans, with shared randomness, no communication), the table of winning moves for
   the four consonances, and the two numbers: 23/28 = 82.14% against 84.63%.
2. **The value, through the family theorem.** L12 and T12 with the short proof (cancellation of the single-voice terms,
   circulant matrix, largest singular value, the Fourier-mode strategy), stated once for any consonant and perfect
   interval classes; T7 is the case of the counterpoint rules. Credit the bound where it is due. One paragraph on
   the odd cycle game inside the game (C12.5), which places the result against the best-known earlier game.
3. **Why there is an advantage, and what the optimum looks like.** The sign condition and the criterion for an odd
   number of degrees (C12.1, C12.2 (i), with Ramanathan et al. 2014 credited for the half that is theirs); the
   variants of the rules in one small table; one sentence on the census. Then
   C12.3 and C12.4: forced correlations at the optimum, the ordering by fifths, the written plans as cuts. Figure 5.
4. **How much survives real intervals and real ranges.** Exact C major by hand (T9: the same pair and angles already
   beat every written plan), the optimised strategy with its certified bound, why it is not maximally entangled
   (T9': the game now pays for biased answers), and two ranged examples side by side:
   the placement declared in advance (no advantage under a twelfth) and the one found by search (E3-E4 under C4-C5,
   24/31 against 0.7924, the largest gain of the 210 placements searched). Figure 4.
5. **What it does and does not mean.** One move, private notes, uniform questions, hand-specified consonance classes;
   where there is provably no advantage (leaps and repeats in a shared octave; the other seven-note scales of E9 and
   E11; twelve pitch classes with semitone steps); what is undecided (two games of E9, among them the chromatic scale
   with repeated notes); no algorithm, no speed-up, no listeners, no device.
6. **One paragraph of background: rules as entangled states.** The link to the committed topic. Two different Fourier
   transforms appear and should not be run together: the rule state's Schmidt probabilities are the Fourier power of a
   consonance *indicator*; the game's value is the largest Fourier coefficient of a signed *win profile*. Neither
   proves the other.

Supplement: the full classification with the criteria for even n and the same-spectrum examples; the exactly checked
bounds (P10); the 30-game survey and the 630-game search with every row and every strategy; the semidefinite
illustration of C12.3; the statistics (P6', P11) with the hardware protocol and the noise-model crossings; P1 to P6
and P8. Both second reviewers found the earlier seven-part outline too crowded for four to six pages; this is the
shorter one.

Left out of the short paper: the gate patterns (C7), the CHSH and magic-square games (C9), the witness and its noise
sweep (C8, most of C12), Grover (C13). They stay in this repository and can become a separate teaching note
("what a quantum music circuit's output can and cannot show"), which would also be the place to compare the rule-state
entropy with Amiot's in detail.

Figures: `fig4_counterpoint_game` is the paper's Figure 1 (sections 1 and 4). Its third panel shows five games: generic, exact C major, the placement
declared in advance without a limit (0.3 points) and under a twelfth (none), and the placement found by search, marked as such. `fig1_rule_entanglement` serves the background section.
`fig2_entangled_vs_decohered` and `fig3_noise_thresholds` belong to the supplement or the teaching note.
`fig5_cyclic_family` goes with section 3 (the rule profile, its Fourier sizes, the ordering by fifths, the share of
labelled systems with an advantage).

## Experiments

| | Experiment | Command | Output |
|---|---|---|---|
| E1 | Three common gate patterns | `python experiments/e01_gate_patterns.py` | `results/e01_*` |
| E2 | Interval rules in 12-TET, exhaustive; relation to Amiot's Fourier entropy | `python experiments/e02_rule_states_12tet.py` | `results/e02_*` |
| E3 | First-species counterpoint: counts, cuts, growth bound | `python experiments/e03_first_species.py` | `results/e03_*` |
| E4 | The 95-circuit suite, exact, with gate counts | `python experiments/e04_suite_ideal.py` | `results/e04_*` |
| E5 | Stylised games: classical bounds by enumeration | `python experiments/e05_games.py` | `results/e05_*` |
| E6 | Noise model: sweep and crossings | `python experiments/e06_noise_thresholds.py` | `results/e06_*` |
| E7 | Rehearsal on four simulated device snapshots | `python experiments/e07_device_snapshots.py` | `results/e07_*`, `results/snapshots/` |
| E8 | Grover against dynamic programming | `python experiments/e08_grover_counterpoint.py` | `results/e08_*` |
| E9 | Counterpoint rules as a game: 30 games, closed form, strategies, certified bounds | `python experiments/e09_counterpoint_game.py` | `results/e09_*`, `qharmony/data/` |
| E10 | The same with a limit on the distance between the voices: declared games, a search of 630 with exact verdicts and stored strategies, proof of the best placement | `python experiments/e10_spacing_limit.py` | `results/e10_*` |
| E11 | Interval spelling on the seven-note scales | `python experiments/e11_interval_spelling.py` | `results/e11_*` |
| E12 | Every cyclic consonance system: closed form, classification of 797,138 systems, rule variants, the ordering by fifths, the quarter frequency | `python experiments/e12_cyclic_family.py` | `results/e12_*` |
| E13 | What the game is made of: the odd cycle game inside it, any real profile and balanced referees, exact C major and biased answers, repeated notes, the exact value | `python experiments/e13_structure.py` | `results/e13_*` |
| E14 | Checks made in answer to the third review: the idle rule, how many different games, integer recounts and exact scores, the unbalanced referee, forced correlations by interval and at the quarter frequency, what the printed criteria decide | `python experiments/e14_third_review.py` | `results/e14_*` |
| H | Real hardware (not yet run) | `python hardware/run_hardware.py --backend auto --groups chsh step --rounds 4` | `results/hardware/` |
| F | Figures 1-5 | `python experiments/make_figures.py` | `results/figures/` |

E9 must run before E4, E6 and E7: it writes the measurement angles that the C major circuits use. E14 needs the results
of E9, E10, E12 and E13.

### Hardware protocol (H), optional and not yet run

The mathematical claims do not need a device. A run is worth doing only for what it can show: that today's hardware
produces these correlations with circuits of one entangling gate.

- Circuits: `--groups chsh step`, 59 two-qubit circuits (4 for the CHSH game as a known benchmark, 28 for the generic
  game, 27 for C major with optimised angles). The 28 generic circuits also give the "same pair, same angles" score for
  C major (T9) at no extra cost.
- 4096 shots per circuit, in 4 rounds with the circuits in a fresh random order each round (`--rounds 4`), so that
  drift does not fall on particular questions. Repeat on a second day or device and report both.
- Each state preparation is compiled once and reused; the pair sits on the best line of neighbouring qubits by
  calibration. No error mitigation. The record keeps raw counts per round, job id, calibration medians and their time
  stamp, software versions and the submission order.
- Analysis: the pooled test of P11. A claim "holds" only if the pooled wins of a game reach the smallest count that a
  game at the classical bound reaches with probability at most 2.5% (94,463 of 114,688 for the generic game and
  94,440 of 110,592 for C major at 4096 shots per circuit); the test keeps its level although the circuits have
  different success rates, under a condition the analysis checks. It rests on a theorem of Hoeffding (1956); the
  analysis also reports a stricter threshold with a three-line proof that cites nothing (94,560 and 94,529 wins).
  The 95% Clopper-Pearson interval is printed for information. Circuits with unequal shot counts get no verdict, so every circuit of a game must be run with the
  same number of shots. Three counterpoint claims are tested on one device (the generic game, and C
  major with either set of angles), so for a joint statement use `--alpha 0.0167` (0.05/3) or say that each is tested
  separately.
- What a positive result would mean: this device, trusted to run these circuits without communication between the two
  qubits once the questions are set, produces correlations that no pre-agreed plan can. It would not be a Bell test:
  the qubits are not separated and the questions are run in blocks.
- What the simulated snapshots predict (E7, shot noise only, no drift): the generic game clears its bound on all four,
  by more than a percentage point; C major with optimised angles on all four, but on one of them by 0.01 percentage
  points (by the stricter threshold: on three); C major with the generic angles on one. The margin in C major is 1.4 percentage points without noise and
  needs about 94% visibility, so a null result on a given device is plausible and would be worth reporting as such.
  At 4096 shots per circuit the 95% interval of a game score is about 0.2 percentage points on either side; four times
  the shots halve it.
- The rule-state certificates (`z4 z8 tet12`) are a separate, optional experiment for the teaching note. The 12-tone
  one rests on a common-filter assumption and is unlikely to succeed on current devices (E6, E7).

## Decisions for Ryan

1. **Title and lead.** Recommended: the title above (both second reviewers say it still fits), with the lead sentence
   "In a one-move counterpoint game where each voice knows only its own scale degree and the starting interval is drawn
   at random, a shared entangled pair raises the best possible success probability from 23/28 (82.14%) to 84.63%."
   For applications and abstracts a safe one-line description of the work is: an analysis of harmonic rules using an
   entanglement-assisted coordination game; the payoff is derived from stepwise counterpoint rules, and Fourier analysis
   gives exactly how much a shared entangled pair helps. The Fourier calculation is classical; the Bell-pair
   measurements are the quantum strategy; there is no quantum algorithm and no speed-up in it. The committed phrase
   is in the abstract, not the title. Both third reviewers found that the earlier first sentence ("We study
   entanglement as a model for the harmonic relationship between two voices by posing first-species counterpoint as a
   nonlocal game") promised more than the paper studies, so the abstract now opens with the question, names the
   model (one move of note-against-note counterpoint), and then says "in that sense study entanglement as a model for
   the harmonic relationship between two voices". Wherever the committed topic is described: this paper covers its
   second half (entanglement as a model) and contains no quantum algorithm; E8 (Grover search against dynamic
   programming, no speed-up shown) is a separate companion experiment and should not be presented as part of it.
2. **Hardware or not.** The paper stands without it. If "real hardware runs" matter to you, run the 59 two-qubit
   circuits as above and report whatever comes out.
3. **Which ranged example.** Recommended: both, labelled. The placement declared in advance (advantage only without a
   spacing limit) and the best placement found by search under a twelfth.
4. **A musician's check** of "The rules used", above all the spacing and similar-motion conventions.
5. **A specialist's check of novelty.** The literature searches (one here, the others by the reviewers) found no earlier
   analysis of this game, and found the known results that T12 and C12.2 specialise. Write "to our knowledge"; a human
   specialist's reading is still worth having before submission.
6. **Format and length.** The plan was four to six pages (the ISQCMC template, or arXiv quant-ph with a cross-list),
   supplement as a repository. The draft revised after the third review is seven pages, because both reviews asked
   for additions and none for a cut. A preprint server sets no limit; for a venue that does, see decision 13.
7. **The rest of the material.** A separate teaching note, an appendix, or left in the repository.
8. **QSound.** Whether the app gets a mode that plays the stepwise game with these circuits.
9. **How much weight the family result carries.** Both second reviewers recommend the same shape: lead with the
   diatonic game, prove its value through T12, and use the ordering by fifths as the musical payoff; C14 as an
   existence result found by search. The outline above follows that.
10. **How to word the novelty of the game.** The two second reviewers differ. Fable would allow "to our knowledge,
    the first nonlocal game whose winning condition is a counterpoint rule set"; Astra warns that any "first
    quantum game about counterpoint" is wrong because of Souma 2026. Both are satisfied by saying what was not
    found, without "first": "to our knowledge, counterpoint rules have not been posed before as the winning
    condition of a nonlocal game", with Souma's and Samory's work cited next to it. The draft does that.
11. **Reviews.** The third review (of the draft against the package; brief in `REVIEW_PROMPT_3.md`) is done and its
    changes are made. A fourth AI review is not recommended: three rounds by two models, one of them the model that
    wrote the proofs, have stopped finding errors in the mathematics, and what they cannot supply is a human reader.
    Two half-hour readings should come before the paper is posted or submitted: someone in quantum information for
    Sections 3 and 4 and for novelty, and a counterpoint teacher for Section 2 and "The rules used"
    (`READER_BRIEFS.md` has a short brief for each, to be put into Ryan's own words). One statement
    (C12.3', the extension of Proposition 2) has since been checked by the author, Ryan Lee (December 2026).
12. **The statement on the use of AI tools.** The draft says what happened: the proofs, the code and the first draft
    of the text were generated by an AI model at Ryan's direction, and two AI models wrote the reviews. Ryan's own
    part is his to state (a red note marks the place), and whether a venue, a competition or an application accepts
    work made this way is for him to check with that venue before he presents it there.
13. **What the draft still needs from Ryan.** The repository address, with an identifiable revision; his own factual
    account of what he designed, read, checked or changed (the second red note; it has to be true in detail); a
    reading of the sources marked with a dagger in its reference list before submission (of Cleve et al. 2004 the
    section the draft builds on has been read, of Acin et al. 2012 the passage on the tilted expressions; Tsirelson's
    theorem and the NPA hierarchy are used as standard results from sources not read here); the preprint server's
    current rules on endorsement and on AI-generated text; and, for a four- or six-page venue, a decision on what
    moves to a supplement (both third reviews end with the same proposal: keep Sections 2 and 3, Proposition 1, the
    statement of Proposition 2 with the ordering by fifths, exact C major with Proposition 3(i), one paragraph on
    ranges and one on limits; move Section 7, the sketches, most of Table 2 and of the census, and the search).

## Suggested schedule

| When | What |
|---|---|
| now | Ryan reads the revised draft in `paper/` and `REVIEW3_RESPONSE.md`; fills in the two red notes; decisions 1 to 3, 6, 12 and 13 |
| next | The two human readings (decision 11); optional hardware run (`chsh step`, two days or devices) in parallel |
| then | Revision after those readings; supplement from `PROOFS.md` and `RESULTS.md`; reading of the daggered references |
| last | Code release tag, check of the preprint server's rules, preprint |
