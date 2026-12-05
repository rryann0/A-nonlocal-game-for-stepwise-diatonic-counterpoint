# QSound paper package v3: second independent review

Dec 4, 2026 · Reviewer: Claude Fable 5.2, a separate instance that had seen none of the package before this review · Archive SHA-256 `ec47eb6fea40ce45e2590eff0fb494a3dd12a540cda2c685a7353f552aff0f3a`

## Verdict

**Ready after the fixes listed under Errors.** No theorem and no number in the ten claims is wrong. One claim is misworded and miscounted, one proposition lacks a condition its proof uses, and one credit is misplaced.

The three findings that matter most:

1. Every value in C10, C11, C14, C15 and C16 came out the same from code written from the rules alone, including all 797,138 systems, with no counterexample to any corollary.
2. C14 is misworded and miscounted: 7 of the 12 placements with an advantage under a twelfth have none without the limit, and two "undecided" rows are mirror images of "yes" rows, so 17 and 24 should read 18 and 25.
3. The entangled value in T12 follows from a known singular-value bound ([Epping, Kampermann and Bruß 2013](https://doi.org/10.1103/PhysRevLett.111.240404)), so the paper can claim the reduction, the criteria and the census but not the method, and the credit to [Braunstein and Caves 1990](https://doi.org/10.1016/0003-4916%2890%2990339-P) for that bound is wrong: the paper gives the chained inequality and one strategy that violates it, and no upper bound (Errors 6).

I could run code, and did throughout. For each claim I wrote my own code from the rule text before opening the package's implementation; the last section describes that code, which is delivered as one file. Nothing was run on quantum hardware, no provider was contacted and no token was read.

## Claim table

Six of the ten are correct as stated and four are correct with changes. None is wrong and none was left unchecked. "Independent recomputation" means my own code, written from the rule text before I read the package's.

| Claim | Verdict | How I checked it | What must change |
| --- | --- | --- | --- |
| **C10** (T7): the generic diatonic game | Correct | Independent recomputation; proof read. All 16,384 pairs of written plans: 23 of 28, with 14 optimal pairs. The explicit strategy scores 0.8463495234 by the Born rule. My exact upper bound is 0.846349523412. | The credit sentence only (Errors 6). |
| **C11** (T9, P10): exact C major | Correct | Independent recomputation. 27 verticals; 23 of 27 by exhaustion; no-signalling value 24 of 27. My search finds 0.8654815265 and the stored strategy scores the same. My exact bound is 0.865481528072, below the package's 0.8654815970. | Nothing. |
| **C14** (E10): pitch ranges and the spacing limit | Correct with changes | Independent recomputation. All 630 games rebuilt: verticals, classical and no-signalling values agree in every row. The stored strategy scores 0.7923569489 on my game, and my exact bound is 0.792356949176. My search reproduces all 53 positives. My bounds confirm the 16 "no" verdicts that rest on a bound, each within 7 × 10⁻⁹ of the classical value. | "Keep" (Errors 1). 17 and 24 become 18 and 25 (Errors 2). Figure 4c (Errors 3). The archive holds one of the 53 strategies; the others should be stored. |
| **C15** (T12, C12.1, C12.2): every cyclic system | Correct with changes | Independent recomputation; proofs read line by line; the package's E12 script run. T12(a) equals brute force over all pairs of plans for all 9,822 systems on 3 to 8 degrees. T12(b) equals my semidefinite program and the Born-rule value for all 3,262 systems up to 7 degrees and for 140 random ones up to 12. No counterexample to any part of C12.1 or C12.2 among 797,138 systems. All ten counts are identical. | The credit (Errors 6). What the counts count (Scope and wording). |
| **C16** (C12.3, C12.4): forced correlations, circle of fifths | Correct with changes | Independent recomputation; proofs read. All 14 optimal pairs are cuts of the circle C G D A E B F into arcs of three and four, with the upper voice opposite. A semidefinite range test keeps every correlation within 14.3 √s of the forced value when the game value is within s of the optimum. At six fixed Schmidt angles only the maximally entangled pair reaches the optimum. | Wording only (Scope and wording). One fact to add: the converse fails. Of the 28 distinct cuts, 14 win 23 verticals and 14 win 22. |
| **P10**: exact upper bounds | Correct | Proof and code read; independent recomputation with my own relaxation and a different proof of positivity. For C major and both ranged games my bound lies between the best strategy and the package's bound. For the generic game both agree with the closed form to 10⁻¹¹. | Nothing. |
| **P6'**: entropy certificate from error counts | Correct | Independent recomputation; proof and code read. The bound is never below the true conditional entropy in 20,000 random cases, never decreases and ends at log d. No separable state at the bound is certified in 160,000 simulated experiments. | Nothing. |
| **P11**: pooled exact interval | Correct with changes | Independent recomputation by exact convolution; proof read. A false claim has probability at most 2.49% for 11 rate patterns at 5 shot counts, and at most 2.30% in 3,000 random cases. | The statement needs its condition (Errors 5). The bootstrap fallback (Errors 4). |
| **T9**: the generic strategy on exact C major | Correct | Independent recomputation: 0.8614175812 by the Born rule on my game, and the same from the closed form by hand. | Nothing. |
| **P8**: growth of entanglement along a passage | Correct | Independent recomputation; proof read. Transfer matrices rebuilt: 14 verticals and 135 transitions give 1.2196449 bits per step; 55 and 971 give 1.2269041. | Nothing. |

### Checks the brief asked for that have no row

- **Cases the criteria leave open.** Both outcomes occur, so the sizes of the Fourier coefficients cannot decide them, as C12.2 says. On 8 degrees with n/4 dominant, 656 systems have an advantage and 320 do not. With none of 0, 2, 4, 6 dominant, 1,360 do and 128 do not. On 12 degrees with n/4 dominant, 43,284 do and 11,988 do not.
- **C12.2(iii)** applies to no system on 4 degrees and to 213,972 systems on 12 degrees. Every one of those has an advantage.
- **Fairness of the abstraction.** The family treats the diminished fifth from B to F as a fifth and ignores register. C11 and C14 test those two simplifications, and the package says so.
- **E11**, interval spelling: recomputed for the four scales, identical.
- **Device names.** Every device name in the results is a `fake_` snapshot, and Figures 2, 3 and 5 say in the image that nothing was measured on a device. The one exception is Errors 7.

### Reproducibility

- `python -m pytest tests`: 76 passed in 250 s, with 8 warnings that a solver returned a less accurate solution (`qharmony/rulegame.py:270` and `:410`).
- `python experiments/e12_cyclic_family.py`: finished in 30 s. Its three CSV files came out byte-identical to the shipped ones. Its two JSON files differ only in solver digits, near 10⁻¹⁰.
- The numbers in PLAN.md for C10, C11 and C14 to C16 match the files in `results/`.

## Errors

None of these changes a theorem. They are ordered by the harm the wrong sentence would do in print. Each gives the smallest input that shows it and what a fix must achieve; none is repaired here.

### 1. C14 says the placements "keep" an advantage; most of them get it from the limit

- **Where:** PLAN.md:93, REVIEW\_RESPONSE.md:14 and :167, RESULTS.md:394 ("survives for others").
- **Smallest input:** `results/e10_placement_search.csv`, lower voice F3–F4 under G4–G5. With no limit the row says "no": the no-signalling value equals the classical 27 of 35. With a twelfth it says "yes": 23.2617 against 23 of 29.
- **Extent:** of the 12 placements with an advantage under a twelfth, 7 have none without a limit. Of the 17 under a tenth, 15 have none. Of the 24 with no limit, 5 still have one under a twelfth and 2 under a tenth.
- **A fix must:** say that a spacing limit removes verticals and so changes the game, that an advantage can appear as well as disappear, and give the three counts without implying that one set contains another.

### 2. The search table gives two verdicts to one game

- **Where:** `results/e10_placement_search.csv`, and the counts taken from it in PLAN.md:93, RESULTS.md:386–390 and REVIEW\_RESPONSE.md:167.
- **Why they are one game:** inversion about D (pitch p goes to 124 − p in MIDI numbers) maps the white keys onto themselves and exchanges the two voices. For all 630 rows the mirror placement is in the table, and its win table is identical after relabelling.
- **Smallest input:** under a major tenth, C3–E4 under B3–D5 is "undecided" (best strategy 32.000005 against 32). Its mirror image, D3–F4 under C4–E5, is "yes" (32.000137). With no limit the same happens to B3–D5 under B5–D7 (43.000000) and D3–F4 under D5–F6 (43.003163).
- **Consequence:** with no limit the counts are 25 yes, 183 no, 2 undecided, not 24, 183, 3. Under a tenth they are 18, 192, 0, not 17, 192, 1. There are 120 distinct games per limit, with an advantage in 14 (no limit), 7 (twelfth) and 10 (tenth).
- **A fix must:** give mirror images one verdict, and say whether a count is of placements or of distinct games.

### 3. Figure 4c shows the searched placement as a third game of equal standing

- **Where:** `experiments/make_figures.py:335–357`; `results/figures/fig4_counterpoint_game.png`.
- **What it shows:** the title "The gain is 1.4 to 2.5 percentage points in three diatonic games", with "E3–E4 under C4–C5 (≤ 12th) +1.8" beside the generic and the C major game. Nothing in the figure says that this row is the best of 210 searched placements, or that the placement declared in advance has no advantage under that limit.
- **A fix must:** mark the row as found by search in the figure itself, or remove it.

### 4. A game verdict can come from a bootstrap, against the stated procedure

- **Where:** `hardware/analyze_run.py:6` ("no verdict uses a bootstrap") against lines 69–75 of the same file; README.md:85; `qharmony/suite.py:296–298`.
- **Smallest input:** counts in which the circuit `step_generic_l0_u0` has 4,095 shots and every other circuit 4,096. I ran `suite.summarize_counts` on such counts: the keys `step_generic_win_shots` and `step_cmajor_inherited_win_shots` are absent. Lines 74–75, which I read and did not run, then take the verdicts of those two games from `suite.bootstrap`, at a fixed 95% whatever `--alpha` is.
- **A fix must:** give no verdict in that case, or use a limit that is valid for unequal shot counts, and make line 6 true.

### 5. P11 is stated without the condition that its proof uses

- **Where:** PROOFS.md:246–248 (statement) against 251–254 (proof: the condition "holds here"); `qharmony/states.py:148` ("the binomial has the heaviest tails").
- **Smallest input:** two questions, one shot each, success rates 0.0251 and 0. The lower limit exceeds the true rate 0.01255 whenever there is a win. That has probability 0.0251, above 2.5%. With equal rates it is 0.02494.
- **Extent:** on a grid of 400 run sizes by 5,200 rates, the proof's condition fails only where one win in the whole run has probability below 2.5%. By symmetry the upper limit needs one loss to be at least that likely. The planned runs are nowhere near either corner.
- **A fix must:** put the condition into the statement, and reword the docstring.

### 6. One credit is wrong, and the method is credited to sources the reference list marks as not read

- **Where:** PROOFS.md:176–177 and PLAN.md:53; README.md:209–212.
- **What is wrong:** PLAN.md:53 credits "spectral-norm bounds for cyclic Bell expressions" to [Braunstein and Caves 1990](https://doi.org/10.1016/0003-4916%2890%2990339-P), and PROOFS.md:176–177 cites it in the sentence that states that bound. The paper contains no such bound. Its Section 4 derives the chained inequality from local realism, credits earlier derivations (among them [Pearle 1970](https://doi.org/10.1103/PhysRevD.2.1418) (not read in full)), and evaluates one strategy: a maximally entangled pair measured along coplanar, equally spaced directions, which reaches N cos(π/N) against the local bound N − 2. It presents that geometry as the best one and proves no upper bound over all states and measurements. It uses no matrix norm and cites no work of Tsirelson. The upper bound came later: [Wehner 2006](https://doi.org/10.1103/PhysRevA.73.022110) for the chained inequality, and [Cleve, Høyer, Toner and Watrous 2004](https://doi.org/10.1109/CCC.2004.1313847) (not read in full) for the odd cycle game. The package's sentence also omits that game, the closest earlier example, although the README lists the paper.
- **A fix must:** cite Braunstein and Caves for the chained inequality and its equally spaced strategy, cite for the bound a source that contains it, and cite no step from a source that was not read. The Prior art section gives the wording I would allow.

### 7. A docstring names a result file of a real device that does not exist

- **Where:** `hardware/analyze_run.py:3–4`: `results/hardware/ibm_kingston_20261210T031500Z.json`.
- **Why it counts:** the archive has no `results/hardware/` folder, and the name carries a real device and the date 10 December 2026. The brief asks that no file name suggest a device run. README.md:65–66 gives the same commands with `<file>.json`.
- **A fix must:** use the placeholder.

### 8. E9 gives two different grounds for one "no"

- **Where:** RESULTS.md:272 against the table row at RESULTS.md:311.
- **What is wrong:** the text says the chromatic stepwise game is decided by a closed form. The row says "level-1 relaxation = classical value (numerical)" and prints a relaxation value of 0.666666, below the classical 0.666667. An upper bound cannot be below the classical value.
- **A fix must:** state one ground in both places. T12 with C12.1(i) supplies it: the constant Fourier coefficient is dominant, so the value is exactly 2/3.

### 9. The test suite never exercises C12.2(iii)

- **Where:** `tests/test_cyclic.py:128–138`, which checks the criteria for 3 to 8 degrees.
- **Why:** the only size there that is 4 mod 8 is n = 4, where no system meets the hypothesis of (iii). The first size where it applies is n = 12. That size is covered by `experiments/e12_cyclic_family.py` and by my script, not by a test.
- **A fix must:** test (iii) at n = 12, or say that the experiment is its only check.

### 10. Reference details

- README.md:205: Ruskai 2002 has an erratum, [Ruskai 2005](https://doi.org/10.1063/1.1824214) (not read in full), that the entry does not mention.
- README.md:192: the full title of Kirke 2019 is "Applying Quantum Hardware to non-Scientific Problems: Grover's Algorithm and Rule-based Algorithmic Music Composition".
- README.md:190: Abdyssagin and Coecke is now published, [Abdyssagin and Coecke 2026](https://doi.org/10.1140/epjs/s11734-026-02615-1) (not read in full), Eur. Phys. J. Spec. Top. 235, 10153.

## Prior art

The entangled value in C10 and C15 is a corollary of known results. What I did not find elsewhere is the reduction of the rules to a circulant problem, the criteria for the classical value, and the census. The table gives the closest work for each claim, how much of it I read, and the wording I would allow.

| Claim | Closest prior work, and how much I read | What it already gives | Wording I would allow |
| --- | --- | --- | --- |
| C10, C15: entangled value, T7 and T12(b) | [Epping, Kampermann and Bruß 2013](https://doi.org/10.1103/PhysRevLett.111.240404). Read: arXiv version, Theorems 1 and 2 and Example 8; proofs not checked. | For a correlation Bell expression with M1 by M2 coefficient matrix g, the quantum value is at most √(M1 M2) times the largest singular value of g, with a necessary and sufficient condition for equality. Example 8 is the chained inequality. | "By the singular-value bound of Epping, Kampermann and Bruß, which is tight for a circulant matrix, the entangled value is c0 plus the largest Fourier coefficient of the profile over the number of consonances." |
| Same | [Wehner 2006](https://doi.org/10.1103/PhysRevA.73.022110). Read: arXiv version, abstract, introduction and the eigenvalue claim. | The bound 2n cos(π/2n) for the chained inequalities, proved by a semidefinite program from the eigenvectors of a matrix that is circulant but for one sign. | Credit the bound for the chained inequalities to this paper. |
| Same | [Cleve, Høyer, Toner and Watrous 2004](https://doi.org/10.1109/CCC.2004.1313847) (not read in full). Read: arXiv version, Section 3.2 only. | The odd cycle game: questions on Z\_n, an XOR game, classical value 1 − 1/2n, quantum value cos²(π/4n) with one maximally entangled qubit pair measured at equally spaced angles. | "The odd cycle game is the best-known game with this cyclic structure." |
| Same | [Braunstein and Caves 1990](https://doi.org/10.1016/0003-4916%2890%2990339-P). Read in full: the PDF the author supplied. | Section 4 derives the chained inequality from local realism and credits earlier derivations, among them [Pearle 1970](https://doi.org/10.1103/PhysRevD.2.1418) (not read in full). It evaluates one strategy: coplanar, equally spaced directions on a maximally entangled pair, reaching N cos(π/N) against the local bound N − 2. It has no upper bound over all quantum strategies, no matrix norm and no reference to Tsirelson. | Cite for the chained inequality, together with Pearle 1970, and for the equally spaced strategy, which the strategy of T12(b) follows. Not for a bound. |
| Same | [Tsirelson 1987](https://doi.org/10.1007/BF01663472) (not read in full). Not opened. | The vector form of quantum correlations that all of the above use. | As the package has it. |
| C15: cyclic symmetry in general | [Güney and Hillery 2014](https://doi.org/10.1103/PhysRevA.90.062121) (not read in full). Abstract only. | Bell inequalities generated by actions of single-generator groups on product states. | One sentence of related work. I could not judge the overlap from the abstract. |
| C16: forced correlations, C12.3 | [Šupić, Augusiak, Salavrakos and Acín 2016](https://doi.org/10.1088/1367-2630/18/3/035013), [Ostrev 2016](https://doi.org/10.26421/QIC16.13-14-6), [Miller and Shi 2013](https://doi.org/10.48550/arXiv.1207.1819), [Slofstra 2011](https://doi.org/10.1063/1.3652924) (none read in full). Abstracts only, arXiv versions. | The state and measurements that maximally violate a chained inequality are unique (Šupić et al.). Every XOR game has relations that characterise its optimal and near-optimal strategies (Ostrev; Slofstra), and a criterion for robust self-testing (Miller and Shi). | "C12.3 is the known rigidity of correlation Bell expressions, the kind that XOR games give, applied to the circulant expression of T12 and proved here directly. No robust version is claimed." |
| C10: counterpoint as a game | [Souma 2026](https://doi.org/10.1140/epjs/s11734-026-02577-4) (not read in full); [Samory, Mandanici, Canazza and Peserico 2014](https://www.icmc14-smc14.net/images/proceedings/PS3-B07-TheCounterpointGame.pdf) (not read in full). Each through a tool's account of the page or PDF. | Souma: a quantum game of the Eisert–Wilkens–Lewenstein kind fitted to two Bach inventions, with no referee and no private questions. Samory et al.: counterpoint rules enumerated as a constraint problem. | "To our knowledge, the first nonlocal game whose winning condition is a counterpoint rule set." |
| C15, C16: the interval profile and its transform | [Lewin 1959](https://doi.org/10.2307/842856), [Quinn 2006](https://doi.org/10.1353/pnm.2006.0010), [Amiot 2016](https://doi.org/10.1007/978-3-319-45581-5), [Yust 2015](https://doi.org/10.1007/978-3-319-20603-5_22) (none read in full). Yust: abstract; the others not opened. | The discrete Fourier transform of pitch-class sets and of interval functions on Z\_n is a standard tool of music theory. Yust's abstract treats the transform of Lewin's interval function. | "The profile is a signed weight on interval classes, analysed with the transform that music theory already uses." The transform must not be presented as new. |
| P11 | [Hoeffding 1956](https://doi.org/10.1214/aoms/1177728178) and [Clopper and Pearson 1934](https://doi.org/10.1093/biomet/26.4.404) (neither read in full). Not opened. | The comparison of a sum of unequal trials with a binomial, under the condition that the proof of P11 quotes. | As the package has it, with the condition in the statement. |

Three things I did not find stated anywhere: that the three rules cancel every single-voice term for all C and P (L12 and the first line of T12); the criteria C12.1 and C12.2 for when written plans fall short; and the census. My search was not systematic, so "to our knowledge" is the strongest wording available.

The interval profile itself I did not find under another name. The circle of fifths is a relabelling of the dominant frequency: on seven degrees, frequency 2 orders the degrees by fifths because 2 × 4 = 1 mod 7, as PROOFS.md says at C12.4.

### The package's reference list

All 46 DOIs in README.md resolve. The 33 Crossref records and the 13 arXiv records match the titles, authors and years given, apart from the details under Errors 10. Three entries have no DOI: the Samory et al. PDF opens and matches, and I did not check Open Music Theory or Fux. Whether a source says what the package takes from it was checked only for the sources in the table above.

Coverage: I read Braunstein and Caves 1990 in full from the author's PDF, and Epping et al., Wehner and Cleve et al. as text extracted from the arXiv PDFs, in the parts named. Souma 2026 and Samory et al. reached me as a tool's account of the page and not the text itself, so any detail from them needs checking against the paper. No literature database was connected; the search ran on the web and arXiv.

## Scope and wording

The title fits, and C10 should lead with T12 as the theorem behind it. The scope is right once five phrases are narrowed and four facts are added.

### What leads

- Lead with C10: one game, exact values, a closed form, one qubit pair. State T12 next as the reason, then C16 as the reading of the optimum.
- Keep C11 as the check that the result does not depend on treating all fifths alike, and C14 as an existence result found by search. Neither should carry a headline.
- The title "A Nonlocal Game for Stepwise Diatonic Counterpoint" is accurate and should not grow to cover the family. Decision 9 in PLAN.md already recommends this.

### Too broad: narrow these

| Now | Where | Why | Wording I would allow |
| --- | --- | --- | --- |
| "12 keep an advantage under a perfect twelfth" | PLAN.md:93 | Errors 1 and 2. | "Under a twelfth, 12 of the 210 placements (7 distinct games) have an advantage; 5 of them also have one without the limit." |
| "The optimal correlations are forced", with no qualifier | PLAN.md:42 and :95 | PROOFS.md already says that a shortfall of 0.001 lets a correlation be off by 0.45. The whole gain is 0.025. | "At the exact optimum the correlations are unique. A strategy 0.1 percentage points short can differ in a correlation by 0.45." |
| "the circle of fifths" as the finding | PLAN.md:43 and :95; Figure 5c | On seven degrees every optimum lies on one of three circles: steps, thirds or fifths. Among the 1274 systems with an advantage the split is 329, 511 and 434. Allowing parallel fifths moves the optimum to the step circle. Allowing parallel octaves, or admitting the fourth as imperfect, moves it to the circle of thirds. | "For the counterpoint rules the dominant frequency is 2, which orders the degrees by fifths, six perfect and one diminished." Then say which rule selects it. |
| "An advantage is common" | Figure 5d; RESULTS.md:493 | The count is over labelled pairs (C, P), most of which no musician would call a consonance system, as README.md:167 says. | The README's own phrase: an advantage is not special. |
| "1274 of 2186" and "the 785th largest of the 1274" | PLAN.md:40 and :94; PROOFS.md:391–393 | The 2186 are labelled pairs. Relabelling the upper voice's notes turns one into another without changing the game. There are 314 distinct games, 182 with an advantage. | "1274 of 2186 labelled systems, 182 of 314 distinct games"; "its gain ranks 113th of the 182, level with three others". |

### Too narrow: these can be said

- C12.2(i) holds for every correlation Bell expression with a real circulant coefficient matrix of odd order, rule-derived or not. Its proof uses only that a sum of an odd number of signs is not zero.
- The upper bounds can be reported tighter. My certificates lie within 2 × 10⁻⁹ of the best strategies for C11 and C14, against 7 × 10⁻⁸ to 3 × 10⁻⁷ in the package.
- For the placement declared in advance the threshold can be named: no advantage up to a limit of 20 semitones, an advantage from 21, a major thirteenth.

### To add

- The mirror symmetry of the ranged games (Errors 2), with counts in distinct games.
- The local dimension behind each "yes". One qubit pair reaches 51 of the 53. The other two, both with a gain below 0.01 percentage points, I reached only with local dimension 3 or more.
- For the family counts, the share among systems whose unison is perfect: 373 of 729 on seven degrees, 51%.
- One sentence saying that the paper contains no algorithm and claims no speed-up, because the committed topic names quantum algorithms.

### Inside the committed topic

The package stays inside the second half of the topic and does not deliver the first. "Entanglement as a model for harmonic relationships" describes C10 and C16 fairly as long as "model" is kept: the claims concern a game built from interval rules, not how harmony works or is heard. "Quantum algorithms for music theory analysis" is not what this paper contains, and the README already says no speed-up is claimed.

### Strength of words

- "Certified" is earned for the upper bounds and for the witness.
- "Advantage" should always come with its size: 1.4 to 2.5 percentage points in a one-move game.
- "Found by search" belongs wherever E3–E4 under C4–C5 appears, the figure included.
- "To our knowledge" belongs on every claim of novelty.

## Not checked

Each gap is listed with its reason. The third and fourth bear on the counts behind C14; the others bear on no number in the ten claims.

- **C1 to C9, C12 and C13, and experiments E1 to E8.** They are outside this review's list. I ran the test suite, which passes, and did nothing more on them.
- **The package's own certificates.** I did not re-verify its exact fractions. I computed my own bounds instead. Each of mine lies below the package's, which shows that the package's bounds are valid, not that its arithmetic is right.
- **"No" verdicts that rest on a linear program.** For 541 of the 630 rows, "no" means that the no-signalling value equals the classical value. I recomputed all of them in floating point and they agree to 10⁻⁵ wins. Neither the package nor I certify them in exact arithmetic.
- **Two games stay undecided:** C3–E4 under G4–B5 with no limit, and its mirror image F3–A4 under C5–E6. My best strategy wins 43.0000006 against 43, in local dimension 3, far below the package's threshold.
- **Sources I could not open:** Tsirelson 1987, Hoeffding 1956 and the music-theory sources.
- **Whether each README source says what the package takes from it,** beyond the sources in the Prior art table.
- **Hardware and figure code.** `hardware/run_hardware.py` was not run. `hardware/analyze_run.py` and `experiments/make_figures.py` were read, not run. I looked at Figures 2 to 5 as images, and not at Figure 1.
- **Tests other than `tests/test_cyclic.py` and the pooled-interval test** were run, not read.
- **The musical reading of the rules.** I checked that each game is what the rule text says. Whether one step per voice with uniformly drawn verticals is a fair abstraction of first species needs a musician.
- **The order of the work.** That Part A of E9 was fixed before any game was computed cannot be checked from the archive, as the README says.

## Verification script

`verify_review2.py` is one file that rebuilds every game from the rule text and prints the numbers this report relies on. It does not import the package, and it ran clean in all three modes.

| Command | What it covers | Checks | Time here |
| --- | --- | --- | --- |
| `python verify_review2.py` | Sections A to F, with no file of the package | 35, none failed | about 3 minutes |
| `python verify_review2.py --pkg <folder>` | Adds the two stored strategies, the 630-row table and my search on the 57 games the table marks yes or undecided | 42, none failed | about 5 minutes |
| `python verify_review2.py --pkg <folder> --bounds` | Adds my own upper bound for the 16 "no" verdicts that rest on a bound | 43, none failed | about 11 minutes |

It needs numpy, scipy and cvxpy with the Clarabel solver. With `--pkg` it reads three result files and runs no code of the package.

- **A, the family.** The generic game by exhaustion. T12(a) against all pairs of plans for 9,822 systems. T12(b) against my semidefinite program and the Born rule. All 797,138 systems against C12.1, C12.2 and the hypothesis of C12.3. What the seven-degree counts count.
- **B, the optimum.** The 14 optimal plans as cuts, the range of every correlation near the optimum, and less entangled states.
- **C, upper bounds.** My own relaxation, evaluated in exact rational arithmetic, with positivity proved in integers by a route different from the package's.
- **D, pitches.** Exact C major, the ranged games, the limit sweep for the declared placement, the stored strategies, the search table and its mirror symmetry.
- **E, statistics.** The pooled interval by exact convolution, with the corner case of Errors 5; the entropy bound and its false-certification rate.
- **F.** The bulk bound of P8 and the spelling table of E11.

The strategy searches are randomised with fixed seeds. Every value they print belongs to an explicit strategy scored by the Born rule, so it is a valid lower bound whatever the seed. On another linear-algebra library the last digits can differ, and so can the local dimension at which the two marginal games first succeed.
