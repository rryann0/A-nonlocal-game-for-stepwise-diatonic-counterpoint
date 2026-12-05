# A nonlocal game for stepwise diatonic counterpoint: code and results

Companion code for the QSound paper. The lead result: when two voices must each choose their next note knowing only
their own, stepwise first-species counterpoint on the diatonic scale is obeyed more often by voices that share an
entangled pair than by any voices that follow pre-agreed plans (23 of 28 verticals against 23.70 of 28 on average,
exactly, and optimally). The same calculation gives a closed form for every choice of consonant and perfect intervals
on a cyclic scale, says which choices give an advantage, and shows that the best measurement directions on the diatonic
scale are ordered by fifths (checked, with corrections, in a second review and again in a third). Around it: the same question for exact C
major and for real pitch ranges, the background that connects harmonic rules to entangled states and to the Fourier
analysis of pitch-class sets, and the circuits, noise analysis and run scripts for trying the game on IBM hardware.

Everything here was written and computed from scratch. No earlier circuit, draft or dataset is used, and **nothing has
been run on a quantum computer**. Wherever a device is named below, the numbers are simulations of a noise model.

- `PLAN.md`: the scope, what is new and what is not, the claims, the paper outline, the experiment plan, open decisions.
- `PROOFS.md`: the statements with their proofs.
- `RESULTS.md`: every headline number, generated from `results/`.
- `REVIEW_RESPONSE.md`: what the independent review found and what was done about each point.
- `review/`: the review and the reviewer's verification script, unchanged. `REVIEW_PROMPT.md`: the brief the reviewer got.
- `review2/`: the second review, by two independent reviewers, with their verification scripts, unchanged. `REVIEW2_RESPONSE.md`: what each found and what was done about it. `REVIEW_PROMPT_2.md` and `REVIEW_PROMPT_2_ASTRA.md`: the briefs they were given.
- `review3/`: the third review, of the draft of the paper against this package, by the same two reviewers working
  separately, with their scripts and outputs, unchanged. `REVIEW3_RESPONSE.md`: what each found and what was done
  about it. `REVIEW_PROMPT_3.md`: the brief they were given.
- `READER_BRIEFS.md`: two short briefs for the human readings that the reviewers ask for before the paper is posted,
  one for a reader in quantum information and one for a counterpoint teacher.
- `results/figures/`: Figures 1 to 5.
- `paper/`: the draft of the paper, revised after the third review (`paper.pdf`, seven pages: six of text, one of
  methods and references; source `paper.tex`) and `check_numbers.py`, which recomputes or looks up every number in
  the draft and fails if the draft prints something else. Two red notes in the draft are for the author: the
  repository address and his own account of what he did and checked.

All three rounds of review were done by AI models (GPT-6.2 Astra and Claude Fable 5.2, the model that also wrote the
proofs and the code). No human specialist has read this work.

## Install and check

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python -m pytest tests            # 114 tests, about five minutes
python paper/check_numbers.py     # every number in the draft, a few seconds, standard library only
```

Developed with Python 3.13, Qiskit 2.6.3, Qiskit Aer 0.18.4, qiskit-ibm-runtime 0.52.1 and cvxpy 1.9.4 (Clarabel, SCS and HiGHS solvers).
The semidefinite solver prints accuracy warnings on some games. No result depends on its accuracy: every claimed
advantage rests on a classical value counted in integers (`rulegame.classical_wins_exact`) and an explicit strategy
that is confirmed by the exact score of a strategy with rational entries (`rulegame.exact_strategy_value`), and every
upper bound that is quoted is checked in exact integer arithmetic (`rulegame.certified_upper_bound`, PROOFS.md P10).
The only classical values that rest on an integer-programming solver belong to six games on the shared range C3-C5
with leaps; one of them has a plan that wins every round, the other five are reported as undecided (E14 Part C).

## Reproduce

```bash
python experiments/e01_gate_patterns.py            # three common gate patterns and what their outputs show
python experiments/e02_rule_states_12tet.py        # interval rules in 12-TET, all 4095 of them
python experiments/e03_first_species.py            # first-species counterpoint as a rule state
python experiments/e09_counterpoint_game.py        # counterpoint rules as a game: 30 games (about 10 minutes, 2 GB of memory)
python experiments/e10_spacing_limit.py            # the same with a limit on the distance between the voices (about 16 minutes, up to 5 GB of memory)
python experiments/e11_interval_spelling.py        # the seven-note scales with intervals judged by spelling as well as size
python experiments/e12_cyclic_family.py            # every consonance system on a cyclic scale: closed form and classification (30 seconds)
python experiments/e13_structure.py                # what the game is made of: the odd cycle game inside it, exact C major (90 seconds; needs E9's results)
python experiments/e14_third_review.py             # checks made in answer to the third review (two minutes; needs the results of E9, E10, E12 and E13)
python experiments/e04_suite_ideal.py              # the 95 hardware-ready circuits, exact
python experiments/e05_games.py                    # classical bounds of the stylised games, by enumeration
python experiments/e06_noise_thresholds.py         # exact noisy distributions and thresholds (a noise model)
python experiments/e07_device_snapshots.py         # rehearsal on four simulated IBM device snapshots
python experiments/e08_grover_counterpoint.py      # optional: Grover against dynamic programming
python experiments/make_figures.py                 # Figures 1-5
python experiments/write_results_summary.py        # RESULTS.md
```

E9 and E10 each need several gigabytes of memory for their largest games; run them one after the other.
E9 runs before E4, E6 and E7 because it writes the measurement angles of the C major game
(`qharmony/data/cmajor_planar_strategy.json`, also shipped). E7 replays the counts in `results/snapshots/*.json` if they
are present and only redoes the analysis; delete them to simulate the snapshots again (several minutes).

## Run on hardware (not yet done)

```bash
python hardware/run_hardware.py --backend fake_kingston                 # rehearsal on a simulated snapshot, no account needed
python hardware/run_hardware.py --backend auto --groups chsh step --rounds 4    # 59 two-qubit circuits on the least busy real device
python hardware/run_hardware.py --backend auto --groups magic z4 z8 tet12 pcset species
python hardware/analyze_run.py results/hardware/<file>.json                     # re-analyse a saved run
python hardware/analyze_run.py results/hardware/<file>.json --alpha 0.0167      # three counterpoint claims judged jointly
```

Save the IBM Quantum credentials once in your own terminal with `QiskitRuntimeService.save_account(...)`; the scripts
never read or print the token. Each run writes one JSON file with the raw counts of every circuit (per round when
`--rounds` is used), the job id, the device's calibration medians and their time stamp, the software versions, the
order in which the circuits were submitted and the compiled gate counts.

What the analysis of a run does and assumes:

- **One compiled preparation, several measurements.** Circuits that share a state preparation (both bases of a rule
  state, every question of a game) are built from one compiled preparation followed by their own compiled measurement
  part on the same physical qubits. This removes differences of compilation. It does not make the physical states
  identical: the device can drift between circuits.
- **Fixed qubits for the games.** The entangled pairs sit on the best line of neighbouring qubits by calibration.
- **Shuffled rounds.** With `--rounds N` the shots of every circuit are split into N rounds, each with the circuits in
  a fresh random order, so that slow drift does not fall on particular questions; the analysis prints every game's
  success rate by round.
- **No error mitigation.** Raw counts only.
- **Finite-sample statistics without a bootstrap.** A game claim is tested on the pooled wins of its circuits: it
  "holds" when the count reaches the smallest count that a game at the classical bound reaches with probability at most
  2.5%, and "fails" at the corresponding lower count (PROOFS.md P11). The test is valid although the circuits have
  different success probabilities, under a condition that the code checks and that holds whenever a run has more than
  a handful of shots; circuits with unequal shot counts get no verdict. The Clopper-Pearson interval is printed for
  information. That test rests on a theorem of Hoeffding (1956, read in full); the analysis also says whether the
  count reaches a stricter threshold whose three-line proof is in PROOFS.md and cites nothing. An entanglement certificate uses a certified 95% upper bound on the witness, computed from the shots
  that fall outside the outcomes the rule predicts (PROOFS.md P6'); the entropy estimates are printed for information
  and decide nothing. Two earlier procedures are gone: bias-corrected entropies with a bootstrap interval could
  certify a product state (first review), and an unconditional one-sided limit on the pooled wins, with a bootstrap
  fallback for unequal shots, could fail (second review).
- **One claim at a time.** Each verdict is at the 95% level for that claim. A statement about several games or devices
  at once needs a correction for their number.

## Layout

```
qharmony/
  pcsets.py        pitch-class sets on Z_N: interval function, DFT, set classes (plain numpy, classical music theory)
  states.py        rule states: Schmidt spectrum, entropies, note and Fourier statistics, the two-basis witness and its
                   finite-sample certificate, binomial confidence limits
  counterpoint.py  first-species counterpoint as a transition system; counts; entanglement across cuts; uniform sampler
  games.py         stylised relative-motion (XOR) games and the magic square: classical values by enumeration, quantum values
  rulegame.py      counterpoint rules as a game without communication: exact classical value, no-signalling value (linear
                   program), NPA relaxations (semidefinite programs), upper bounds checked in exact arithmetic, see-saw
                   search, closed form for circulant correlation games; integer counts of written plans, exact scores
                   of explicit strategies, a name-free signature for telling when two ranged games are the same
  cyclic.py        the family of stepwise games on a cyclic scale (any consonant and perfect interval classes): interval
                   profile, closed-form entangled value, exact classical value, criteria, classification of all systems
  circuits.py      gate-level constructions: rule states on Z_4, Z_8 and Z_12 (= Z_4 x Z_3), Fourier measurement, games
  audit.py         entanglement audit of any circuit; three common gate patterns built from scratch
  noise.py         exact noisy distributions (density matrix), readout error, thresholds
  suite.py         the 95-circuit experiment suite and its scores
  runner.py        compile and run the suite on a device or a simulated device snapshot
  grover.py        optional search task
  data/            the measurement angles of the C major game, written by E9
experiments/       one script per experiment (E1-E14), the figures, the results summary
hardware/          run_hardware.py, analyze_run.py
tests/             114 tests; each is one claim checked exactly or exhaustively, or one statistical guarantee checked on a boundary case
results/           CSV and JSON outputs, raw counts of the simulated snapshots, strategies (e10_strategies/: one for every
                   ranged game with an advantage), figures
review/            the first independent review and the reviewer's script, unchanged
review2/           the two second reviews with their scripts and one output file, unchanged
review3/           the two third reviews (of the draft) with their scripts and outputs, unchanged
paper/             the draft of the paper (paper.tex, paper.pdf) and check_numbers.py; build with
                   `cd paper && latexmk -pdf paper`, or run `pdflatex paper` three times (the figures are read from
                   results/figures/)
```

## Conventions

- A register of n qubits holds the integer sum_i bit_i 2^i (qubit 0 least significant), as in Qiskit.
- An outcome distribution is an array over the classical bits of a circuit, voice A in the low bits.
- Z_4 is the minor-third cycle C, E-flat, F-sharp, A inside 12-TET; Z_8 is 8-tone equal temperament; Z_12 is stored as
  (pitch class mod 4, pitch class mod 3), that is, which augmented triad and which diminished-seventh chord.
- Fourier transform: F[k, a] = exp(-2 pi i k a / N) / sqrt(N). Both voices use the same transform, so the Fourier
  outcomes of a rule state satisfy k_A + k_B = 0 (mod N).
- Gate errors are average gate infidelities, as in device calibration data.
- In the counterpoint games a scale degree is numbered from 0 (C in C major); answer 0 is one step up, answer 1 one step
  down; a strategy's +1 outcome (measured bit 0) means "up".
- "Achieved", "certified" and "relaxation value" have fixed meanings: see the top of `RESULTS.md`.

## Assumptions and limits

- **What the game is.** One move. The referee draws a valid vertical uniformly at random; each voice knows only its own
  note; there is no cantus known in advance, no listening, no sequence of rounds. With both notes known to one mind every
  playable vertical has a legal answer. The numbers measure the cost of that lack of information and nothing else about
  counterpoint.
- **How large and how general.** With the best strategies the advantage is 1.4 to 2.5 percentage points on the
  pitch-class circle (generic intervals 2.5, exact C major 1.4). Among the scales and rules of E9 it was found for the
  diatonic collection only; the seven other pitch collections tested there have none, except the chromatic scale with
  repeated notes, which is undecided. It disappears when the voices may leap and repeat notes: in each of the three
  declared pitch ranges a written plan then wins every round. With real pitch ranges and stepwise motion it depends on
  where the ranges sit and on the spacing limit, and a limit can create an advantage as well as remove one: under a
  perfect twelfth, 12 of the 210 placements searched have an advantage that was found (7 different games; up to 1.8
  percentage points, proved to be the largest of that search; the other eleven gain 0.16 to 1.56), 194 provably have
  none, 4 are only bounded below 1e-6, and the placement declared in advance has none (E10). Without a limit that
  placement gains 0.34 percentage points.
- **Rule choices.** Both voices must step, which is the choice that makes the game and is no rule of the species.
  Fourths and tritones dissonant, except that the generic game counts B-F as a fifth; no unison when the voices share
  a range; no parallel perfect consonances; no similar motion into a perfect consonance, without the exceptions some
  teaching allows (a rule that never decides a move in the stepwise games on the diatonic scale: E14 Part A);
  intervals of non-diatonic scales judged by semitones, not by spelling. PLAN.md lists what a musician should check.
- **The referee.** Every valid vertical is asked equally often. A referee who asks fifths more often than sixths
  can remove the advantage altogether (PROOFS.md, "Other referees").
- **Hardware.** A single chip is not a Bell test: the two qubits are not separated, and the circuits for different
  questions are run in blocks. If a device run gives a game score above the classical bound, that will show that this
  device, trusted to implement these circuits without communication between the two qubits after the questions are
  set, produces correlations no written plan can; it will not rule out explanations that a loophole-free test rules out.
- **The two-basis certificate** trusts the measurements. On the 12-tone registers it discards outcomes outside the
  twelve encoded pitch classes and assumes that this filter is the same operation in both measurement settings; for a
  noisy device that is an assumption, and without it the certificate proves nothing (PROOFS.md P6').
- **Simulated snapshots** are noise models built from past calibration data. They are predictions, not hardware
  results; they include no drift, crosstalk or calibration error, and their intervals describe shot noise only.
- **Numerical optimisation.** We know no closed form for the entangled value of exact C major or of the ranged games.
  Three of them (exact C major, C3-C4 under C4-C5 without a limit, E3-E4 under C4-C5 under a twelfth) are bracketed by an
  explicit strategy and an upper bound checked in exact arithmetic, less than 1e-6 apart; the other ranged positives
  rest on explicit strategies alone, which are stored. Every stored strategy is confirmed by the exact score of a
  strategy with rational entries next to it, so each advantage is an exact number above an integer count. The upper
  bounds are for quantum strategies (a behaviour without signalling can win more) and are recomputed when the scripts
  run; the dual matrices behind them are not archived. Two games of the E9 survey and two placements of the E10
  search are undecided.
- **Provenance of the survey.** Part A of E9 was fixed before any game was computed; that is a statement about the order
  of the work, which the archive cannot prove. Part B of E9 and all of E10 were chosen after seeing earlier results
  and are reported in full. An exhaustive table supports "an advantage exists here"; it does not measure how common
  an advantage is among musical rules or question distributions.
- **The cyclic family (E12, PROOFS.md section 8)** was added after the first review and checked, with corrections, in the second and the third.
  It concerns pitch classes on a circle, one step per voice and uniformly drawn verticals; it says nothing about
  pitch ranges, leaps or longer passages. Its bound is a known one applied to a rule-derived payoff. That 58% of the
  consonance systems on seven degrees have an advantage is a count over all subsets, most of which no musician would
  call a consonance system; it shows that an advantage is not special, not that it is musically typical.
- No computational speed-up is claimed anywhere, and nothing here concerns how the music is perceived.

## References

Papers marked (not read in full) were used only for a standard statement, for the credit of a known result, or as
background. Those without the mark were read through an automatic account of their full text, not line by line,
unless the entry says that the paper's own text was read here. Entries that begin "named by the second review" or
"named by the third review" were found by the reviewers; they are listed so that the paper can place itself against
them.

Closest prior work on counterpoint as a game
- Samory, Mandanici, Canazza and Peserico 2014, The Counterpoint Game: Rules, Constraints and Computational Spaces, Proc. ICMC|SMC 2014. https://www.icmc14-smc14.net/images/proceedings/PS3-B07-TheCounterpointGame.pdf (extracts 24 rules from treatises and enumerates the valid cantus firmi and counterpoints; "game" is a framing word: no players, private information or payoff, and nothing quantum)
- Souma 2026, Quantum game-theoretic interpretation of harmonic dynamics in contrapuntal structures, Eur. Phys. J. Spec. Top. 235, 10117. https://doi.org/10.1140/epjs/s11734-026-02577-4 (an Eisert-Wilkens-Lewenstein quantum game fitted to two of Bach's two-part Inventions: for each voice two harmonic contexts, tonic and dominant, as settings and "chord tone or not" as outcome, with a CHSH expression as payoff and the players' moves passing through a joint entangling and disentangling gate; no referee who draws private notes, no win condition derived from counterpoint rules. The nearest precedent. Open access; read here through an account of its full text)
- Agustín-Aquino, Junod and Mazzola 2015, Computational Counterpoint Worlds, Springer. https://doi.org/10.1007/978-3-319-11236-7 (not read in full: publisher's description only. Named by the third review: Mazzola's counterpoint model also starts from a division of the interval classes into consonances and dissonances and varies it; its rule sets have not been compared with the census of E12)
- Open Music Theory, First-species counterpoint. https://viva.pressbooks.pub/openmusictheory/chapter/first-species-counterpoint/ (the source used for the spacing limit; as the second review reads it, the chapter prefers the voices within an octave, allows brief excursions beyond a tenth and gives a twelfth as the outer limit)

Prior quantum-music work
- Putz and Svozil 2017, Quantum music, Soft Computing 21, 1467. https://doi.org/10.1007/s00500-015-1835-x
- Dobrian and Hamido 2024, Intro to Quantum Harmony: Chords in Superposition. https://doi.org/10.48550/arXiv.2404.13140 (not read in full)
- Dobrian and Hamido 2026, Techniques for quantum-computing-aided algorithmic composition: experiments in rhythm, timbre, harmony, and space, Eur. Phys. J. Spec. Top. 235, 10127-10140. https://doi.org/10.1140/epjs/s11734-026-02609-z (the journal version, found by the third review, of the preprint https://doi.org/10.48550/arXiv.2505.20565, which is the text that was read)
- de Dios Rodriguez et al. 2025, The Sound of Entanglement. https://doi.org/10.48550/arXiv.2509.08892
- Carney 2025, Qubit Instrumentation of Entanglement. https://doi.org/10.48550/arXiv.2509.18340 (not read in full)
- Seo and Montiel 2026, Density Matrix RNN. https://doi.org/10.48550/arXiv.2601.04592
- Kirke 2026, HHL with a Coherent Fourier Oracle. https://doi.org/10.48550/arXiv.2604.20882
- Abdyssagin and Coecke 2026, Quantum concept music from categorical quantum mechanics: musical incarnation of entanglement, Eur. Phys. J. Spec. Top. 235, 10153-10169. https://doi.org/10.1140/epjs/s11734-026-02615-1 (not read in full; preprint arXiv:2510.05391)
- Blencowe, Casey and Tan 2025, Notes on Quantum Soundscapes and Music. https://doi.org/10.48550/arXiv.2504.04624 (not read in full)
- Kirke 2019, Applying quantum hardware to non-scientific problems: Grover's algorithm and rule-based algorithmic music composition. https://doi.org/10.48550/arXiv.1902.04237 (not read in full)
- Kirke 2020, Testing a hybrid hardware quantum multi-agent system architecture that utilizes the quantum speed advantage for interactive computer music, J. New Music Research 49, 209. https://doi.org/10.1080/09298215.2020.1749672 (not read in full)
- Miranda and Basak 2021, Quantum Computer Music: Foundations and Initial Experiments. https://doi.org/10.48550/arXiv.2110.12408 (not read in full)
- Miranda (ed.) 2022, Quantum Computer Music, Springer. https://doi.org/10.1007/978-3-031-13909-3 (not read in full)
- Arya et al. 2022, Music Composition Using Quantum Annealing. https://doi.org/10.48550/arXiv.2201.10557 (not read in full)
- Itaborai et al. 2023, Variational Quantum Harmonizer. https://doi.org/10.48550/arXiv.2309.12254 (not read in full)

Quantum information
- Gao et al. 2022, Enhancing Generative Models via Quantum Correlations, Phys. Rev. X 12, 021037. https://doi.org/10.1103/PhysRevX.12.021037 (main text read; appendices not)
- Berta et al. 2010, The uncertainty principle in the presence of quantum memory, Nature Physics 6, 659. https://doi.org/10.1038/nphys1734 (read as the arXiv version 0909.0950)
- Schneeloch et al. 2013, Einstein-Podolsky-Rosen steering inequalities from entropic uncertainty relations, Phys. Rev. A 87, 062103. https://doi.org/10.1103/PhysRevA.87.062103 (not read in full; a direct antecedent of the two-measurement inequality of P6)
- Maassen and Uffink 1988, Generalized entropic uncertainty relations, Phys. Rev. Lett. 60, 1103. https://doi.org/10.1103/PhysRevLett.60.1103 (not read in full)
- Abdelkhalek et al. 2015, Optimality of entropic uncertainty relations. https://doi.org/10.48550/arXiv.1509.00398 (not read in full; equality cases of the Fourier uncertainty relation)
- Ruskai 2002, Inequalities for quantum entropy: a review with conditions for equality, J. Math. Phys. 43, 4358. https://doi.org/10.1063/1.1497701 (not read in full); erratum J. Math. Phys. 46, 019901 (2005), https://doi.org/10.1063/1.1824214
- Garnerone, Giorda and Zanardi 2012, Bipartite quantum states and random complex networks, New J. Phys. 14, 013011. https://doi.org/10.1088/1367-2630/14/1/013011 (not read in full; the adjacency-matrix state that P1 and P2 specialise)
- Clauser, Horne, Shimony and Holt 1969, Phys. Rev. Lett. 23, 880. https://doi.org/10.1103/PhysRevLett.23.880 (not read in full)
- Cirel'son 1980, Lett. Math. Phys. 4, 93. https://doi.org/10.1007/BF00417500 (not read in full)
- Cleve, Hoyer, Toner and Watrous 2004, Consequences and limits of nonlocal strategies. https://doi.org/10.1109/CCC.2004.1313847 (not read in full: Section 3.2 and Corollary 9 read here, in the paper's own text, as arXiv:quant-ph/0404076v2. Section 3.2 defines the odd cycle game for odd n: questions drawn uniformly from the pairs of vertices that are equal or of the form (s, s + 1), answers that must agree in the first case and differ in the second; it gives the classical value 1 - 1/2n and a strategy on a maximally entangled qubit pair that wins cos^2(pi/4n), credited to Braunstein and Caves, and calls the game a variation on their chained inequalities; Corollary 9 states that cos^2(pi/4n) is the quantum value. The odd cycle game on seven vertices is part of the counterpoint game: PROOFS.md C12.5, where the second vertex is the first or the one before it, the mirror image of the same game)
- Tsirel'son 1987, Quantum analogues of the Bell inequalities: the case of two spatially separated domains, J. Soviet Math. 36, 557. https://doi.org/10.1007/BF01663472 (not read in full)
- Braunstein and Caves 1990, Wringing out better Bell inequalities, Ann. Phys. 202, 22. https://doi.org/10.1016/0003-4916%2890%2990339-P (not read in full; according to the second review, which read it, it gives the chained inequality, crediting Pearle 1970, and an equally spaced strategy, and no upper bound)
- Pearle 1970, Hidden-variable example based upon data rejection, Phys. Rev. D 2, 1418. https://doi.org/10.1103/PhysRevD.2.1418 (not read in full; named by the second review as the earlier source of the chained inequality)
- Epping, Kampermann and Bruß 2013, Designing Bell inequalities from a Tsirelson bound, Phys. Rev. Lett. 111, 240404. https://doi.org/10.1103/PhysRevLett.111.240404 (the paper's own text read here in full, as arXiv:1306.3805v2. Theorem 1: a correlation expression with coefficient matrix g and M1, M2 settings is at most sqrt(M1 M2) times the largest singular value of g; Theorem 2: a necessary and sufficient condition for that to be reached; Corollary 1: a sufficient one, which a real circulant matrix meets; Example 8: the Braunstein-Caves inequalities. The known result behind T12(b))
- Epping, Kampermann and Bruß 2014, Optimization of Bell inequalities with invariant Tsirelson bound, J. Phys. A 47, 424015. https://doi.org/10.1088/1751-8113/47/42/424015 (not read in full: sections 1 to 3 and Example 4 read here, as arXiv:1402.0378v1. Example 4 treats a skew-circulant coefficient matrix and remarks that the tightness condition is met by many circulant matrices: the closest earlier statement to T12(b). Named by the second review)
- Wehner 2006, Tsirelson bounds for generalized Clauser-Horne-Shimony-Holt inequalities, Phys. Rev. A 73, 022110. https://doi.org/10.1103/PhysRevA.73.022110 (not read in full; abstract read: 2n cos(pi/2n) is proved to be the largest quantum value of the chained inequalities, by semidefinite programming)
- Ramanathan, Kay, Murta and Horodecki 2014, Characterizing the performance of XOR games and the Shannon capacity of graphs, Phys. Rev. Lett. 113, 240401. https://doi.org/10.1103/PhysRevLett.113.240401 (the paper's own text read here in full, as arXiv:1406.0995v2. Theorem 1: a necessary and sufficient condition for an XOR game to have no quantum advantage; Corollary 2: it is enough that the maximum singular vectors of the game matrix have entries +1 and -1, which their example shows is not necessary in general; for anti-circulant game matrices they use the all-ones and the alternating vector. The known results behind C12.1 (i) and (ii) and behind one direction of C12.2)
- Šupić, Augusiak, Salavrakos and Acín 2016, Self-testing protocols based on the chained Bell inequalities, New J. Phys. 18, 035013. https://doi.org/10.1088/1367-2630/18/3/035013 (not read in full: abstract and introduction read here, as arXiv:1511.09220v2. The state and measurements of the maximal violation of the chained inequalities are unique in any dimension, proved by a sum-of-squares decomposition: a self-test, which is more than C12.3 claims, for the chained inequalities only. The closest earlier result to C12.3. Named by the second review)
- Ostrev 2015, The structure of optimal and nearly-optimal quantum strategies for non-local XOR games, arXiv:1506.00607. https://doi.org/10.48550/arXiv.1506.00607 (not read in full; abstract read: for every XOR game a set of relations characterises the optimal and the nearly optimal strategies. Named by the second review. The journal article that grew out of it, Quantum Inf. Comput. 16, 1191-1211 (2016), https://doi.org/10.26421/QIC16.13-14-6, is titled "The structure of nearly-optimal quantum strategies for the CHSH(n) XOR games" on its own first page and treats those games; the registry record of that DOI carries the preprint's title, which earlier versions of this list copied. The third review found the mismatch, and the preprint is what is cited now)
- Acín, Massar and Pironio 2012, Randomness versus nonlocality and entanglement, Phys. Rev. Lett. 108, 100402. https://doi.org/10.1103/PhysRevLett.108.100402 (not read in full: the passage with the tilted CHSH expressions read here in the paper's own text, as arXiv:1107.2754. A term beta <A1> is added to a CHSH expression; its largest quantum value is reached by a partially entangled two-qubit state whenever beta > 0. Named by the third review as the source for what exact C major shows: a single-party term makes a partially entangled state optimal)
- Bamps and Pironio 2015, Sum-of-squares decompositions for a family of Clauser-Horne-Shimony-Holt-like inequalities and their application to self-testing, Phys. Rev. A 91, 052111. https://doi.org/10.1103/PhysRevA.91.052111 (not read in full; record only. Named by the third review as an optional second source on tilted inequalities; not cited in the draft)
- Slofstra 2011, Lower bounds on the entanglement needed to play XOR non-local games, J. Math. Phys. 52, 102202. https://doi.org/10.1063/1.3652924 (not read in full; abstract read: near-optimal strategies of an XOR game as approximate representations of an algebra, extending Tsirelson's description of extremal correlations. Named by the second review)
- Miller and Shi 2012, Optimal robust quantum self-testing by binary nonlocal XOR games, arXiv:1207.1819. https://doi.org/10.48550/arXiv.1207.1819 (not read in full; rigidity of XOR games, the field to which C12.3 belongs. Title and authors are those of the arXiv record. Conference version: TQC 2013, https://doi.org/10.4230/LIPIcs.TQC.2013.254; that DOI is registered, but its record gave no title to compare)
- Wang, Wu and Scarani 2016, All the self-testings of the singlet for two binary measurements, New J. Phys. 18, 025021. https://doi.org/10.1088/1367-2630/18/2/025021 (not read in full; abstract read. Named by the second review)
- Thinh, Varvitsiotis and Cai 2019, Geometric structure of quantum correlators via semidefinite programming, Phys. Rev. A 99, 052108. https://doi.org/10.1103/PhysRevA.99.052108 (not read in full; named by the second review for uniqueness of optimal correlations)
- Güney and Hillery 2014, Bell inequalities from group actions of single-generator groups, Phys. Rev. A 90, 062121. https://doi.org/10.1103/PhysRevA.90.062121 (not read in full; abstract read: Bell inequalities and nonlocal games generated by the action of a cyclic group. Named by the second review)
- Ramanathan, Augusiak and Murta 2016, Generalized XOR games with d outcomes and the task of nonlocal computation, Phys. Rev. A 93, 022333. https://doi.org/10.1103/PhysRevA.93.022333 (not read in full; abstract read. Named by the second review)
- Drmota et al. 2025, Experimental quantum advantage in the odd-cycle game, Phys. Rev. Lett. 134, 070201. https://doi.org/10.1103/PhysRevLett.134.070201 (not read in full; named by the second review as a recent experiment on a cyclic game)
- Navascues, Pironio and Acin 2007, Bounding the set of quantum correlations, Phys. Rev. Lett. 98, 010401. https://doi.org/10.1103/PhysRevLett.98.010401 (not read in full)
- Navascues, Pironio and Acin 2008, A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations, New J. Phys. 10, 073013. https://doi.org/10.1088/1367-2630/10/7/073013 (not read in full)
- Mermin 1990, Phys. Rev. Lett. 65, 3373. https://doi.org/10.1103/PhysRevLett.65.3373 (not read in full)
- Peres 1990, Phys. Lett. A 151, 107. https://doi.org/10.1016/0375-9601%2890%2990172-K (not read in full)
- Aravind 2004, Quantum mysteries revisited again, Am. J. Phys. 72, 1303. https://doi.org/10.1119/1.1773173 (not read in full)
- Brassard, Broadbent and Tapp 2005, Quantum pseudo-telepathy, Found. Phys. 35, 1877. https://doi.org/10.1007/s10701-005-7353-4 (not read in full)

Statistics
- Clopper and Pearson 1934, The use of confidence or fiducial limits illustrated in the case of the binomial, Biometrika 26, 404. https://doi.org/10.1093/biomet/26.4.404 (not read in full)
- Hoeffding 1956, On the distribution of the number of successes in independent trials, Ann. Math. Statist. 27, 713-721. https://doi.org/10.1214/aoms/1177728178 (read here in full, from the scanned article. Theorem 4: when the mean number of successes is np, the probability of at most c successes is at least the binomial one for every integer c from np upwards, inequality (26), and at most the binomial one for c up to np - 1, inequality (24); Theorem 5 is the corollary for an interval. Section 5 draws the conclusion that P11 uses: the usual binomial tests keep their level as tests of the average success probability)
- Mattner and Tasto 2015, Confidence intervals for average success probabilities, Probab. Math. Statist. 35, 301-312. https://www.math.uni.wroc.pl/~pms/files/35.2/Article/35.2.8.pdf (no DOI found; read through an automatic account of the full text: the one-sided Clopper-Pearson limit is not valid for unequal success probabilities, the two-sided interval is at levels of 1/2 and above)
- Bancal and Sekatski 2022, Simple Buehler-optimal confidence intervals on the average success probability of independent Bernoulli trials. https://doi.org/10.48550/arXiv.2212.12558 (not read in full; abstract read: one-sided limits for the average of unequal success probabilities. Named by the second review)
- Paninski 2003, Estimation of entropy and mutual information, Neural Computation 15, 1191. https://doi.org/10.1162/089976603321780272 (not read in full)

Music theory
- Lewin 1959, Re: Intervallic Relations between Two Collections of Notes, J. Music Theory 3, 298. https://doi.org/10.2307/842856 (not read in full)
- Quinn 2006, General Equal-Tempered Harmony (Introduction and Part I), Perspectives of New Music 44, 114. https://doi.org/10.1353/pnm.2006.0010 (not read in full)
- Amiot 2016, Music Through Fourier Space, Springer. https://doi.org/10.1007/978-3-319-45581-5 (not read in full)
- Amiot 2017, The discrete Fourier transform of distributions, J. Math. Music 11, 76-100. https://doi.org/10.1080/17459737.2018.1453952 (not read in full; named by the second review for Fourier transforms of weighted pitch-class distributions)
- Yust 2015, Applications of DFT to the theory of twentieth-century harmony, Mathematics and Computation in Music (LNCS 9110), 207-218. https://doi.org/10.1007/978-3-319-20603-5_22 (not read in full; named by the second review: the Fourier transform of Lewin's interval function)
- Yust 2019, Stylistic information in pitch-class distributions, J. New Music Research 48, 217-231. https://doi.org/10.1080/09298215.2019.1606833 (not read in full; named by the second review for the same, and for the fifths coordinate of twelve pitch classes)
- Amiot 2020, Entropy of Fourier coefficients of periodic musical objects, J. Math. Music 15, 235. https://doi.org/10.1080/17459737.2020.1777592 (not read in full: abstract and notes only; the entanglement entropy of an interval rule is an affine function of this entropy, PROOFS.md section 2)
- Favali 2020, Entropic dynamics and rhizomatic archetypes in Aeriality by Anna Thorvaldsdottir, Zbornik Akademije umetnosti 8, 112. https://doi.org/10.5937/ZbAkU2008112F (not read in full: could not be opened; the normalisation of the Fourier entropy is taken from the independent review's reading of its equations 2 to 4)
- Mandereau et al. 2011, Z-relation and homometry in musical distributions, J. Math. Music 5, 83. https://doi.org/10.1080/17459737.2011.608819 (not read in full)
- Turyn 1965, Character sums and difference sets, Pacific J. Math. 15, 319. https://doi.org/10.2140/pjm.1965.15.319 (not read in full)
- Clough and Myerson 1985, Variety and multiplicity in diatonic systems, J. Music Theory 29, 249. https://doi.org/10.2307/843615 (not read in full; source of the term "generic interval")
- Fux 1725, Gradus ad Parnassum (the species-counterpoint rules as usually formalised for constraint solvers).
