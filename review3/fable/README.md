# review3

Third review of the QSound paper package: the six-page draft `paper/paper.tex` against the package that supports it.
Produced by Claude (Anthropic; model Claude Fable 5.2), an AI model, on 4 and 5 December 2026, for
`qsound-paper-v5.zip` (SHA-256 `a15f415b3fc5fb1cec4b233e2792b7a0b70888fc60723c1c035cb39330f99af2`).

- `REVIEW3.md`: the report, in the six parts the brief asks for, with appendices A to F.
- `scripts/`: eleven scripts and one shared module. None imports anything from the package.
  `python -I scripts/run_all.py /path/to/qsound-paper` runs them all (twelve minutes on two cores here) and writes
  what each prints to `output/`. They need numpy, scipy, mpmath and cvxpy with the Clarabel solver.
- `output/`: what each script printed in the last complete run (`run_all.txt` is its summary); the output of the
  package's own `paper/check_numbers.py` and of its test suite on this machine (`package_*.txt`); the SHA-256
  checksums of the package's 175 files, which were the same before and after all runs; and the registry records of
  the references (`s09_*.json`), which were fetched with a helper that is not part of this folder.

Every bound called "exact" in the scripts is evaluated in Python integers or fractions from a matrix whose
positivity is shown exactly. A numerical solver only proposes the dual point, and a poorer proposal can only weaken
a bound. For that reason the solver warnings at the end of some outputs ("Solution may be inaccurate") do not
affect any number reported.
