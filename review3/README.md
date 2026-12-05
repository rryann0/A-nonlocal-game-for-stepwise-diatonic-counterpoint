# The third review

Two independent reviews of the first draft of the paper (`paper/paper.tex` and `paper/paper.pdf` as they were in
version 5 of this package, archive `qsound-paper-v5.zip`, SHA-256
`a15f415b3fc5fb1cec4b233e2792b7a0b70888fc60723c1c035cb39330f99af2`), both completed on 5 December 2026. The brief was
`../REVIEW_PROMPT_3.md`. The reviewers did not see each other's reports. What was done about each finding is in
`../REVIEW3_RESPONSE.md`.

- `fable/`: Claude Fable 5.2, a separate instance of the model that wrote the proofs and the code of this package.
  `REVIEW3.md` is the report; `scripts/` holds its own scripts, which import nothing from the package, and `output/`
  what they printed. `README.md` in that folder is the reviewer's.
- `astra/`: GPT-6.2 Astra, which also wrote the first review and one of the two second reviews.
  `QSound_v5_third_review.md` is the report; the scripts and `QSound_v5_verification_output.txt` came in one archive,
  with `VERIFY_README.txt` as the reviewer's own note.

The files are kept exactly as received: the two folders are the two archives unpacked, plus Astra's report, and a
script confirmed that every file equals its source byte for byte. Line numbers in the reports refer to the draft of
version 5, not to the current `paper/paper.tex`. The scripts were written against version 5: result files have
changed since (for instance the keys of `results/e10_summary.json` and a column of the E7 tables), so they are a
record of the review and not part of the current test suite. They are other people's code; nothing in this package
imports or runs them, and the checks made in answer to them are the package's own (`experiments/e14_third_review.py`,
`tests/test_review3.py`).

Both reviewers are AI models. No human specialist has read the draft.

What was received:

| file | contents | SHA-256 |
|---|---|---|
| `REVIEW3.md` | the report (Fable) | `43fb35a8148cf86e77f4fdcdc96a05e2e98205556c896e19df99e5d01faf1dd7` |
| `review3.zip` | the report again, a readme, 13 script files and 18 output files (Fable) | `32ba7b70447866222881de56c4342443b6585102792105b8f9d720459f2fefea` |
| `QSound_v5_third_review.md` | the report (Astra) | `5af7add199069af07ab105c30b3c4a81e8827a0b74c4d1e70cb7c9d3355b00df` |
| `QSound_v5_verification.zip` | a readme, 10 scripts and the output file (Astra) | `bb28681f914b4e0987571a96337dbbcbb1d8b6fa6908e3165235286eb842580d` |
| `QSound_v5_verification_output.txt` | the output of those scripts (Astra) | `d98ca19d9a2864965354e3520667e77c765e05025d56d3bc7176b40bc707087a` |
