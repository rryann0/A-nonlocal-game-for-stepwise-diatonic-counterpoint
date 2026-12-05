# Independent review, 4 December 2026

The two files in this folder are what the independent reviewer (GPT-6.2 Astra) returned, unchanged:

- `QSound_independent_review.md`: the review. SHA-256 `9e41eb72283dfcfa686bf7b7e4a1333043157bd678ab1aea510b7cff8c2ab33c`
- `verify_qsound_review.py`: the reviewer's own verification script. SHA-256 `50052f4c8aad39f4c30b1371d378cde9469d2021d6225782b037b9cde21c8992`

The review examined the package archive with SHA-256 `cb2c6ca89dd8e819fc47bfc80d3cc9fa58dff57aa1c6cb1fc8629bac501d4987`
(the version before the changes listed in `../REVIEW_RESPONSE.md`). Section and line references in the review are to that
version. The brief the reviewer was given is `../REVIEW_PROMPT.md`.

The script is the reviewer's code, not part of the package, and nothing in the package imports it. It rebuilds the three
headline games from the rule definitions, scores the supplied strategies with the Born rule, applies the spacing
limits, and constructs the product state on which the package's earlier statistical procedure gave a false pass:

```bash
python review/verify_qsound_review.py . --package-bootstrap
```

It still runs against the revised package. Its last block ("package bootstrap") now documents a procedure that no
verdict uses any more: `suite.bootstrap` is kept only for descriptive statistics.
