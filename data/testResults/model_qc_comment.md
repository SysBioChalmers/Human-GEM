## Model quality report

:x: **1** regression(s) vs `main`. Review the row(s) below. Gates: duplicate keys **0** :white_check_mark:, growth **1.9** :white_check_mark:, direction alarms **0** :white_check_mark:.

| Section | Status |
| --- | --- |
| Model &amp; network checks (24) | :x: **1** regression(s) |
| Model file &amp; metabolic tasks (8) | :white_check_mark: all pass |
| MEMOTE | :sparkles: **63.9%** (core subset) |
| Full report | [model_qc_summary.md](model_qc_summary.md) |

**Regression(s):**
- Reactions flagged by MACAW dead-end test: [**1382**](macaw_results.tsv)

**Improved:**
- Mass-imbalanced reactions: **0**
- Charge-imbalanced reactions: [**87**](balance_results.csv)
- Structure vs formula/charge inconsistencies: [**48**](qc_structure_consistency.csv)
- Reactions flagged as MACAW duplicates: [**338**](macaw_results.tsv)

:white_check_mark: unchanged &middot; :sparkles: improved vs `main` &middot; :warning: pre-existing, non-blocking &middot; :x: regression
