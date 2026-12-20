## Model quality report

:x: **1** regression(s) vs `develop`. Review the row(s) below. Gates: duplicate keys **0** :white_check_mark:, growth **1.9** :white_check_mark:, direction alarms **0** :white_check_mark:.

| Section | Status |
| --- | --- |
| Model &amp; network checks (25) | :x: **1** regression(s) |
| Model file &amp; metabolic tasks (8) | :white_check_mark: all pass |
| MEMOTE | :white_check_mark: **63.9%** (core subset) |
| Full report | [model_qc_summary.md](model_qc_summary.md) |

**Regression(s):**
- Reactions flagged by MACAW dead-end test: [**1384**](macaw_results.tsv)

**Improved:**
- Charge-imbalanced reactions: [**76**](balance_results.csv)
- Structure vs formula/charge inconsistencies: [**47**](qc_structure_consistency.csv)

:white_check_mark: unchanged &middot; :sparkles: improved vs `develop` &middot; :warning: pre-existing, non-blocking &middot; :x: regression
