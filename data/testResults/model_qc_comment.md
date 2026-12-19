## Model quality report

:warning: **5** pre-existing finding(s), no regressions vs `develop`. Non-blocking. Gates: duplicate keys **0** :white_check_mark:, growth **1.9** :white_check_mark:, direction alarms **0** :white_check_mark:.

| Section | Status |
| --- | --- |
| Model &amp; network checks (25) | :warning: **5** pre-existing |
| Model file &amp; metabolic tasks (8) | :white_check_mark: all pass |
| MEMOTE | :white_check_mark: **63.9%** (core subset) |
| Full report | [model_qc_summary.md](model_qc_summary.md) |

**Improved:**
- Charge-imbalanced reactions: [**76**](balance_results.csv)
- Reactions flagged by MACAW dead-end test: [**1380**](macaw_results.tsv)

**Pre-existing:**
- Reaction directions: warning: [**70**](qc_reversibility.csv)
- Formula or charge differs across compartments: [**1**](qc_cross_compartment_formulas.csv)
- Structure vs formula/charge inconsistencies: [**48**](qc_structure_consistency.csv)
- Reactions flagged as MACAW duplicates: [**338**](macaw_results.tsv)
- Reactions split across compartments: [**26**](qc_split_compartments.csv)

:white_check_mark: unchanged &middot; :sparkles: improved vs `develop` &middot; :warning: pre-existing, non-blocking &middot; :x: regression
