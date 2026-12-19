### Graded gene essentiality vs Hart 2015 (task-scope analysis)

Run: pull request #1205, 2026-12-19.

Scored over every model gene that Hart 2015 scored in the cell line (`genes`); a gene outside the cell line's context model counts as non-essential, with growth ratio 1.0. The `all` row: essential in every cell line against a fitness gene in every cell line, over the genes Hart scored in every cell line (Human1 used every Hart gene).

| cellLine | genes | allTaskMCC | allTaskFP | viabilityMCC | viabilityFP | growthAUROC | growthAUPRC | baseRate | capabilityOnly |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DLD1 | 2658 | 0.3375 | 139 | 0.3595 | 103 | 0.6437 | 0.2623 | 0.1257 | 44 |
| GBM | 2658 | 0.2935 | 141 | 0.3136 | 110 | 0.6249 | 0.2419 | 0.1313 | 37 |
| HCT116 | 2718 | 0.3604 | 126 | 0.3548 | 107 | 0.6463 | 0.2773 | 0.1394 | 31 |
| HELA | 2720 | 0.3092 | 167 | 0.302 | 143 | 0.6458 | 0.2228 | 0.1099 | 35 |
| RPE1 | 2658 | 0.2307 | 173 | 0.2607 | 137 | 0.6185 | 0.1955 | 0.108 | 38 |
| all | 2655 | 0.3036 | 174 | 0.3228 | 148 | 0.636 | 0.2395 | 0.1229 |  |

### Run environment

- cobra 0.32.1, gurobipy 14.0.0, optlang 1.9.1, python 3.11.18, raven-toolbox 3.0.0b1, raven-toolbox commit ee0f8868bcc4a6f907913151a1e54dcbb4f2a160

ftINIT steps that kept an unproven incumbent (time limit or unconverged tie-break):
- RPE1 (reaction order 0): 1 warning(s)

### Gene essentiality: effect of this change (vs `develop`)

Checked **7** gene(s) directly affected plus **1264** more that share a metabolite with one of them.

**Likely noise** (5 gene(s), <3/5 lines): FPGS, KL, MPC1, MPC2, SLC36A1.

**No change:** 1266 gene(s).

Full per-gene, per-line detail (every gene checked, not just the ones named above): [gene-essential-diff.csv](gene-essential-diff.csv).
