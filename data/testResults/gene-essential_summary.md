### Graded gene essentiality vs Hart 2015 (task-scope analysis)

Run: pull request #1206, 2026-12-19.

Scored over every model gene that Hart 2015 scored in the cell line (`genes`); a gene outside the cell line's context model counts as non-essential, with growth ratio 1.0. The `all` row: essential in every cell line against a fitness gene in every cell line, over the genes Hart scored in every cell line (Human1 used every Hart gene).

| cellLine | genes | allTaskMCC | allTaskFP | viabilityMCC | viabilityFP | growthAUROC | growthAUPRC | baseRate | capabilityOnly |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DLD1 | 2651 | 0.3422 | 137 | 0.3593 | 103 | 0.6435 | 0.2624 | 0.126 | 43 |
| GBM | 2651 | 0.2922 | 142 | 0.3134 | 110 | 0.6246 | 0.2429 | 0.1316 | 38 |
| HCT116 | 2711 | 0.3563 | 128 | 0.3528 | 109 | 0.6464 | 0.2759 | 0.1394 | 30 |
| HELA | 2713 | 0.3039 | 166 | 0.3018 | 143 | 0.6457 | 0.223 | 0.1102 | 32 |
| RPE1 | 2651 | 0.2305 | 173 | 0.2594 | 138 | 0.6183 | 0.1951 | 0.1083 | 37 |
| all | 2648 | 0.3052 | 172 | 0.3237 | 147 | 0.6359 | 0.2395 | 0.1231 |  |

### Run environment

- cobra 0.32.1, gurobipy 14.0.0, optlang 1.9.1, python 3.11.18, raven-toolbox 3.0.0b1, raven-toolbox commit ee0f8868bcc4a6f907913151a1e54dcbb4f2a160

ftINIT steps that kept an unproven incumbent (time limit or unconverged tie-break):
- RPE1 (reaction order 0): 1 warning(s)

### Gene essentiality: effect of this change (vs `develop`)

Checked **0** gene(s) directly affected plus **0** more that share a metabolite with one of them.

**No change:** 0 gene(s).

Full per-gene, per-line detail (every gene checked, not just the ones named above): [gene-essential-diff.csv](gene-essential-diff.csv).
