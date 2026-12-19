### Graded gene essentiality vs Hart 2015 (task-scope analysis)

Run: pull request #1207, 2026-12-19.

Scored over every model gene that Hart 2015 scored in the cell line (`genes`); a gene outside the cell line's context model counts as non-essential, with growth ratio 1.0. The `all` row: essential in every cell line against a fitness gene in every cell line, over the genes Hart scored in every cell line (Human1 used every Hart gene).

| cellLine | genes | allTaskMCC | allTaskFP | viabilityMCC | viabilityFP | growthAUROC | growthAUPRC | baseRate | capabilityOnly |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DLD1 | 2659 | 0.3392 | 140 | 0.3583 | 104 | 0.6435 | 0.2613 | 0.1256 | 45 |
| GBM | 2659 | 0.2778 | 157 | 0.2964 | 125 | 0.6219 | 0.2325 | 0.1313 | 38 |
| HCT116 | 2720 | 0.3568 | 130 | 0.3533 | 111 | 0.6472 | 0.2755 | 0.139 | 30 |
| HELA | 2722 | 0.3083 | 168 | 0.3 | 142 | 0.6444 | 0.2215 | 0.1098 | 38 |
| RPE1 | 2659 | 0.2193 | 187 | 0.2433 | 155 | 0.6154 | 0.1862 | 0.1079 | 34 |
| all | 2656 | 0.3027 | 175 | 0.3228 | 148 | 0.6347 | 0.2344 | 0.1227 |  |

### Run environment

- cobra 0.32.1, gurobipy 14.0.0, optlang 1.9.1, python 3.11.18, raven-toolbox 3.0.0b1, raven-toolbox commit ee0f8868bcc4a6f907913151a1e54dcbb4f2a160

ftINIT steps that kept an unproven incumbent (time limit or unconverged tie-break):
- RPE1 (reaction order 0): 1 warning(s)

### Gene essentiality: effect of this change (vs `develop`)

Checked **17** gene(s) directly affected plus **1958** more that share a metabolite with one of them.

**Growth effect changed** (vs Hart 2015):
- GOT2, MPC1, MPC2: 3/5 lines, knockout now blocks growth -- :x: wrong

**Likely noise** (12 gene(s), <3/5 lines): ACY1, ASRGL1, FPGS, GGH, HIBCH, KL, MTHFD1, SLC25A15, SLC25A17, SLC25A2, SLC26A6, SLC36A1.

**No change:** 1960 gene(s).

Full per-gene, per-line detail (every gene checked, not just the ones named above): [gene-essential-diff.csv](gene-essential-diff.csv).
