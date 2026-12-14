### Graded gene essentiality vs Hart 2015 (task-scope analysis)

Run: pull request #1196, 2026-12-13.

Scored over every model gene that Hart 2015 scored in the cell line (`genes`); a gene outside the cell line's context model counts as non-essential, with growth ratio 1.0. The `all` row: essential in every cell line against a fitness gene in every cell line, over the genes Hart scored in every cell line (Human1 used every Hart gene).

| cellLine | genes | allTaskMCC | allTaskFP | viabilityMCC | viabilityFP | growthAUROC | growthAUPRC | baseRate | capabilityOnly |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DLD1 | 2651 | 0.3394 | 137 | 0.3581 | 104 | 0.6435 | 0.2616 | 0.126 | 41 |
| GBM | 2651 | 0.2912 | 143 | 0.3122 | 111 | 0.6247 | 0.2422 | 0.1316 | 38 |
| HCT116 | 2711 | 0.3563 | 128 | 0.3541 | 108 | 0.6464 | 0.2767 | 0.1394 | 31 |
| HELA | 2713 | 0.3089 | 167 | 0.3007 | 141 | 0.6445 | 0.2224 | 0.1102 | 38 |
| RPE1 | 2651 | 0.2313 | 172 | 0.2594 | 138 | 0.6183 | 0.1951 | 0.1083 | 36 |
| all | 2648 | 0.3043 | 173 | 0.3227 | 148 | 0.6357 | 0.2392 | 0.1231 |  |

### Run environment

- cobra 0.32.1, gurobipy 14.0.0, optlang 1.9.1, python 3.11.18, raven-toolbox 3.0.0b1, raven-toolbox commit ee0f8868bcc4a6f907913151a1e54dcbb4f2a160

ftINIT steps that kept an unproven incumbent (time limit or unconverged tie-break):
- RPE1 (reaction order 0): 1 warning(s)

### Gene essentiality: effect of this change (vs `develop`)

Checked **1** gene(s) directly affected plus **1403** more that share a metabolite with one of them.

**Growth effect changed** (vs Hart 2015):
- NAMPT: 4/5 lines, knockout now blocks growth -- :warning: mixed across lines

**Likely noise** (3 gene(s), <3/5 lines): FPGS, RDH5, SLC36A1.

**No change:** 1400 gene(s).

Full per-gene, per-line detail (every gene checked, not just the ones named above): [gene-essential-diff.csv](gene-essential-diff.csv).
