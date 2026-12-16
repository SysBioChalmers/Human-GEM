### Graded gene essentiality vs Hart 2015 (task-scope analysis)

Run: pull request #1198, 2026-12-14.

Scored over every model gene that Hart 2015 scored in the cell line (`genes`); a gene outside the cell line's context model counts as non-essential, with growth ratio 1.0. The `all` row: essential in every cell line against a fitness gene in every cell line, over the genes Hart scored in every cell line (Human1 used every Hart gene).

| cellLine | genes | allTaskMCC | allTaskFP | viabilityMCC | viabilityFP | growthAUROC | growthAUPRC | baseRate | capabilityOnly |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DLD1 | 2651 | 0.3373 | 139 | 0.3581 | 104 | 0.6437 | 0.2616 | 0.126 | 43 |
| GBM | 2651 | 0.2922 | 142 | 0.3134 | 110 | 0.6251 | 0.243 | 0.1316 | 38 |
| HCT116 | 2711 | 0.3618 | 123 | 0.359 | 104 | 0.647 | 0.2802 | 0.1394 | 30 |
| HELA | 2713 | 0.3136 | 162 | 0.3049 | 137 | 0.6452 | 0.2252 | 0.1102 | 37 |
| RPE1 | 2651 | 0.2297 | 174 | 0.2584 | 139 | 0.6182 | 0.1946 | 0.1083 | 37 |
| all | 2648 | 0.3052 | 172 | 0.3237 | 147 | 0.6361 | 0.2405 | 0.1231 |  |

### Run environment

- cobra 0.32.1, gurobipy 14.0.0, optlang 1.9.1, python 3.11.18, raven-toolbox 3.0.0b1, raven-toolbox commit ee0f8868bcc4a6f907913151a1e54dcbb4f2a160

ftINIT steps that kept an unproven incumbent (time limit or unconverged tie-break):
- RPE1 (reaction order 0): 1 warning(s)

### Gene essentiality: effect of this change (vs `main`)

Checked **480** gene(s) directly affected plus **2250** more that share a metabolite with one of them.

**Growth effect changed** (vs Hart 2015):
- ACAA2, ELOVL1, SLC22A5: 5/5 lines, knockout no longer blocks growth -- :sparkles: correct
- AKR1A1, GNPAT, SLC17A5, SLC35D1, SOAT1: 3/5 lines, knockout no longer blocks growth -- :sparkles: correct
- COQ4 (added to the model): 5/5 lines, knockout now blocks growth -- :warning: mixed across lines
- COQ5, HMGCS1: 5/5 lines, knockout now blocks growth -- :warning: mixed across lines
- FADS1, FADS2, H6PD, MMAB, MTRR, PRUNE1: 5/5 lines, knockout now blocks growth -- :x: wrong
- HPDL (added to the model): 5/5 lines, knockout now blocks growth -- :x: wrong
- MMAA (removed from the model), SEC11A (removed from the model), SEC11C (removed from the model), SPCS1 (removed from the model): 5/5 lines, knockout no longer blocks growth -- :sparkles: correct
- NAMPT: 4/5 lines, knockout now blocks growth -- :warning: mixed across lines
- SLC27A5: 3/5 lines, knockout no longer blocks growth -- :warning: mixed across lines
- SLC37A4 (added to the model): 5/5 lines, knockout now blocks growth -- :information_source: not scored by Hart 2015
- SLC37A4 (removed from the model): 4/5 lines, knockout no longer blocks growth -- :information_source: not scored by Hart 2015
- SPCS2 (removed from the model): 5/5 lines, knockout no longer blocks growth -- :information_source: not scored by Hart 2015
- SPCS3 (removed from the model): 5/5 lines, knockout no longer blocks growth -- :x: wrong

**Other role changed** (not Hart-comparable):
- ACAA1, CPT1A, EHHADH: 5/5 lines, biosynthesis, internal conversion, substrate utilization -- no longer required
- CA5B: 3/5 lines, biosynthesis, internal conversion -- now required
- DECR2, IDH1, PXMP2: 3/5 lines, biosynthesis, substrate utilization -- now required
- ECI2: 4/5 lines, biosynthesis, internal conversion, substrate utilization -- no longer required
- HADH, HSD17B10: 5/5 lines, biosynthesis, substrate utilization -- no longer required
- MYO5B (removed from the model): 5/5 lines, biosynthesis, substrate utilization -- no longer required

**Likely noise** (19 gene(s), <3/5 lines): ALDH1L2, CRAT, DMGDH, FPGS, GGH, GUSB, KL, LIPA, MPC1, MPC2, MTHFD1, NAGK, PC, PDPR, RPIA, SLC17A7, SLC25A17, SLC25A20, SLC36A1.

**No change:** 2672 gene(s).

Full per-gene, per-line detail (every gene checked, not just the ones named above): [gene-essential-diff.csv](gene-essential-diff.csv).
