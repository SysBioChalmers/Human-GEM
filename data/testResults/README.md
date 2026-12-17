# Test results

This folder holds the committed quality-control (QC) results for Human-GEM. Every pull request re-runs the checks, commits the updated files here, and posts a summary as a single comment on the pull request (`model_qc_summary.md`). Each check name in that comment links to the matching explanation in section 1 below.

The page has two parts:

1. [What each check means](#1-what-each-check-means) - the tests shown in the pull-request comment.
2. [Files in this folder](#2-files-in-this-folder) - what every file here contains and which script writes it.

## 1. What each check means

The headings below match the check names in the pull-request comment exactly, so a name in the comment links straight to its explanation.

In the comment, a count links to the CSV that lists the exact entries, and the icon reads: :white_check_mark: the count is zero (or the model grows / the score is non-zero); :warning: a non-zero but pre-existing finding that this pull request did not make worse (non-blocking); :x: a count that rose versus the target branch (a regression this pull request introduced), or a failed gate.

The model and network checks are grouped by topic, in the order of the full report. Three rows are build gates (a finding blocks the merge); the rest are reports.

### Loading and growth

Whether the model can be loaded and can grow; both are gates.

#### Duplicate `!!omap` keys
**Gate.** Duplicate keys inside one metabolite/reaction/gene `!!omap` entry (two `name` fields, or the same metabolite listed twice in a stoichiometry). RAVEN reads and rewrites these, but `cobra.io.load_yaml_model` then raises a bare `AssertionError` with no location, so the model cannot be loaded. The CSV names the entry, key and line numbers.

#### Growth (biomass producible)
**Gate.** Whether the model can produce biomass on a defined medium, and how much. The medium is Ham's medium as defined by the `GR` task in `data/metabolicTasks/metabolicTasks_Essential.txt`. Every other uptake is closed, secretion stays open, and each nutrient's uptake is capped at 1 (O2 and H2O are not capped). Growth is then limited by the nutrients rather than by a reaction reaching an arbitrary flux bound, so the value can be compared between commits; it is not a physiological growth rate. When the model cannot grow, `qc_growth_blockers.csv` lists the biomass precursors that cannot be made on this medium, which are what to fix.

### Reaction directions

Directions that thermodynamics makes very unlikely, from `reversibilityTest.py` in the `thermodynamics` job. The alarm is a gate.

#### Identifiers reserved for the animal GEMs
**Gate, silent when clean.** Reaction and metabolite numbers 15000-19999
(`MAR15000`-`MAR19999`, `MAM15000`-`MAM19999`, with any compartment letter) belong to
the animal GEMs (Mouse-, Rat-, Zebrafish-, Fruitfly- and Worm-GEM), which number their
own reactions and metabolites there. Human-GEM never uses them, so the same identifier
never means two different things in Human-GEM and an animal GEM. The check covers the
model, `reactions.tsv`, `metabolites.tsv` and the deprecated lists. It should never
fire, so it has no row in the report while clean; when it finds an identifier, the row
appears, blocks the merge, and `qc_reserved_identifiers.csv` lists the identifiers.
Give them the next free Human-GEM number instead.

#### Reaction directions: alarm
**Gate.** From `reversibilityTest.py`, run with eQuilibrator in the `thermodynamics` job. This check and the warning below catch only the most obviously wrong directionality: a reaction that raises neither is **not** thereby shown to have the right reversibility. Most reactions have no ΔG estimate, and a modest ΔG can be overcome by concentrations or by coupling to the next step.

The alarm goes off when a reaction's bounds let it run in a direction that thermodynamics rules out:

- **ΔG.** `data/thermodynamics/reactionDeltaG.tsv` holds ΔG'm (all reactants at 1 mM, at the compartment's pH) estimated with eQuilibrator by `code/qc/estimateReactionDeltaG.py`. The margin is ΔG'm in the open uphill direction minus twice its uncertainty. The alarm needs the warning criterion below (a more than 1000-fold change in reactant concentrations) and a margin above 40 kJ/mol, about 10^7 in the mass-action ratio: between 1 µM and 10 mM a reactant shifts ΔG by at most about 6 kJ/mol per order of magnitude, so no physiological concentrations reach it. Requiring both keeps reactions with many reactants, where small changes in each add up, from raising the alarm. Estimates that rely on an isomer proxy (a same-formula compound standing in for a metabolite eQuilibrator does not have) can only warn.
- **Oxygen.** A reaction that can release O2 without consuming H2O2 or superoxide. Reducing O2 releases so much energy (an oxygenase with NADPH typically around −400 kJ/mol, an oxidase making H2O2 around −50 to −150 kJ/mol) that in human cells O2 is only released by the disproportionation of reactive oxygen species (catalase, superoxide dismutase). Any other O2-releasing direction is an oxygenase or oxidase running backwards, or a wrongly written reaction. This rule needs no ΔG estimate, so it also covers reactions eQuilibrator cannot estimate.

Fix the reaction by making it irreversible in the other direction (flip its stoichiometry if needed). When there is evidence that it does run this way (for example coupling the table does not see), list it with the evidence in `data/thermodynamics/reversibilityExceptions.tsv`; listed reactions are shown as `exception` in `qc_reversibility.csv` and do not fail the check.

#### Reaction directions: warning
Reactions that can run in a direction that would need the reactant concentrations to change more than 1000-fold: the reversibility index ln Γ = (2/N)·margin/RT is above ln(1000) ≈ 6.9, with N the sum of the absolute stoichiometric coefficients excluding H2O and H+ (Noor et al. 2012, Bioinformatics 28:2037; the same criterion as the MEMOTE thermodynamics test). Normalising by N matters: a 1:1 reaction is far harder to reverse than a 2:2 reaction with the same ΔG'm, so the warning starts at about 17 kJ/mol for A ⇌ B and 34 kJ/mol for A + B ⇌ C + D. On the curated model it flags none of the textbook near-equilibrium reactions (MDH, LDH, GAPDH, PGK, transaminases), which a flat 20 kJ/mol cutoff would. Such a direction can still occur (PHGDH runs uphill, pulled by the next step), so a warning does not block the merge.

#### Outdated ΔG estimates
Reactions whose stoichiometry changed since their ΔG'm was estimated; the stored hash of the stoichiometry no longer matches, and they are not judged. The `thermodynamics` job estimates new and changed reactions before the check and commits the updated table, so this stays at zero unless that step failed. A full refresh is `python code/qc/estimateReactionDeltaG.py` (about 40 minutes).

### Mass and charge

Formulas, charges and balance, from `qcModelChecks.py`, the balance report and the structure-vs-formula check.

#### Metabolites missing formula
Metabolites with no chemical formula. They are silently skipped by the mass-balance test, so tracking them keeps that test meaningful. Generic pool/class pseudo-metabolites, which have no formula by design, are excluded.

#### Metabolites missing charge
Metabolites with no charge, for the same reason as the formula check.

#### Formula or charge differs across compartments
From `qcModelChecks.py`. Metabolites whose copies in different compartments (the same base identifier with another compartment letter) have different formulas or charges. The copies are the same compound, so a difference is usually left behind when one reaction was balanced by changing the formula of its own compartment's copy instead of the stoichiometry. One row per metabolite and differing field, with the value of each copy. This is a report; only a rise in the count is flagged.

#### Mass-imbalanced reactions
Reactions whose elemental sums do not balance, from cobrapy's `check_mass_balance()`. Boundary reactions (exchange/demand/sink), biomass and the lumped pseudo-reactions are excluded, since an elemental balance is not defined for them: a lumped pseudo-reaction stands for a whole class of species at once, so its coefficients are an average over that class rather than a stoichiometry.

`balanceTest.py` recognises lumping two ways. Four subsystems consist of lumped reactions throughout, and are excluded wholesale (`LUMPED_SUBSYSTEMS`): `Pool reactions`, where a pool stands for the mixture of its members; `Artificial reactions`, where a conversion lumps a whole class of metabolites; and `Protein assembly` and `Protein degradation`, which translate and hydrolyse a named protein counted per amino-acid residue. The lumped reactions filed under an ordinary subsystem are listed by identifier instead, each with what it lumps (`LUMPED_REACTIONS`): five reactions that resolve a fatty-acid or cholesterol-ester pool into a weighted mixture of its members, and the five that polymerise and hydrolyse `DNA` and `RNA`, whose formulas are those of one average nucleotide. Every run audits that list and warns about an entry the model no longer needs, so it cannot quietly go stale. Two ordinary reactions filed under `Pool reactions`, `MAR01185` and `MAR01227` (one hydroxy-dodecenoate to (2E)-dodecenoyl-CoA), are listed in `ORDINARY_IN_LUMPED_SUBSYSTEMS` and tested like any other reaction. Subsystems are left as curated; the identifiers keep the exclusion in the test rather than relabelling reactions that users expect to find in their pathway.

`R` and `X` are treated as elements of their own rather than ignored, so a reaction using them is still expected to balance in them. Several do not, and that is a finding rather than noise.

Three reactions are excluded as convention bridges (`CONVENTION_BRIDGES` in `balanceTest.py`, each with its reason). They join two bookkeeping conventions of the placeholder elements, so the two sides do not count the same atoms: `MAR07197` and `MAR07282` take the residue from `[protein]`, where it is written out (`R2`), to `[protein]-L-serine` and `[protein]-L-asparagine`, where it sits inside `X`; `MAR10061` takes the fatty acyl-CoA pool, whose `R` starts after the carbonyl carbon, to the fatty alcohol, whose `R` holds the whole chain. Every run audits this list as it does the lumped reactions and warns about an entry the model no longer needs.

#### Charge-imbalanced reactions
Reactions whose charge sums do not balance, with the same exclusions as above.

#### Structure vs formula/charge inconsistencies
From `structureConsistencyTest.py`. Metabolites whose structure (SMILES/InChI in `metabolites.tsv`) implies a formula or charge that disagrees with the formula/charge carried in the model YAML.

### Network structure

How reactions, metabolites and genes connect, from `qcModelChecks.py` and [MACAW](https://github.com/Devlin-Moyer/macaw).

#### Reactions with no metabolites
Reactions whose stoichiometry is empty. Such a reaction does nothing and usually signals a broken edit.

#### Exact-duplicate reaction groups
Groups of two or more reactions with **identical** stoichiometry (same metabolites and same coefficients). This is the strict "truly identical" case; near-duplicates (reverse direction, different coefficients, different electron carriers) are the remit of the MACAW duplicate test below.

#### Reactions flagged as MACAW duplicates
Sets of reactions that may be duplicates because they involve the same metabolites (with the same or different coefficients or directions), or represent the same oxidation/reduction using different electron carriers. Some are legitimate; the flag means "worth checking", not "certainly wrong".

#### Reactions flagged by MACAW dead-end test
Reactions prevented from carrying steady-state flux because one of their metabolites can only ever be produced, or only consumed, by every reaction it takes part in (the simplest case being a metabolite in a single reaction). Reversible reactions that MACAW limits to one direction (`only when going forwards` or `only when going backwards`) can still carry flux, so they are neither counted nor listed on their own in `macaw_results.tsv`.
#### Twin reactions with a missing or conflicting EC number
From `qcModelChecks.py`. Two reactions are twins when their stoichiometries are identical once the compartment is dropped from every metabolite: *merge* twins are the same reaction in the same compartment, often left behind when two metabolites were merged; *compartment* twins are the same chemistry in another compartment. A group is reported when its twins have the same GPR genes but different EC numbers, or when one twin has an EC number and another has none; both are curation slips. Twins with different GPRs and different EC numbers are usually different enzymes acting on the same substrates (two aldehyde dehydrogenases, say) and are not reported, nor is a different GPR alone (often an isoenzyme confined to one compartment). The `differs` column notes when the GPR differs as well. Transports, boundary reactions and pool and biomass reactions are skipped. The count is the number of reported groups; only a rise is flagged.

#### Reactions split across compartments
Reactions whose own chemistry sits in more than one compartment. A metabolite that appears in two compartments of the same reaction is what the reaction transports and is ignored; the metabolites left over normally share one compartment, and one of them elsewhere (a cytosolic substrate in a mitochondrial reaction, say) is usually a curation error. Some enzymes do work across a membrane (HGSNAT, GPD2, fatty-acid uptake coupled to acyl-CoA synthesis), so this is a report, and only a rise in the count is flagged. Pool and biomass reactions are skipped.

#### Reaction bound / GPR issues
Reactions with invalid flux bounds (`lb > ub`, or a bound outside +/-1000) or gene-rule problems (a gene not annotated in `genes.tsv`, or a boundary reaction that carries a gene rule).

#### Unused metabolites
Metabolites not used by any reaction in the model.

#### Unused genes
Genes not referenced by any reaction's gene rule.

### Identifiers and annotation

Identifiers, names and cross-references, from `qcModelChecks.py` and `annotationTest.py`.

#### Model / annotation-table inconsistencies
The model and its annotation tables (`reactions.tsv` / `metabolites.tsv` / `genes.tsv`) must list the same identifiers. Flags identifiers in the model but not the table (or the reverse), any deprecated identifier still used in the model, and a non-numeric value in the `spontaneous` column of `reactions.tsv`.

#### Removed reactions or metabolites not deprecated
Human-GEM retires identifiers rather than deleting them, so a removed identifier stays resolvable. This flags reactions or metabolites that are present on the target branch but gone from this pull request's model and were **not** added to `deprecatedReactions.tsv` / `deprecatedMetabolites.tsv`. A non-zero count means an identifier was dropped without being moved to a deprecated list. (Comparison needs the target-branch model tables, so it is reported only in CI.)

#### Naming issues (missing or inconsistent)
Reactions or metabolites with no name, and metabolites whose name depends on the compartment. Names are curated in `model/Human-GEM.yml`; `reactions.tsv` and `metabolites.tsv` hold cross-references only, so there is no second copy of a name to drift against. One chemical is the same chemical in every compartment, so a name that differs between compartments is either a naming slip or two unrelated compounds sharing a base identifier.

#### Malformed cross-references
From `annotationTest.py`. Cross-references in the annotation tables whose format does not match their namespace (KEGG, ChEBI, HMDB, PubChem, MetaNetX, Rhea, LipidMaps, EHMN, HepatoNET1, Reactome, TCDB).

#### Cross-refs inconsistent across compartments
From `annotationTest.py`. The same metabolite in different compartments carries different cross-references, which should agree.

### Model file and metabolic tasks

Whether the model file survives conversion and satisfies the curated task lists.

#### YAML round-trip (cobrapy)
From `testYamlConversion.py`. The model is read and written with cobrapy, and the written file is read and written again. The first written file is compared with `model/Human-GEM.yml` entry by entry and field by field (number formatting and key order aside), and the second written file must be identical to the first. **Gate.**

cobrapy does not read the Human-GEM extensions: it drops the `metaData` block (id, name, version, date, default bounds, taxonomy, note, source URL), the metabolites' `metFrom`, and the reactions' `rxnFrom`, `references` and `confidence_score`, and writes the model id, name and its format version as top-level entries. These known differences are listed as a note; any other loss or change fails, as does a field that cobrapy starts to keep. A model loaded with cobrapy lacks these fields, so a file written from it must not replace `model/Human-GEM.yml`.

#### YAML round-trip (RAVEN)
The same round-trip through the RAVEN toolbox. **Gate.**

#### SBML round-trip
The model, with its cross-references and SBO terms merged in, is written to SBML, read back and compared with the model it came from (`testSbmlConversion.py`). `model/Human-GEM.xml` is written at release time and read back by nothing else, so a loss in the SBML writer or reader would otherwise reach a release unnoticed. Identifiers are compared as sets, because the SBML writer emits an identifier listed twice on one entity only once, and returns a single cross-reference as a string rather than a one-element list. **Gate.**

#### YAML lint
`yamllint` over `model/` (line-length rule disabled). **Gate.**

#### Essential metabolic tasks
The number of `metabolicTasks_Essential.txt` tasks the model passes, from `testMetabolicTasks.py`. Any failure blocks the merge. **Gate.**

#### Verification metabolic tasks
The number of verification tasks the model passes, from `testMetabolicTasks.py`. Any failure blocks the merge. **Gate.**

### MEMOTE
The total score, plus per-section and per-test scores, from the [MEMOTE](https://memote.readthedocs.io) suite (`memoteSnapshot.py`). Every pull request runs a fast core subset (skipping the flux-variability, stoichiometric-consistency MILP and matrix-rank tests that dominate runtime). Comment `/run memote` to run the full suite; the score then updates in place. Higher is better, so the comment warns only when the score drops versus the target branch.

Before running, the model is enriched with the cross-references and SBO terms from the annotation tables (the canonical `code/annotateGEM.py` helper), so the annotation tests score against the identifiers Human-GEM actually carries rather than the bare ids in the YAML. The enriched model is used only to build the temporary SBML MEMOTE reads; it is not committed. The score is stored in two sections, `Core subset` and `Full suite`.

### Gene essentiality (Hart 2015)
Gene-essentiality predictions in five cell-line-specific GEMs (DLD1, GBM, HCT116, HeLa, RPE1), built with tINIT2 and evaluated against the CRISPR-Cas9 fitness screen of [Hart _et al._ (2015)](https://doi.org/10.1016/j.cell.2015.11.015). This takes hours and is not run on every pull request; comment `/run gene-essentiality` to run it, and the result posts as its own comment. Only the summary statistics of the comparison are kept here.

A gene counts as essential here when its knockout breaks *any* of the 57 essential tasks, which mixes viability tasks (`GR` growth, `ER` energy and redox) with capability tasks (`SU` substrate utilization, `BS` biosynthesis, `IC` internal conversions). Genes essential only for a capability task, such as the ETF complex for beta-oxidation, are therefore counted as false positives against a proliferation screen. `gradedEssentiality.py` reports the task categories behind every call together with a continuous biomass growth ratio, and scores both against Hart, so the two kinds of essentiality stay separable. The summary reports the all-task and the viability-only MCC side by side, plus the threshold-free AUROC/AUPRC of the growth ratio against the Hart Bayes Factors. See issue #1076.

The growth ratio is the biomass flux of the knockout divided by that of the wild type, on the `GR` task's medium as `gradedEssentiality.py` sets it, which differs from the growth gate above: every input of the task is opened at an uptake of 1000 (cobra `model.medium`) and the other exchange uptakes are closed. Wild-type biomass is therefore bounded by uptake and reaction limits of 1000 rather than by the nutrients, and the ratio is not comparable with the growth value of the gate, which caps each nutrient's uptake at 1.

Every metric is computed over all model genes that Hart scored in the cell line (the `genes` column). A gene that ftINIT left out of a cell line's context model is predicted non-essential there, with growth ratio 1.0, as in the Human1 analysis; the `all` row scores the genes essential in all five lines against the fitness genes of all five lines, over the genes Hart scored in all five lines (Human1 used every Hart gene for this row). A Hart symbol is matched to a model gene through its own symbol first, and through an alias only when the alias is not the current HGNC symbol of another gene (`data/datasets/HGNC_symbols_Hart2015.tsv`).

## 2. Files in this folder

GitHub Actions regenerates the result files and commits them to the pull-request branch. The **Model QC** workflow runs on every pull request and writes every file except the gene-essentiality files and the `Full suite` section of `memote_score.md`. Those take hours, so they are written only when someone comments `/run memote` or `/run gene-essentiality`; their `Run:` line gives the date and the pull request of that run. The commit history of a file (`git log -- data/testResults/<file>`) shows which pull request last wrote it.

| File | Produced by | Contents |
| --- | --- | --- |
| `model_qc_summary.md` | `buildReport.py` | The rendered pull-request comment, built from the files below. Not a test itself. |
| `qc_status.tsv` | `testYamlConversion.py`, `testSbmlConversion.py`, `testMetabolicTasks.py`, `action-yamllint`, `qcModelChecks.py` (via `qcStatus.py`) | One key/value line each for the round-trip, YAML-lint and metabolic-task results and the growth value. |
| `qc_duplicate_keys.csv` | `qcModelChecks.py` | Duplicate `!!omap` keys: entry, scope, key, first and duplicate line numbers. |
| `qc_growth_blockers.csv` | `qcModelChecks.py` | Biomass precursors that cannot be produced; empty when the model grows. |
| `qc_empty_reactions.csv` | `qcModelChecks.py` | Reactions with no metabolites. |
| `qc_reserved_identifiers.csv` | `qcModelChecks.py` | Identifiers in the block reserved for the animal GEMs (MAR/MAM15000-19999): `kind, id, file`. Header only while clean. |
| `qc_annotation_consistency.csv` | `qcModelChecks.py` | Model-vs-annotation-table mismatches, deprecated-identifier use, and `spontaneous`-column problems: `kind, id, issue`. |
| `qc_deprecation_completeness.csv` | `qcModelChecks.py` | Reactions/metabolites removed since the target branch but not added to a deprecated list: `kind, id, issue`. |
| `qc_metabolite_completeness.csv` | `qcModelChecks.py` | Metabolites missing a formula and/or a charge: `metabolite, name, missing_formula, missing_charge`. |
| `qc_reaction_sanity.csv` | `qcModelChecks.py` | Reactions with bound or GPR issues: `reaction, name, issues`. |
| `qc_reversibility.csv` | `reversibilityTest.py` | Reaction directions flagged as alarms (`impossible`), warnings (`questionable`), listed exceptions, and outdated estimates: `reaction, name, lower_bound, upper_bound, dGm_kJ_per_mol, sd_kJ_per_mol, ln_gamma, verdict, note`. |
| `qc_name_consistency.csv` | `qcModelChecks.py` | Entities with no name, and metabolites whose name differs between compartments: `kind, id, issue`. |
| `qc_duplicate_reactions.csv` | `qcModelChecks.py` | Exact-duplicate reaction groups: `group, reaction, equation`. |
| `qc_unused_entities.csv` | `qcModelChecks.py` | Metabolites and genes used by no reaction: `kind, id`. |
| `qc_split_compartments.csv` | `qcModelChecks.py` | Reactions whose chemistry, apart from the metabolites they transport, spans more than one compartment: `reaction, name, compartments, equation`. Reported; only a rise in the count is flagged. |
| `qc_twin_reactions.csv` | `qcModelChecks.py` | Twin reactions with a missing or conflicting EC number: `group, kind, differs, reaction, compartments, genes, ec, equation`, where `kind` is `merge` or `compartment` and `differs` is `EC`, or `EC; GPR` when the GPR differs too (then one twin has no EC number). Reported; only a rise in the count is flagged. |
| `qc_annotation_issues.csv` | `annotationTest.py` | Malformed and cross-compartment-inconsistent cross-references. |
| `qc_structure_consistency.csv` | `structureConsistencyTest.py` | Metabolites whose structure disagrees with the model formula/charge. |
| `macaw_results.tsv` | `macawTests.py` | MACAW dead-end and duplicate findings, one row per reaction that has a finding (tab-separated). |
| `balance_results.csv` | `balanceTest.py` | Mass- and charge-imbalanced reactions. |
| `memote_score.md` | `memoteSnapshot.py` | MEMOTE scores in two sections: the core subset (every pull request) and the full suite (`/run memote`, with a `Run:` line). See the MEMOTE explanation above. |
| `gene-essential.csv` | `gradedEssentiality.py` (`/run gene-essentiality`) | Per-gene matrix across the five cell-line models: per cell line the confusion class (marked `FP->TN` where the viability scoping changes the call), the task categories the knockout breaks, and the biomass growth ratio. |
| `gene-essential_summary.md` | `gradedEssentiality.py`, `diffGeneEssentiality.py` (`/run gene-essentiality`) | `Run:` line, then the summary statistics of the comparison against Hart 2015 (all-task and viability-only MCC and false positives, growth-ratio AUROC/AUPRC with the base rate, and the number of capability-only essential genes), followed by the per-gene changes against the target branch. |
| `gene-essential-diff.csv` | `diffGeneEssentiality.py` (`/run gene-essentiality`) | Per-gene comparison with the target branch for the genes the pull request's model changes can affect: verdicts across the five cell-line models, and the task categories and growth ratio before and after. |
| `gene-essential-unstable.csv` | `gradedEssentiality.py` | Only after a run in several reaction orders (`/run gene-essentiality orders=2`): the (gene, cell line) calls that differ between the orders, with the task categories of each order. The pull-request diff does not count flips in these calls. |
| `README.md` | written by hand | This file. |
