# Model curation scripts

This directory holds scripts used to make curation changes to Human-GEM when the number of changes is too large to view or reproduce practically. Keeping the scripts here improves the transparency of how the model was changed.

The one-off curation scripts from the Human1 series (2018-2024) have been removed for the Human2 release to keep the repository lean. They remain in the git history and in the last Human1 release, [v1.19.0](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v1.19.0). New curation scripts should be added here.

## Scripts

Each script edits the model files in place and takes `--dry-run`. The per-entity table of a scripted change is in `data/modelCuration/`, and the commit that made the change gives the command.
- `backfillDeprecatedColumns.py --table data/modelCuration/<name>.tsv` gives `data/deprecatedIdentifiers/deprecatedReactions.tsv` and `deprecatedMetabolites.tsv` the columns of `model/reactions.tsv` and `model/metabolites.tsv` that they lack, and fills cells from a table (list, id, column, value). `--dry-run` reports what would change.
- `applyCurationTable.py --table data/modelCuration/<name>.tsv` applies a per-entity table of annotation changes (entity, field, before, after) to `model/Human-GEM.yml` (reaction, metabolite and gene names, metabolite formula and charge, reaction EC numbers, rxnFrom, references, reaction subsystem (the new value must be a subsystem already in use), gene rules written with gene symbols, and equations written as `id:coefficient` pairs; a gene row with before `present` and an empty after deletes a gene that no reaction uses) and to the columns of `model/reactions.tsv`, `model/metabolites.tsv` and `model/genes.tsv`. A row is applied when the current value equals `before`; any other value stops the script before it writes. The files are edited line by line, so the lines the table does not change stay as they are. `--dry-run` reports what would change.
