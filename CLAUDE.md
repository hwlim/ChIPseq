# CLAUDE.md

Guidance for Claude Code when working in this repository.

## Repository overview

This is a Snakemake-based ChIP-seq pipeline for an LSF HPC cluster (CCHMC). It runs from FASTQ files through alignment, peaks and motifs to bigWig tracks.

- `Snakemake.PE/`: the main, most-used pipeline. Paired-end, fragment-level analysis: spike-in QC, EDD, and group peak calling with DESeq2.
- `Snakemake.SE/`: single-end pipeline. It also accepts paired-end data, but treats each mate as a separate read.
- `Script/`: helper scripts for initialization, dry runs and submission (`chip.init_*.sh`, `chip.dry_run.sh`, `chip.submit_*.sh`), and the scripts the rules call.
- `legacy/`, `obsolete/`: old code. Don't change it unless asked.

Each pipeline has a `Snakefile` holding the user settings and `rule all`, plus rule files (`rules.pre.smk`, `rules.post.smk`, `validate.smk`) loaded with `include:` through `$CHIP_SEQ_PATH`. Users copy only `Snakefile` and `sample.tsv` into a project folder; the rule files always load from the repository.

## Conventions

- Indent `.smk` files and Snakefiles with **tabs**.
- Every rule's `shell:` block starts with `module purge` and then `module load ...` (e.g. `ChIPseq/1.0`, `R/4.4.0`, `Motif/1.0`).
- Many helper tools (`ngs.*`, `star.align.sh`, `findDiffPeak.DESeq2.r`, ...) come from the lab's shared library, `$COMMON_LIB_BASE` / the `ChIPseq` module, not from this repository. Don't guess how they behave: say when one hasn't been checked.
- Settings a user might change belong in the `Snakefile` header, with defaults also set in the rule files (`if 'x' not in locals(): ...`) so older project Snakefiles keep working.
- If you change an output path, update the rule, every rule that uses that file as input, and `rule all` together. Some paths are hard-coded in several places (e.g. `Diff.FC2.0_FDR0.050`).
- Changes in `Snakemake.PE` may need matching changes in `Snakemake.SE`, and the reverse. Check both, but remember they differ: SE sorts inside STAR and can take single-end input.
- Resources for each rule are set in each pipeline's `cluster.yml`, with memory in MB.
- You can't run the pipeline here, because it needs the HPC modules and data. The check to suggest is a dry run: `chip.dry_run.sh` (`snakemake -np`).

## Documentation rules

### README.md: keep it in step with the code

`README.md` is the user manual. **Whenever a change affects users, update `README.md` in the same task.** That includes:
- new, removed or renamed rules or outputs
- changed defaults or Snakefile settings
- `sample.tsv` columns
- the setup, initialization or submission steps
- the results layout
- known limitations

Keep the existing section structure (1. Introduction, 2. Pipeline Setup, 3. Job Setup, 4. Submission, 5. Results, Notes). Check what you write against the code, and don't describe behavior you haven't confirmed. The user also edits `README.md` by hand, so read the current file before editing it and keep their changes.

### Note.md: plans, issues and notes

`Note.md` is the running record of plans, known issues and design notes. It is for the developer, not for users.
- Add an entry when you find a bug, limitation or design question that isn't fixed in the same task, or when the user decides on or postpones a change.
- When an issue is fixed or a plan is done, move its entry to **Done** with the date and a one-line summary.
- Put each item in the right section (Plan / Issues / Notes / Done). Date entries as `YYYY-MM-DD` and point to code as `file:line` where it helps.
- Read `Note.md` at the start of non-trivial work to see open items that might be related.
