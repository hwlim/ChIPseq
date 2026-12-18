# Notes: plans, issues and design notes

Developer log for the ChIP-seq pipeline. See `CLAUDE.md` for how to maintain this file.

## Plan

- **2026-12-18: Proper-pair filter in `Snakemake.PE` `csort_bam`.** Add `samtools view -u -f 0x2 | samtools sort ... -` so that `align.bam` and everything after it contain only proper pairs. `flagstat` and `alignStat` keep reading `align.sortByName.bam`, so they still report singletons. Not applicable to `Snakemake.SE`. The CSEM path (`do_csem = True`) would not be covered.
- **2026-12-18: Make group peak cutoffs configurable.** Add `groupPeak_FC` and `groupPeak_FDR` settings to the Snakefile. Pass them to `chip.make_group_peak_yml.py` (`--fc` / `--fdr`) and build the `Diff.FC*_FDR*` folder name from them in one place. Check how `findDiffPeak.DESeq2.r` names its output folder first.
- **2026-12-18: Group peak calling for histone groups.** Use the existing `call_peak_histone_wo_control` output as candidate regions and make `chip.make_group_peak_yml.py` take a mode or peak path. Open question: does `findDiffPeak.DESeq2.r` handle broad regions, or should histone groups use `findDiffDomain.spike.r`?
- **2026-12-18: Introduce `config.yml`, following `../Cutlery`.** Users edit a commented `config.yml` and don't touch the `Snakefile`; copying the `Snakefile` stays as an "advanced" mode.
  - Add `Snakemake.PE/config.yml` (genome, spike-in, trimming, STAR, dedup, directories, group peak FC/FDR, on/off switches for optional outputs) and a repository-side `Snakefile_Default`. It reads the config, builds `rule all` from the switches, and `include:`s the existing rule files.
  - `chip.init_PE.sh` copies `config.yml` by default, and the `Snakefile` with `-a`. `chip.submit_PE.sh` and `chip.dry_run.sh` use `-s Snakefile_Default` when `./config.yml` exists.
  - Then do the same for `Snakemake.SE`, and update README section 3.
- From `Snakemake.PE/README.md` (earlier plans):
  - Remove the filtering step and let the scripts handle it through options.
  - Use both BAM and fragment files downstream.
  - Generate the pooled processing configuration automatically.
- `trim_maxLen` (cutting reads to a maximum length) is declared but not implemented.

## Issues

- **Singletons can reach the BAM.** STAR accepts a single-mate alignment when that mate is at least 66% of the pair's combined length. This can happen after uneven trimming, when the longer mate is about 1.94 times the shorter or more. Fragments filter with `-f 0x2`, but `TSV.SE` (Homer peaks), dedup and other users of `align.bam` may include singletons. See the Plan item above.
- **Group peak settings are hard-coded:** `FC: 2`, `FDR: 0.05` and other settings in `Script/chip.make_group_peak_yml.py:94-106`. The folder name `Diff.FC2.0_FDR0.050` is in `Snakemake.PE/rules.post.smk` and `rule all`.
- **Mixed-mode groups:** a `Group` with any `factor` row is treated as fully factor, so histone rows in it also get factor candidate peaks. There is no validation yet.
- **`Snakemake.PE/sample.tsv` template:** it points `Ctrl` at input samples that aren't listed as rows.
- **Old submit scripts:** `0.submit.snakemake.sh` in `Snakemake.PE` and `Snakemake.SE` points to old `~/bin/Pipeline/...` paths for `cluster.yml`. They have been replaced by `Script/chip.submit_*.sh`.
- **`Script/chip.dry_run.sh` points to Cutlery:** when `./config.yml` exists, it runs `${CUTLERY}/Snakemake/Snakefile_Default`.
- **`Snakemake.SE` downsampling** works on single reads, not pairs, so it can leave unpaired mates.
- **`Snakemake.SE` deduplication** assumes paired-end data.

## Notes

- **Trimming** (`doTrim`, off by default): cutadapt in paired mode keeps mates in step. `--pair-filter=any` drops both mates if either is too short, so trimmed FASTQ files have no singletons. Mates are trimmed separately, so their lengths can differ.
- **`align.sortByName.bam`** is STAR's output order (mates next to each other), not a true name sort.

## Done

