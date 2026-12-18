# ChIP-seq Data Analysis Pipeline

A Snakemake-based pipeline for processing ChIP-seq data on an HPC cluster (LSF / `bsub`), from raw FASTQ files to alignments, peaks, motifs and bigWig tracks.

---

## 1. Introduction

The repository holds two Snakemake workflows and a set of helper scripts:

| Directory | Purpose |
|---|---|
| `Snakemake.PE/` | **Most frequently used.** Paired-end pipeline with fragment-level analysis: fragment-based bigWigs, spike-in QC, broad domain calling (EDD) and replicate-aware group peak calling. Peaks are also called in single-end mode with Homer. |
| `Snakemake.SE/` | Handles both single-end and paired-end data. Each read, including each mate of a pair, is treated as an independent single-end read by Homer. |
| `Script/` | Helper scripts used by the rules and for initialization, dry runs and submission (`chip.init_*.sh`, `chip.dry_run.sh`, `chip.submit_*.sh`, ...). |
| `legacy/`, `obsolete/` | Older versions, kept for reference only. |

### Workflow overview (`Snakemake.PE`)

```
FASTQ (R1/R2)
  └─(cutadapt, optional)─► trimmed FASTQ
      └─(STAR, concordant pairs, unique mappers)─► name-sorted BAM ──► flagstat, alignment stat table
          └─(samtools sort)─► coordinate-sorted BAM
              └─(deduplication, optional)─► dedup BAM ──► dedup stat table
                  ├─► Fragment BED ──┬─► fragment length QC
                  │                  ├─► spike-in counts / spike-in table
                  │                  └─► RPM bigWig (fragments resized to 150 bp; igv.ctr.rpm.bw)
                  ├─► Homer tag directory (single-end style)
                  │     ├─► PeakMode = factor : Homer peaks with and without control
                  │     │                        └─► motifs (Homer, MEME-ChIP)
                  │     └─► PeakMode = histone: Homer peaks vs control
                  ├─► PeakMode = histone: EDD broad domains + log-ratio bigWig
                  └─► PeakMode = factor, per Group:
                        replicate candidate peaks (no control) + fragments of targets and controls
                        └─(DESeq2, FC ≥ 2, FDR < 0.05)─► group peaks ──► motifs (Homer, MEME-ChIP)
```

Main tools: cutadapt, STAR, samtools, Homer, MEME-ChIP, EDD, DESeq2 (R), MACS2 (optional rules) and UCSC bigWig utilities. They are loaded as environment modules (`ChIPseq/1.0`, `STAR/2.7.4`, `Motif/1.0`, `MotifMEME/1.0`, `R/4.4.0`, ...) and conda environments (`snakemake-7.18.2`, `edd_chris`).

---

## 2. Pipeline Setup

This is a one-time setup for each user.

1. Clone the repository:
   ```bash
   git clone https://github.com/hwlim/ChIPseq.git "<installation folder>/ChIPseq"
   ```
2. Set the environment variables in `~/.bashrc`, so that cluster jobs inherit them too:
   ```bash
   export CHIP_SEQ_PATH="<installation folder>/ChIPseq"
   export PATH=$CHIP_SEQ_PATH/Script:$PATH
   ```
   The Snakefiles use `CHIP_SEQ_PATH` to find the rule files (`rules.*.smk`, `validate.smk`), `cluster.yml` and `Script/edd.conf`.
3. Make sure the lab's shared library is set up and `COMMON_LIB_BASE` is defined. The initialization and submission scripts source `$COMMON_LIB_BASE/commonBash.sh` and stop if it is missing.
4. Check that you can access the required modules and the conda environments `snakemake-7.18.2` and `edd_chris`.

---

## 3. Job Setup

Create one working directory per project. Run every step below from inside that directory.

### 3.1 Initialization

```bash
mkdir -p /path/to/project && cd /path/to/project
chip.init_PE.sh      # paired-end, fragment-level pipeline (recommended)
# or
chip.init_SE.sh      # single-end, or paired-end data processed read by read
```

The script checks that `COMMON_LIB_BASE` and `CHIP_SEQ_PATH` are set, then copies two template files into the current directory. It asks before overwriting an existing file.

| File | Description |
|---|---|
| `Snakefile` | Workflow entry point with user settings at the top (section 3.3). Rule definitions stay in the repository and are loaded with `include:`. |
| `sample.tsv` | Sample metadata template (section 3.2). |

Then put the raw FASTQ files, or symlinks to them, in `0.Fastq/`:

```
project/
├── 0.Fastq/        # raw FASTQ files (or symlinks)
├── Snakefile
└── sample.tsv
```

### 3.2 Sample metadata (`sample.tsv`)

`sample.tsv` is a tab-separated file with a header row. Lines starting with `#` are ignored. Every data line must have the same number of columns; `validate.smk` checks this. `Id` and `Name` must be unique.

| Column | Description |
|---|---|
| `Id` | Unique sample ID (used for names of trimmed FASTQ files) |
| `Name` | Unique sample name (used for all downstream output folders) |
| `Group` | Sample group, i.e. replicates of one condition. Used for group-wise peak calling. |
| `Fq1` | Read 1 FASTQ file name, without path |
| `Fq2` | Read 2 FASTQ file name. For `Snakemake.SE`, use `NULL` for single-end data. |
| `Ctrl` | `Name` of the control (input/IgG) sample; `NULL` for none |
| `PeakMode` | `factor` (TF: narrow peaks, motifs, group peaks), `histone` (broad: Homer histone peaks + EDD), or `NULL` (no peak calling, e.g. input samples) |
| `PeakOpt` | Extra Homer options passed to `chip.peakCallFactor.sh` / `chip.peakCallHistone.sh` (e.g. `-size 1000 -minDist 2000`); `NULL` for none |
| `DownSample` | *(`Snakemake.SE` only, optional)* Per-sample downsampling depth in reads; 0 = off |

- Control samples must also be listed as their own rows, with `Ctrl = NULL` and `PeakMode = NULL`. Keep each `Group` to a single `PeakMode`. For factor groups, list at least 2 replicates, each with its own control, so that group peak calling can run (section 5).
- For histone mode, *-fdr 0.001* is recommended.

Example:

| Id | Name | Group | Fq1 | Fq2 | Ctrl | PeakMode | PeakOpt |
|---|---|---|---|---|---|---|---|
| Input_rep1 | Input_rep1 | Input | Lib01_1.fq.gz | Lib01_2.fq.gz | NULL | NULL | NULL |
| Input_rep2 | Input_rep2 | Input | Lib02_1.fq.gz | Lib02_2.fq.gz | NULL | NULL | NULL |
| TF_rep1 | TF_rep1 | TF | Lib03_1.fq.gz | Lib03_2.fq.gz | Input_rep1 | factor | NULL |
| TF_rep2 | TF_rep2 | TF | Lib04_1.fq.gz | Lib04_2.fq.gz | Input_rep2 | factor | NULL |
| K27me3_rep1 | K27me3_rep1 | K27me3 | Lib05_1.fq.gz | Lib05_2.fq.gz | Input_rep1 | histone | -size 1000 -minDist 2000 |
| K27me3_rep2 | K27me3_rep2 | K27me3 | Lib06_1.fq.gz | Lib06_2.fq.gz | Input_rep2 | histone | -size 1000 -minDist 2000 |

The actual file is tab-separated, with one tab between columns.

### 3.3 User configuration (`Snakefile`)

Edit the settings at the top of the copied `Snakefile` (`Snakemake.PE` defaults shown):

| Parameter | Description | Default |
|---|---|---|
| `genome`, `genomeFa`, `chrom_size`, `peak_mask`, `star_index`, `species_macs` | Genome build and resources. Blocks for hg38 (active) and mm10 (commented out) are provided; switch by commenting one out. | hg38 |
| `spikein_chrom_size`, `spikePrefix` | Spike-in genome chromosome sizes and chromosome-name prefix (e.g. `dm-` for *Drosophila*). Spike-in counts are meaningful only if `star_index` includes the spike-in genome (e.g. the commented `hg38_allChr_v29_plusDm6`). | dm6, `dm-` |
| `meme_db` | Motif database for MEME-ChIP | `Merged_By_Lim.meme` |
| `adapter` | Adapter for trimming: Illumina universal, or Nextera for ATAC-seq / CUT&Tag | `AGATCGGAAGAGC` |
| `trim_minLen`, `trim_minQual` | cutadapt minimum length and quality | 20, 20 |
| `chrRegexAll` | Chromosomes kept in fragment files (main + spike-in) | `^chr[0-9XY]+$\|^dm-chr[0-9XYLR]+$` |
| `chrRegexTarget` | Chromosomes used for tag directories, peaks and bigWigs | `^chr[0-9XY]+$` |
| `star_module`, `star_option` | STAR version and options (unspliced, concordant pairs, unique mappers, max mate gap 2 kb) | `STAR/2.7.4` |
| `doTrim` | Run adapter trimming | `False` |
| `doDedup` | Remove PCR duplicates | `True` |
| `robustFragLen` | Estimate fragment length separately and use it in place of Homer's estimate | `False` |
| `Homer_tbp` | Homer tags-per-position for tag directories. Use 0 if deduplicating. | 0 |
| `fastqDir`, `alignDir`, `dedupDir`, `qcDir`, `sampleDir`, `GroupPeakDir` | Output directory names | see section 5 |

Cluster resources (CPU, memory in MB, wall time) for each rule are set in `$CHIP_SEQ_PATH/Snakemake.PE/cluster.yml` (or `Snakemake.SE/cluster.yml`).

---

## 4. Submission

### 4.1 Dry run

```bash
chip.dry_run.sh
```

This runs `snakemake -np` in the `snakemake-7.18.2` conda environment and lists the jobs that would run. Use it to catch errors in `sample.tsv` or missing input files before submitting.

### 4.2 Submit to the cluster

```bash
chip.submit_PE.sh    # for Snakemake.PE
chip.submit_SE.sh    # for Snakemake.SE
```

`chip.submit_PE.sh` checks that `./Snakefile` and `cluster.yml` exist, then submits one master LSF job (queue `rhel9`, 48 h wall time). The master job runs Snakemake, which submits each rule as its own `bsub` job, up to 50 at a time, with resources taken from `cluster.yml`.

### 4.3 Monitoring and re-running

- Master job logs: `submit.out` / `submit.err`
- Per-rule job logs: `logs/<rule>.<sampleName>.out` / `.err`
- Snakemake resumes from finished outputs: after fixing a failure, run the submit script again. If a run was killed and the directory is still locked, run `snakemake --unlock` first.

---

## 5. Results

`Snakemake.PE` output layout:

```
project/
├── 0.Fastq.Trim/                       # trimmed FASTQ (if doTrim)
├── 1.1.Align/<Name>/
│   ├── align.sortByName.bam            # STAR alignment, name-sorted
│   ├── align.bam(.bai)                 # coordinate-sorted
│   ├── star.log, *.final.out           # STAR logs
│   └── flagstat.txt                    # samtools flagstat
├── 1.3.Align.dedup/<Name>/
│   ├── align.bam(.bai)                 # deduplicated BAM (if doDedup)
│   └── align.metric                    # duplication metrics
├── 2.QualityControl/
│   ├── alignStat.txt                   # alignment statistics, all samples
│   ├── dedupStat.{txt,html}            # duplication rates, all samples
│   └── spikein.txt                     # spike-in counts and fractions, all samples
├── 3.Samples/<Name>/
│   ├── fragment.bed.gz                 # properly paired, non-duplicate fragments
│   ├── TSV.SE/                         # Homer tag directory (+ Autocorrelation.png)
│   ├── igv.ctr.rpm.bw                  # RPM bigWig, fragments resized to 150 bp
│   ├── QC/
│   │   ├── fragLen.{txt,png}           # fragment length distribution
│   │   └── spikeCnt.txt                # spike-in counts and scale factor
│   ├── HomerPeak.factor/               # PeakMode = factor
│   │   ├── peak.exBL.1rpm.bed          #   200 bp peaks vs control, blacklist-filtered, ≥1 RPM
│   │   └── Motif/{Homer.all,MEME.random5k}/
│   ├── HomerPeak.factor.wo_ctrl/       # PeakMode = factor; peaks without control (group peak candidates)
│   ├── HomerPeak.histone/              # PeakMode = histone
│   │   └── peak.exBL.bed               #   Homer histone-mode regions vs control, blacklist-filtered
│   └── EDD/                            # PeakMode = histone
│       ├── peak.exBL.bed               #   EDD broad enriched domains
│       └── igv.log_ratio.bw            #   ChIP/control log ratio track
├── 4.GroupPeak/<Group>/                # PeakMode = factor, per Group
│   ├── findDiffPeak.DESeq2.yml         # auto-generated DESeq2 config
│   └── Diff.FC2.0_FDR0.050/
│       ├── data.all.txt                # DESeq2 statistics for all candidate peaks
│       ├── peak.Up.bed                 # replicate-supported peaks enriched over control
│       └── Motif/{Homer.all,MEME.random5k}/
└── logs/                               # per-job cluster logs
```

### Group peak calling (`4.GroupPeak/`)

Group peak calling uses replicates to find peaks that are consistently enriched over control.

**Which groups:** each `Group` that has at least one row with `PeakMode = factor`. Histone groups are not supported yet (see Limitations below).

**Steps:**
1. **Candidate peaks:** each target sample in the group is peak-called by Homer in factor mode *without* control (`3.Samples/<Name>/HomerPeak.factor.wo_ctrl/peak.exBL.1rpm.bed`). These per-sample peaks make up the candidate list.
2. **Config:** `Script/chip.make_group_peak_yml.py` writes `4.GroupPeak/<Group>/findDiffPeak.DESeq2.yml`, which contains:
   - `peak`: the candidate peak files of the target samples
   - `alignment`: two groups of `fragment.bed.gz` files:
     - `Control` (denominator): the unique, non-`NULL` entries in the `Ctrl` column of the group's rows
     - `<Group>` (numerator): the `Name`s of the group's rows
   - `genome`: from the Snakefile setting
   - Fixed settings: `FC: 2`, `FDR: 0.05`, `PValue: NULL`, `independentFiltering: FALSE`, `ignore_ttc: FALSE`
3. **Differential test:** `findDiffPeak.DESeq2.r` runs inside `4.GroupPeak/<Group>/` and compares target and control fragment counts over the candidate peaks with DESeq2. `Diff.FC2.0_FDR0.050/peak.Up.bed` holds the peaks enriched in the target over control (FC ≥ 2, FDR < 0.05). `data.all.txt` holds statistics for all candidates.
4. **Motifs:** Homer and MEME-ChIP (5,000 randomly chosen peaks) run on `peak.Up.bed`.

**Requirements:**
- At least **2 target samples** and at least **2 distinct control samples** in the group, for DESeq2 dispersion estimation; otherwise the job fails.
- Controls are found through the `Ctrl` column, so each replicate should point to its matching control. In the example in section 3.2, `TF_rep1 → Input_rep1` and `TF_rep2 → Input_rep2`.

**Limitations:**
- **Fixed settings:** the FC and FDR cutoffs and the other DESeq2 settings are hard-coded in `chip.make_group_peak_yml.py`. The result folder name `Diff.FC2.0_FDR0.050` is hard-coded in `Snakemake.PE/rules.post.smk` and in `rule all`. To change the cutoffs, change both places together, or Snakemake will report missing outputs.
- **Histone groups:** not supported. The candidate peak path (`HomerPeak.factor.wo_ctrl`) is factor-specific. The pipeline has a `call_peak_histone_wo_control` rule, but it isn't connected to group peak calling.
- **One `PeakMode` per group:** if a group mixes `factor` and `histone` rows, every sample in it is treated as a factor target. Keep each `Group` to a single `PeakMode`.

### Optional outputs

The rules below are defined but not in `rule all`. Build any of them by naming the target file, e.g. `snakemake ... 3.Samples/TF_rep1/igv.ctr.rpm.subInput.bw`, or by adding it to `rule all`.

| Output (under `3.Samples/<Name>/`) | Description |
|---|---|
| `igv.frag.rpm.bw` | RPM bigWig from full-length fragments |
| `igv.ctr.rpsm.bw`, `igv.frag.rpsm.bw` | Spike-in normalized (RPSM) bigWigs |
| `igv.*.subInput.bw` | Control-subtracted bigWigs |
| `igv.ctr.rpm.log2fc.bw` | ChIP/control log2 fold change |
| `igv.nfr.con.bw`, `igv.nuc.con.bw` | Short (< 120 bp) and long (> 150 bp) fragment tracks |
| `HomerPeak.*/heatmap.*.png` | Peak profile heatmaps |
| `HomerPeak.histone.wo_ctrl/`, `HomerPeak.factor.spikein/` | Histone peaks without control; spike-in-aware factor peaks |
| `MACS2.factor/`, `MACS2.factor.relax/`, `MACS2.histone/` | MACS2 (BAMPE) peak calls and fold-change / p-value tracks |
| `QC/base_freq.{png,html}` | Base composition QC from fragments |

### `Snakemake.SE` outputs

The `Snakemake.SE` layout is similar, with a few differences. Per-sample results go to `2.Samples/<Name>/`; the bigWig is `igv.bw`, built from the Homer tag directory `TSV/`; and motifs are under `Motif/`. It also has optional downsampling (`1.2.Align.downSample/`) and group-averaged bigWigs (`3.1.bigWig_avg/`). There is no spike-in, EDD or group peak calling.

---

## Notes

- `Homer_tbp = 0` is recommended when `doDedup = True`.
- STAR's concordant-pair option does not guarantee that both mates align (see `Snakemake.PE/README.md`).
- Group peak calling needs replicates and their controls listed in the `Ctrl` column. See "Group peak calling" in section 5.
