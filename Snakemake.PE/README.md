# Plan

- Remove filtering step --> intrinsic handling by options in worker scripts
- Use both of BAM and fragment for downstream anlaysis
- Script to generate pooled processing configuration by parsing Snakefile and sample.tsv automatically 
- User manual
- 2026/08/12: STAR alignment using concordant pair option does not guarantee alignment of both mates. STAR does not have an option to guarantee, but only provides --outFilterScoreMinOverLread and --outFilterMatchNminOverLread. 