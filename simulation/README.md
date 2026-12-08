# Simulations

Scripts that reproduce the paper's simulation study: ratePlacer on simulated ancient reads
(Fig. 1B/D, Fig. S2), and BEAST X tip dating of the same simulations (Fig. 1A/C, Fig. S1).
Section 2.1 and Section 4.4 of the paper describe the design.

Every setting is a parameter: the trees, model parameters, number of replicates, read
length and count, damage and sequencing-error settings, masking, and the ratePlacer and
BEAST options. The `configs/paper_*.conf` files hold the paper's scenarios. See
[Notes](#notes) for how these scripts relate to the paper's runs.

- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Steps](#steps)
- [Paper figures](#paper-figures)
- [Configuration](#configuration)
- [Output layout](#output-layout)
- [Notes](#notes)
- [Files](#files)

## Requirements

| Tool | Used in | Version in the paper |
|------|---------|----------------------|
| `gfl`, `ratePlacer` (this repository, `make`) | 1, 4 | |
| Python ≥ 3.8 (standard library only) | all | |
| [IQ-TREE 2](http://www.iqtree.org/) (AliSim) | 1 | 2.3.7 |
| [tronko](https://github.com/lpipes/tronko) (`tronko-build`, `tronko-assign`) and [BWA](https://github.com/lh3/bwa) | 2, 4 | tronko commit `f12b6eb` (2025-03-28) |
| [gargammel](https://github.com/grenaud/gargammel) `deamSim` | 3 | |
| [ART](https://www.niehs.nih.gov/research/resources/software/biostatistics/art) `art_illumina` | 3 | |
| [BEAST X](https://beast.community/) (`beast`, `loganalyser`) | 5 | 10.5.0 |
| [GNU parallel](https://www.gnu.org/software/parallel/) (optional; otherwise `xargs -P`) | all | |
| R with ggplot2, patchwork, dplyr, tidyr, ggtext | figures | |

Tools are found on `PATH`; set e.g. `IQTREE=/path/to/iqtree2` in the config or the
environment otherwise. The scripts need bash ≥ 3.2.

## Quick start

Build ratePlacer first (`make` in the repository root). Then, from this directory:

```bash
./01_simulate.sh configs/paper_mid.conf
```

```bash
./02_tronko_build.sh configs/paper_mid.conf
```

```bash
./03_reads.sh configs/paper_mid.conf
```

```bash
./04_ratePlacer.sh configs/paper_mid.conf
```

```bash
./05_beast.sh configs/paper_mid.conf
```

Results go to `results/tree_conf_mid/125000/param_1/` (set `SIM_ROOT` or `SIM_DIR` to change
this). Any setting can be overridden for one command, e.g. a quick test run:

```bash
NUM_REPEATS=3 REF_LEN=5000 SIM_ROOT=/tmp/simtest ./01_simulate.sh configs/paper_mid.conf
```

Each step skips replicates whose outputs already exist (set `FORCE=1` to redo them), so
an interrupted step can simply be rerun. Each replicate writes one log per step to
`<rep>/logs/<step>.log`; failed replicates are listed at the end of the step.

## Steps

| Step | Script | What it does (per replicate) |
|------|--------|------------------------------|
| 1 | `01_simulate.sh` | AliSim: GTR+F+Γ with the parameters in `PARAM_FILE`, along `SIM_TREE`, `REF_LEN` sites. Splits the alignment into `reference.fa.gz` (the tips of `REF_TREE`) and `ancient.fa.gz` (the other tips). Builds the ratePlacer database from the **true** reference tree and the **true** parameters (`make_truth_db.py`; nothing is fitted) and runs `gfl`. Also writes `taxa.csv` and `true_assignment.csv` once per run. |
| 2 | `02_tronko_build.sh` | `tronko-build -l` on the true reference tree, and `bwa index` of `reference.fa.gz`. |
| 3 | `03_reads.sh` | Samples `NUM_READS` reads of `READ_LEN` bp uniformly from the ancient sequences (`sample.fa.gz`). Adds deamination with `deamSim -damage 0.03,0.4,0.00001,0.7` (`deamin.fa.gz`), then sequencing error with `art_illumina -ss HS25 -amp -na -c 1 -qs 0 -qs2 0` (`deamin_seqError.fq.gz`). |
| 4 | `04_ratePlacer.sh` | Runs ratePlacer (`-m 3 -A 0 -c 0 -r 1 -C 500b`) under each condition in `CONDITIONS`, then collects the ages into one CSV per condition. |
| 5 | `05_beast.sh` | Merges the reads into a consensus tip (or one tip per sample), writes it into the BEAUti template, runs BEAST X and `loganalyser`, then collects the ages. |
| – | `plots/makePanelFigure.R` | Fig. 1, S1 and S2 from the collected CSVs. |

The ratePlacer conditions in step 4:

| Condition | Reads | Placement | Error model | Fig. S2 column |
|-----------|-------|-----------|-------------|----------------|
| `full` | whole ancient sequences | true node, `-k 0` | error-free | 1 (A, F, K, P) |
| `true` | `sample.fa.gz` | true node, `-k 0` | error-free | 2 (B, G, L, Q) |
| `tronko` | `sample.fa.gz` | tronko, then ML re-placement (`-k 1`) | error-free | 3 (C, H, M, R) |
| `damage_nomask` | `deamin_seqError.fq.gz` | tronko, `-k 1` | quality scores | 4 (D, I, N, S) |
| `damage_mask` | `deamin_seqError.fq.gz`, masked | tronko, `-k 1` | quality scores | 5 (E, J, O, T); Fig. 1B/D |

- *Error-free*: an empty error profile with `-E 1e-8` (`RP_ERROR_RATE_CLEAN`), i.e. a
  negligible per-base error rate.
- *Quality scores*: per-base likelihoods from ART's Phred scores, log(1 − e) for the called
  base and log(e/3) for the others.
- *Masked*: possible deamination at the read ends is set to missing data: T where the
  reference has C in the first 15 bases, and A where it has G in the last 15 bases
  (double-stranded library; `MASK_LEN`, `LIBRARY`). The damage model of the paper's
  Section 4.3 is **not** used in the simulations.

## Paper figures

The figure script expects one directory per scenario, each the `SIM_DIR` of one config:

| Directory | Config | True age, sample | Reads | Panels |
|-----------|--------|----------|-------|--------|
| `mid` | `paper_mid.conf` | 0.001, single sample | 1,000 | Fig. 1A, 1B; S1A, S1B; S2 F–J |
| `old` | `paper_old.conf` | 0.01, single sample | 1,000 | S2 P–T |
| `young` | `paper_young.conf` | 0.0001, single sample | 10,000 | S2 A–E |
| `mid_multi` | `paper_mixed.conf` (ratePlacer), `paper_mixed_beast.conf` (BEAST) | 0.001, mixed sample (three lineages) | 1,000 (BEAST: 50,000) | Fig. 1C, 1D; S1C; S2 K–O |

All use 1000 replicates for ratePlacer and 100 (000–099) for BEAST, 125,000 sites and
50-bp reads. `old` and `young` need steps 1–4 only (no BEAST). For the mixed sample, run
steps 1, 2, 3 and 4 with `paper_mixed.conf`, then steps 3 and 5 with
`paper_mixed_beast.conf`.

```bash
mkdir -p tree_conf
ln -s ../results/tree_conf_mid/125000/param_1 tree_conf/mid
ln -s ../results/tree_conf_old/125000/param_1 tree_conf/old
ln -s ../results/tree_conf_young/125000/param_1 tree_conf/young
ln -s ../results/tree_conf_mid_multi/125000/param_1 tree_conf/mid_multi
Rscript plots/makePanelFigure.R tree_conf figures
```

This writes `figure_2x2.png` (Fig. 1), `beast_figs_supplemental.png` (Fig. S1) and
`figCombined_supp.png` (Fig. S2).

## Configuration

`configs/defaults.conf` lists and documents every setting. The main ones:

| Setting | Default | Meaning |
|---------|---------|---------|
| `SIM_DIR` | from the config | output directory for this scenario |
| `SIM_TREE` | | tree to simulate on: the references plus the ancient tips, ultrametric, ancient tips shortened by their age |
| `REF_TREE` | | the reference tree: `SIM_TREE` without the ancient tips |
| `PARAM_FILE` | `inputs/parameters/param_1.txt` | α; base frequencies; GTR rates AC AG AT CG CT GT (the [`<tree>_parameter.txt`](../docs/file_formats.md#tree_parametertxt) format) |
| `TRUE_ASSIGNMENT` | empty | CSV of each ancient tip's true branch. Empty = derived from the trees by `true_assignment.py`. |
| `NUM_REPEATS`, `FIRST_REPEAT` | 1000, 0 | replicates |
| `JOBS` | 4 | replicates run at the same time |
| `SEED` | 1 | replicate *r* uses seed `SEED + r` (AliSim, read sampling, ART) |
| `REF_LEN`, `READ_LEN`, `NUM_READS` | 125000, 50, 1000 | |
| `BRIGGS`, `ART_OPTS` | as in the paper | damage and sequencing-error settings |
| `CONDITIONS` | all five | step 4 conditions to run |
| `RP_OPTS`, `RP_THREADS` | `-m 3 -A 0 -c 0 -r 1 -C 500b`, 1 | ratePlacer options |
| `RP_ERROR_RATE_CLEAN` | 1e-8 | `-E` for the error-free conditions (`full`, `true`, `tronko`) |
| `MASK_LEN`, `LIBRARY` | 15, double | deamination masking |
| `BEAST_MODE` | single | `single` or `mixed` |
| `BEAST_COLUMN_SINGLE`, `BEAST_COLUMN_MIXED` | 4, 4 | `loganalyser` column taken as the estimate (4 = median in BEAST X) |

To simulate a new scenario, write a config with your own `SIM_TREE` and `REF_TREE`. The
ancient tips can have any names. Read names are `<tip>_<start>_<index>`.

## Output layout

```
<SIM_DIR>/
  taxa.csv, true_assignment.csv, simulation_tree.nwk, reference_tree.nwk
  age_estimates_full.txt                          # step 4, one CSV per condition:
  age_estimates_<L>_<N>_noReassign.txt            #   age, CI_lower, CI_upper,
  age_estimates_<L>_<N>_tronko.txt                #   LR_CI_lower, LR_CI_upper,
  age_estimates_<L>_<N>_tronko_deamin_seqError_errorCorrection_{noMask,mask_15}.txt
  beast/{fullLength,trueSequence,deamin_mask_15_seqError}.csv     # step 5, single
  beast_deamin_mask_15_seqError.csv, deamin_mask_15_seqError_separate.csv   # step 5, mixed
  logs/                                           # replicate lists, joblogs
  000/
    reference.fa.gz, ancient.fa.gz
    rateplacer_database/   0_reference.txt, 0_parameter.txt, 0_likelihood.txt
    tronkoDB/
    fullLength/            ratePlacerInputs/, ratePlacer/full.{summary,log}
    shortReads/<L>/<N>/
      sample.fa.gz, deamin.fa.gz, deamin_seqError.fq.gz
      tronko/{sample,deamin_seqError}/   tronkoAssignments.txt, tronkoAlignments.fa.gz
      ratePlacerInputs/    *_align.txt, *_assign.txt, *_map.txt, *_error.txt
      ratePlacer/          <condition>.summary, <condition>.log
      beast_sim/           <run>.xml, <run>_beast.log, <run>_beast_analyzed.txt
    logs/                  one log per step
```

The CSV names are those of the paper's files, which the figure script reads. The ages are
in substitutions per site. For BEAST, the figure script converts with
`age × −1 × clock.rate`.

## Notes

- These scripts were assembled from the collection of scripts used for the paper's runs,
  which were not organised as a single pipeline. They are combined here into one script per
  step, with every setting in the config, and Python helpers that need only the standard
  library.
- The paper's runs were not seeded, so individual replicates cannot be reproduced exactly;
  the distributions should match. Here AliSim (`-seed`), the read sampling and ART (`-rs`)
  are seeded (`SEED`). `deamSim` is not seeded; add a seed through `DEAMSIM_OPTS` if your
  version supports one.

## Files

```
01_simulate.sh … 05_beast.sh   pipeline steps
common.sh                      shared setup (config loading, parallel runner)
configs/defaults.conf          all settings, with defaults and documentation
configs/paper_*.conf           the paper's scenarios
inputs/trees/                  simulation trees (tree_conf_{mid,old,young,mid_multi}.nwk)
                               and the reference tree (tree_conf_ref.nwk)
inputs/parameters/param_1.txt  GTR+Γ parameters (α, base frequencies, rates)
inputs/true_assignment/        the paper's true-placement files
inputs/beast_templates/        BEAUti templates (gzipped):
  single_sample.xml.gz           single sample, merged reads as one tip
  multi_sample_merged.xml.gz     mixed sample, reads of all samples merged into one tip
  multi_sample_separate.xml.gz   mixed sample, one tip per sample
scripts/                       Python helpers (standard library only):
  simtools.py                    shared Newick, FASTA/FASTQ and node-numbering code
  split_alignment.py             AliSim output -> reference.fa.gz, ancient.fa.gz
  make_truth_db.py               true tree -> <tree>_reference.txt
  true_assignment.py             true branch of each ancient tip
  make_taxa.py                   taxonomy file for tronko-build
  sample_reads.py                read sampling
  true_inputs.py                 ratePlacer inputs from true placements (optionally masked)
  tronko_inputs.py               ratePlacer inputs from tronko-assign (error profile, masking)
  collect_ages.py                summaries -> age_estimates_*.txt
  merge_and_msa.py               consensus of the reads + reference MSA (BEAST)
  fasta_merger.py                one tip per sample + reference MSA (BEAST, separate samples)
  update_sequences.py            write sequences into a BEAST XML template
plots/makePanelFigure.R        Fig. 1, S1, S2
```
