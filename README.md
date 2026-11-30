# Gene annotation source drives artefacts in comparative genomics

This repository contains the code used to generate the results presented in the
manuscript **"Gene annotation source drives artefacts in comparative genomics"**.

It is the analysis code for a comparative genomics study of **Hymenoptera** that tests how the
*source* of gene annotations (e.g. NCBI RefSeq / GenBank gene models vs. a uniform
BRAKER3 re-annotation) affects downstream results: orthogroup inference, gene-family
expansion/contraction, GO enrichment and positive-selection detection.

The pipeline downloads all available hymenopteran assemblies, runs QC and
contamination screening, annotates transposable elements, re-annotates every genome
with a consistent method, then runs the same comparative analyses on each annotation
set so that annotation-driven artefacts can be measured.

> The scripts were written for an HPC cluster (SLURM or SGE) and assume a specific
> home-directory layout (see [Setup](#setup)). They are shared for transparency and
> reproducibility rather than as a turnkey package.

---

## Repository layout

```
server/
├── config_files/          # Tool configs (module list, OrthoMCL, TSEBRA, SortMeRNA, RNA mapping)
├── envs/modules/          # One activation script per tool/version (conda envs or Singularity)
└── scripts/
    ├── launcher.sh                 # Submit a single job (SLURM/SGE)
    ├── parallel_launcher.sh        # Submit one job per genome from the genome table
    ├── ____scheduler_*.sh          # Scheduler back-ends used by the launchers
    ├── ____parallel_scheduler_*.sh
    ├── int_session.sh              # Interactive session helper (SGE)
    ├── bin/                        # Shared helpers (module loader, seq utilities, stats)
    ├── 00_Download/
    ├── 01_Quality_control/
    ├── 02_TE_annotation/
    ├── 03_Genome_annotation/
    ├── 04_GO_attribution/
    ├── 05_Protein_clustering/
    ├── 06_Expansion_analyses/
    └── 07_selection_detection/
```

Within each step folder, scripts are run in numerical order (`1_…`, `2_…`).
Files prefixed with `_` are helpers (mostly R / Python) called by the numbered
scripts, or alternative variants, and are not meant to be launched directly.

---

## Pipeline overview

| Step | Folder | What it does | Main tools |
|---|---|---|---|
| 0 | `00_Download` | Builds the Hymenoptera taxonomy table and genome list, downloads assemblies and their GFFs (RefSeq/GenBank) | NCBI Datasets, TaxonKit, R |
| 1 | `01_Quality_control` | Assembly & annotation QC, contamination screening, duplicate-assembly detection, QC summary, single-copy-ortholog alignments and species tree | QUAST, BUSCO, AGAT, FCS, minimap2, MAFFT, trimAl, IQ-TREE, ASTRAL |
| 2 | `02_TE_annotation` | De novo TE libraries, TE summaries, soft-masking, removal of TE-derived proteins, completeness checks | HiTE, RepeatModeler, EarlGrey, BEDTools, BUSCO |
| 3 | `03_Genome_annotation` | Protein database preparation, BRAKER3 re-annotation, tandem-duplicate / exon refinement, functional annotation, annotation QC | CD-HIT, BRAKER3 (+ TSEBRA), BITACORA, HAPpy-ABCENTH, InterProScan, BLAST+ |
| 4 | `04_GO_attribution` | GO term assignment and summaries | eggNOG-mapper, R |
| 5 | `05_Protein_clustering` | Orthogroup inference, GO per orthogroup, mono-exonic / overlapping gene summaries | OrthoFinder, OrthoMCL, BLAST+, R |
| 6 | `06_Expansion_analyses` | Gene-family expansion/contraction on the ultrametric species tree, per-clade runs, parsing and figures | CAFE5, R, Python |
| 7 | `07_selection_detection` | CDS extraction, codon alignments, gene-tree reconciliation, branch-site tests with FDR, enrichment tests | AGAT, MAFFT/PRANK, GUIDANCE, PAL2NAL, PAML (codeml), Godon, GeneRax, IQ-TREE |

### Re-annotation modes

`03_Genome_annotation/2_Genome_annotation.sh` dispatches to one of four BRAKER3
strategies through the `METHOD` variable:

| `METHOD`                        | Evidence           | Protein database                       |
| ------------------------------- | ------------------ | -------------------------------------- |
| `prot_order`                    | proteins only      | order-level (Hymenoptera)              |
| `prot_minus_order`              | proteins only      | class-level, excluding the focal order |
| `rnaprot_order`                 | RNA-seq + proteins | order-level                            |
| `rnaprot_minus_order` (default) | RNA-seq + proteins | class-level, excluding the focal order |

RNA-seq retrieval and processing (ENA/SRA download, Trimmomatic, SortMeRNA,
HISAT2) are handled by the `_download_*.sh` helpers and
`bin/RNA_filtering_mapping.sh`, configured via `config_files/RNA_filtering_mapping.cfg`.

---

## Setup

### Expected directory layout

Scripts resolve paths relative to `$HOME`:

```
$HOME/
├── scripts/        ← contents of server/scripts
├── config_files/   ← contents of server/config_files
├── envs/modules/   ← contents of server/envs/modules
├── log/            ← created automatically (job logs + job_table.tbl)
└── DATA/           ← working data; each step writes to $HOME/DATA/<STEP>
    ├── envs/conda/       ← conda environments referenced by the module scripts
    ├── envs/containers/  ← Singularity images (e.g. BRAKER3, FCS)
    ├── databases/        ← BUSCO lineages, protein DBs, rRNA DB, eggNOG, …
    └── tmp/
```

### Software environments

Each tool is activated through a small script in `envs/modules/`
(e.g. `agat_1.4.0.sh`), which activates a conda environment under
`$HOME/DATA/envs/conda/` or wraps a Singularity container.
`config_files/module_list.cfg` maps a short name to its activation script, and
the pipeline scripts load tools with:

```bash
. $HOME/scripts/bin/MODULES_LOAD.sh BUSCO          # replace current env
. $HOME/scripts/bin/MODULES_LOAD.sh BUSCO stack    # stack on top of current env
```

**Update `module_list.cfg`** with paths for your system before running anything —
it currently contains absolute paths from the original cluster.

### Configuration to review

- `config_files/module_list.cfg` – tool → activation-script mapping
- `config_files/orthomcl.config.template` – OrthoMCL MySQL connection (host, port, user, password)
- `config_files/RNA_filtering_mapping.cfg` – RNA-seq directories and trimming / filtering / mapping options
- `config_files/tsebra.cfg`, `config_files/sortmerna.cfg` – TSEBRA and SortMeRNA parameters
- `config_files/codeml.cnt` – PAML codeml control template used in step 7
- The `Options` block at the top of each step script (taxon, assembly level, method, etc.)
- `____scheduler_SLURM.sh` / `____parallel_scheduler_SLURM.sh` – default partition
  (`hive1d`) and the excluded node list are cluster-specific

---

## Running

All steps are submitted through the launchers.

**Single job** (steps that process all genomes at once, e.g. the download, summaries,
clustering, CAFE):

```bash
$HOME/scripts/launcher.sh -l SLURM \
  -s $HOME/scripts/00_Download/1_Download_genome.sh \
  -n download -t 4 -m 20G -p <partition>
```

**One job per genome** (QC, TE annotation, genome annotation, GO attribution…), driven
by the genome table produced in step 0 (`$HOME/DATA/00_DATA/genomelist.tsv`):

```bash
$HOME/scripts/parallel_launcher.sh -l SLURM \
  -s $HOME/scripts/02_TE_annotation/1-1_TE_annotation_HiTE.sh \
  -g $HOME/DATA/00_DATA/genomelist.tsv \
  -n hite -t 16 -m 64G -p <partition>
```

| Option | Meaning | Default |
|---|---|---|
| `-l` | Scheduler: `SLURM` or `SGE` | `SLURM` |
| `-s` | Script to run | required |
| `-g` | Genome table (parallel launcher only) | – |
| `-n` | Job name | script name |
| `-t` | CPUs | 1 |
| `-m` | Memory | 10G |
| `-p` | Partition | `hive1d` |
| `-h` | Help | |

Logs are written to `$HOME/log/`, and every submitted job is recorded in
`$HOME/log/job_table.tbl` (job name, ID, species, genome, resources, node).

---

## Notes and known gaps

- Each step writes to `$HOME/DATA/<STEP>`, and some of these output folders are
  named differently from the script folders:

  | Script folder | Output folder (`$HOME/DATA/…`) |
  |---|---|
  | `00_Download` | `00_DATA` |
  | `01_Quality_control` | `01_QC` |
  | `02_TE_annotation` | `02_TE_annotation` |
  | `03_Genome_annotation` | `03_Annotation` |
  | `04_GO_attribution` | `04_GO_annotation` |
  | `05_Protein_clustering` | `05_Protein_clustering` |
  | `06_Expansion_analyses` | `06_expansions` |
  | `07_selection_detection` | `07_selection_detection` |

- `module_list.cfg` and `RNA_filtering_mapping.cfg` contain absolute paths from the
  original cluster (`/lustre1/home/…`); adapt them before running.
- `00_Download` can also import manually supplied genomes/GFFs via
  `DATA/00_DATA/datasets_RDS_download/genomelist.RDS.csv`
  (`species,/path/to/fna,/path/to/gff`).


