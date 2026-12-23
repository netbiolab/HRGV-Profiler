# HRGV-Profiler

**Profile the human gut virome and assign viral enterotypes from metagenomic reads.**

HRGV-Profiler combines Kraken2 classification, minimizer coverage filtering,
Bracken abundance estimation and taxonomic aggregation in one workflow. A
separate `enterotype` command assigns **Toyama-vET** or **Alis-vET** from the
resulting relative-abundance tables using the trained HRGV reference model.

```text
1. download-db    Download an HRGV database archive → extract it
2. taxonomy       Preprocessed FASTQ → classification → filtering → abundance tables
3. enterotype     Relative abundance → Toyama-vET / Alis-vET + prediction probabilities
```

**Development release:** `0.1.0.dev0` · **Platform:** Linux · **Python:** ≥3.10

[Installation](#installation) · [Quick start](#quick-start) · [Databases](#databases) ·
[Input files](#input-files) · [Enterotyping](#enterotyping) · [Outputs](#outputs) ·
[Options](#options) · [Examples](#examples) · [Troubleshooting](#troubleshooting) ·
[Project structure](#project-structure)

## Installation

### Conda: complete environment

This installs Python, NumPy, pandas, **XGBoost 3.2.0**, **Kraken2 2.17.2**,
**Bracken 3.1** and HRGV-Profiler. Taxonomy, genome lengths and the enterotype
model are included; Kraken2 databases are downloaded separately.

```bash
git clone https://github.com/netbiolab/HRGV-Profiler.git
cd HRGV-Profiler
conda env create -f environment.yml
conda activate hrgv-profiler
hrgv-profiler --help
```

For later sessions, activate the environment with `conda activate hrgv-profiler`.
There is no standalone `conda install hrgv-profiler` package at present.

### pip: existing tool environment

Use this option when Kraken2 and Bracken are already installed and available on
`PATH`. The installation includes the Python dependencies for enterotyping.

```bash
git clone https://github.com/netbiolab/HRGV-Profiler.git
cd HRGV-Profiler
python3 -m venv .venv
source .venv/bin/activate
python -m pip install '.[enterotype]'
hrgv-profiler --help
```

If you already have a suitable Python environment, activate it and skip the
virtual-environment steps. `pip` does not install Kraken2 or Bracken.
For taxonomy-only use, `python -m pip install .` omits the optional XGBoost dependency.

### Update an installation

Run from the repository directory with your environment activated:

```bash
git pull
conda env update -n hrgv-profiler -f environment.yml
```

For a pip installation, use `python -m pip install '.[enterotype]'` after `git pull`.
Databases are stored separately and do not need to be downloaded again.

## Quick start

After installation, follow these three steps. Replace `/data/hrgv_db` with your
chosen location and prepare `samples.tsv` as described under [Input files](#input-files).

### 1. Download and extract

```bash
hrgv-profiler download-db --db repr_votus
mkdir -p /data/hrgv_db
tar -xzf "$HOME/.local/share/hrgv-profiler/databases/repr_votus/HRGV_vOTU_REPR_KRAKEN2_DB.tar.gz" -C /data/hrgv_db
```

The archive may contain an enclosing directory. In the next command,
`--db-path` must point to the extracted directory **containing `hash.k2d`**.

### 2. Profile reads

```bash
hrgv-profiler taxonomy --input samples.tsv --db repr_votus --db-path /data/hrgv_db/EXTRACTED_DB_DIRECTORY --out-dir results/taxonomy --cpus 10 --kraken2-threads 10 --rank genus
```

This produces both species/vOTU and genus tables, using confidence **0.2**,
coverage **10%**, automatic Bracken read-length selection and genome-length
normalization. The output directory must be new or empty.

### 3. Assign viral enterotypes

```bash
hrgv-profiler enterotype --input results/taxonomy/04_tables/genus_relative_abundance.tsv --input-rank genus --out-dir results/enterotype
```

Open **`results/enterotype/enterotypes.tsv`** for sample-level assignments and
probabilities. Enterotyping runs locally; no data are sent to an external service.

## Databases

| `--db` | Lowest estimated rank | Coverage filtering | Normalization length |
|---|---|---|---|
| `repr_votus` | Species/vOTU | vOTU | Representative genome length |
| `concat_variants` | Variant | Variant | Median member-genome length of the parent vOTU |
| `concat_votus` | Species/vOTU | vOTU | Median member-genome length of the vOTU |

**Species means vOTU** throughout the outputs. Concat database normalization
uses member-genome lengths, not concatenated sequence lengths. HRGV-Profiler
loads the matching taxonomy and genome lengths automatically.

Choose one database to download:

```bash
hrgv-profiler download-db --db repr_votus
hrgv-profiler download-db --db concat_variants
hrgv-profiler download-db --db concat_votus
```

Downloads are checked against Zenodo's file size and checksum. Verified existing
archives are reused; interrupted downloads currently restart. Extraction is manual.

| Location option | Behavior |
|---|---|
| Default root | `~/.local/share/hrgv-profiler/databases` |
| `HRGV_DB_DIR` | Environment variable overriding the default root |
| `--db-dir` | Overrides the environment variable |
| `--db-path` | Exact extracted database directory for profiling; overrides root lookup |

Always supply `--db` when profiling, even with `--db-path`. The extracted directory
must contain `hash.k2d`, `opts.k2d`, `taxo.k2d`, `inspect.out`,
`taxonomy/nodes.dmp` and at least one nonempty `database<N>mers.kmer_distrib`.
Use `hrgv-profiler download-db --db repr_votus --list-url` to preview a download.

## Input files

### Taxonomy: a sample manifest

Supply a tab-separated file containing sample IDs and **absolute paths** to
preprocessed FASTQ files. Headers are optional.

Paired-end:

```tsv
sample_id	read1	read2
sample_A	/data/sample_A_R1.fastq.gz	/data/sample_A_R2.fastq.gz
sample_B	/data/sample_B_R1.fastq.gz	/data/sample_B_R2.fastq.gz
```

Single-end:

```tsv
sample_id	read1
sample_A	/data/sample_A.fastq.gz
sample_B	/data/sample_B.fastq
```

Use actual tabs. Sample IDs must be unique, begin with a letter or digit, and
contain only letters, digits, `_`, `.` or `-`. Blank lines and `#` comments are
ignored. Gzip compression is detected automatically; paired files must use the
same compression format. Read trimming and host-read removal are upstream steps.

### Enterotype: a relative-abundance table

Supply a TSV or `.tsv.gz` with **features as rows and samples as columns**. The
first column contains HRGV-Profiler feature IDs. This is the format produced by
`taxonomy`; do not supply the FASTQ sample manifest here.

Use **genome-length-corrected relative abundance**, not estimated read counts,
length-normalized counts, or log/CLR-transformed values. Default units are
fractions (0–1); add `--abundance-unit percent` for percentages (0–100).

## Enterotyping

### Choose the input rank

`--input-rank` is required. Rank is never guessed from the filename.

| Input rank | Expected IDs | Processing |
|---|---|---|
| `genus` | HRGV-Profiler `g__...` names | Align to the fixed model feature order |
| `species` | `s__HRGV_vOTU...` | Sum relative abundance using HRGV-Profiler genus taxonomy |
| `variant` | `var__HRGV_GENOME...` | Sum relative abundance using HRGV-Profiler genus taxonomy |
| Family | Not supported | Family totals cannot reconstruct genus composition |

The default species output can be used directly, without rerunning taxonomy:

```bash
hrgv-profiler enterotype --input results/taxonomy/04_tables/species_relative_abundance.tsv --input-rank species --out-dir results/enterotype
```

For variant output, use `--input-rank variant`. Add `--threads 4` to use four CPU
threads. Input IDs must match HRGV-Profiler taxonomy; unknown IDs, duplicate
features or sample names, missing values and negative/nonfinite abundances are rejected.

### Model and preprocessing

The included classifier was trained on **3,169 healthy adult reference samples
from 22 cohorts** and uses **1,780 genus features**. It applies the fixed reference
model to new samples; it does not cluster each new dataset or retrain the model.

- Absent model genera are filled with zero; feature order is fixed.
- Species and variant abundances are summed to genus after upstream length correction.
- Original relative abundances are preserved. No pseudocount, log/CLR transform,
  standardization or renormalization is applied after feature selection.
- Use a full relative-abundance profile when possible. Subsets are accepted only
  on their original full-profile scale; do not reclose them to sum to one.
- Samples with zero abundance across all model genera are **`Unassigned`**, with
  probabilities written as `NA`. No additional confidence cutoff is applied.

Predicted classes are mapped to the final names **VET1 / Toyama-vET** and
**VET2 / Alis-vET**. These assignments use the adult reference model. The table's
probabilities are classifier outputs, not an enterotype dysbiosis score.

Do not use tables generated with `--no-length-normalization`. A standalone table
cannot establish its upstream processing; matching feature IDs alone does not
establish equivalent abundance estimates across profiling workflows.

## Outputs

### Taxonomy output

```text
results/taxonomy/
├── 01_kraken2/       Kraken2 reports
├── 02_coverage/      Filtered reports and feature filtering decisions
├── 03_bracken/       Per-sample abundance estimates
├── 04_tables/        Combined abundance tables
├── 05_summary/       Sample statistics, settings, annotations and validation
├── logs/             Tool logs and executed commands
├── hrgv-profiler.log
└── README.txt
```

| Main result | Contents |
|---|---|
| `04_tables/species_relative_abundance.tsv` | Species/vOTU fractions; always produced |
| `04_tables/genus_relative_abundance.tsv` | Genus fractions with `--rank genus` |
| `04_tables/family_relative_abundance.tsv` | Family fractions with `--rank family` |
| `04_tables/variant_relative_abundance.tsv` | Variant fractions for `concat_variants` |
| `05_summary/sample_statistics.tsv` | Read counts, classification and retained features |
| `05_summary/bracken_read_lengths.tsv` | Estimated read lengths and selected distributions |
| `05_summary/run_config.json` | Settings, effective workers, tools and versions |
| `05_summary/feature_annotations.tsv` | Taxonomy and normalization lengths |
| `05_summary/table_validation.json` | Table dimensions and relative-abundance sums |

The same ranks also have `*_estimated_reads.tsv` and `*_length_normalized.tsv`
tables, with the latter omitted when length normalization is disabled. Selecting
`--rank family` adds family tables instead of genus tables. For paired-end input,
classification statistics count **read pairs** and describe Kraken2 output before
coverage filtering. Per-read assignments are not saved.

### Enterotype output

| File | Contents |
|---|---|
| `enterotypes.tsv` | Sample assignments and probabilities |
| `model_feature_coverage.tsv` | Ordered model genera and their presence in the input table |
| `run_config.json` | Model identity, checksums, label mapping, settings and sample counts |

`enterotypes.tsv` contains:

| Column | Meaning |
|---|---|
| `sample` | Input sample ID |
| `enterotype` | `VET1`, `VET2` or `Unassigned` |
| `enterotype_name` | `Toyama-vET`, `Alis-vET` or `Unassigned` |
| `prob_Toyama_vET`, `prob_Alis_vET` | Class probabilities |
| `predicted_probability` | Probability of the assigned class |
| `model_feature_abundance` | Summed relative abundance of the model genera |
| `detected_model_genera` | Number of model genera with positive abundance |
| `input_genus_abundance` | Total input abundance after any genus aggregation |

## Options

### Taxonomy defaults

| Option | Default | Purpose |
|---|---|---|
| `--kraken2-confidence` | `0.2` | Classification confidence |
| `--kraken2-minimum-hit-groups` | `2` | Minimum hit groups |
| `--coverage-threshold` | `0.1` | Minimum minimizer coverage |
| `--bracken-read-length` | Automatic | Nearest available database read length |
| `--bracken-sample-reads` | `10000` | Maximum prefix reads/read pairs sampled |
| `--bracken-threshold` | `10` | Minimum reads for Bracken |
| `--rank` | `species` | Output rank: species, genus, family or variant |
| `--kraken2-threads` | `1` | Threads per Kraken2 process |
| `--kraken2-workers` | `1` | Concurrent Kraken2 samples |
| `--coverage-workers`, `--bracken-workers`, `--table-workers` | `1` | Per-stage sample concurrency |
| `--cpus` | Detected CPU count | Total CPU budget |
| `--kraken2-memory-mapping` | Off | Enable database memory mapping |

Bracken read length is estimated from the first up to 10,000 reads or read pairs;
both mates contribute. The nearest available database length is selected, with
ties favoring the smaller length. Use `--bracken-read-length 150` to override;
a matching nonempty database distribution must exist.

Coverage uses observed unique minimizers divided by the taxon's directly assigned
minimizers in `inspect.out`. Taxa with fewer than five database minimizers fail
filtering. `--coverage-rank auto` selects variant filtering for `concat_variants`
and vOTU filtering otherwise; Bracken uses `S1` or `S` accordingly.

Length normalization divides estimated reads by genome length and multiplies by
1,000,000; relative abundance then divides by the sample total. Correction precedes
rank aggregation. Relative-abundance columns sum to one, or remain zero when no
abundance is estimated. More workers can increase memory use; thread and worker
counts are capped by the CPU budget.

### Help and previews

```bash
hrgv-profiler download-db --help
hrgv-profiler taxonomy --help
hrgv-profiler enterotype --help
hrgv-profiler taxonomy --db repr_votus --show-config
```

`taxonomy --dry-run` validates the input manifest and previews settings and read
lengths without running the profiling tools. It writes configuration/log files,
so use a separate output directory for the real run. Individual taxonomy stage
commands currently support previews only; use `taxonomy` for complete execution.

All commands support `--quiet`, `--verbose` and `--no-color`. Interactive progress
uses an updating line; saved logs contain plain-text checkpoints.

## Examples

Three paired-end samples with **10,000 read pairs each** are included. From the
repository directory, after installing and extracting the representative database:

```bash
python examples/prepare_samples.py
hrgv-profiler taxonomy --input examples/samples.tsv --db repr_votus --db-path /data/hrgv_db/EXTRACTED_DB_DIRECTORY --out-dir example_results --rank genus
python examples/check_results.py example_results
hrgv-profiler enterotype --input example_results/04_tables/genus_relative_abundance.tsv --input-rank genus --out-dir example_enterotypes
```

These low-depth examples check execution, not biological performance. The full
database is still loaded, and sparse profiles may yield `Unassigned` enterotypes.
See [examples/README.md](examples/README.md) for read provenance.

## Troubleshooting

| Problem | What to check |
|---|---|
| `hrgv-profiler` not found | Activate the environment and reinstall from the repository directory. |
| Missing XGBoost | Update the Conda environment or run `python -m pip install '.[enterotype]'`. |
| Kraken2 or Bracken not found | Check `PATH`, or supply `--kraken2-executable` / `--bracken-executable`. |
| Missing database file | Point `--db-path` to the directory containing `hash.k2d`. |
| Missing Bracken distribution | Check `database<N>mers.kmer_distrib`, or select an available read length. |
| Unknown enterotype input IDs | Check `--input-rank` and preserve HRGV-Profiler feature prefixes. |
| Abundance sums exceed one | Use relative abundance, or specify `--abundance-unit percent` for percentages. |
| Enterotype is `Unassigned` | All model genera have zero abundance; inspect feature coverage and input depth. |
| Output directory is not empty | Choose a new directory; existing results are not overwritten or resumed. |
| Tool execution fails | Inspect `hrgv-profiler.log` and the detailed `logs/` files. |

## Project structure

```text
hrgv_profiler/             Runtime Python package
├── __init__.py
├── __main__.py            python -m hrgv_profiler
├── cli.py                 Command-line interface
├── taxonomy.py            Taxonomic profiling workflow
├── enterotype.py          Frozen-model enterotype inference
└── utils/
    ├── bracken_lengths.py Read-length estimation and DB-length selection
    ├── coverage_filtering.py
    └── progress_display.py
hrgv_data/                 Taxonomy, genome lengths and enterotype model resources
scripts/                   Maintainer tools for building metadata resources
examples/                  Small FASTQ examples and result checks
tests_unit/                Automated tests
```

`utils/` contains helpers used during normal execution. `scripts/` contains
maintenance tools; users do not need to run them for profiling or enterotyping.
Installed commands and `python -m hrgv_profiler` work outside the repository.

Run automated tests from the repository directory:

```bash
python -m unittest discover -s tests_unit -p 'test_*.py'
```

## Resources and license

- [HRGV resources on Zenodo](https://doi.org/10.5281/zenodo.24434073)
- [HRGV analysis repository](https://github.com/netbiolab/HRGV)
- [HRGV-Profiler source](https://github.com/netbiolab/HRGV-Profiler)

Licensed under [Creative Commons Attribution 4.0 International](LICENSE).
