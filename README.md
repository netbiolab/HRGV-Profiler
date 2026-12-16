# HRGV-Profiler

Taxonomic profiling of preprocessed metagenomic reads using the **Human Reference Gut Virome (HRGV)** catalogs and Kraken2.

HRGV-Profiler runs classification, minimizer coverage filtering, Bracken abundance estimation, and abundance-table generation in one command. It supports single-end and paired-end FASTQ files, automatically detects gzip compression, and processes one or multiple samples from a tab-separated manifest.


```text
Preprocessed FASTQ → Kraken2 → Coverage filtering → Bracken → Abundance tables
                                                              ↓
                                             Length normalization → Relative abundance
```

**Development version: `0.1.0.dev0`.** Complete workflows are available for all
three DBs. Individual stage commands currently support help and previews only.

## Contents

- [Easy run](#easy-run)
- [Quick test with example reads](#quick-test-with-example-reads)
- [Installation](#installation)
  - [Option A: Conda environment](#option-a-conda-environment-recommended)
  - [Option B: GitHub source](#option-b-github-source)
  - [Update an installation](#update-an-installation)
- [Choose and prepare a database](#choose-and-prepare-a-database)
- [Prepare the sample manifest](#prepare-the-sample-manifest)
- [Run profiling](#run-profiling)
- [Options](#options)
- [Outputs](#outputs)
- [Normalization and taxonomic ranks](#normalization-and-taxonomic-ranks)
- [Troubleshooting](#troubleshooting)
- [Resources](#resources)

## Easy run

After [installation](#installation), activate your environment, prepare
`samples.tsv`, and [download and extract your database](#choose-and-prepare-a-database).
Then run the complete workflow with all analysis parameters at their defaults:

```bash
hrgv-profiler taxonomy --input samples.tsv --db repr_votus --db-path /absolute/path/to/repr_votus_db --out-dir results/repr_votus
```

Replace the database path with the extracted directory containing `hash.k2d`.
The same command processes one or multiple samples. The output directory must
be new or empty. **No feature metadata file or extra normalization options are
needed.**

This command uses:

| Setting | Default behavior |
|---|---|
| Kraken2 confidence | `0.2` |
| Minimizer coverage threshold | `0.1` (10%) |
| Bracken read length | Nearest available DB length to the mean of up to 10,000 prefix reads/read pairs per sample |
| Bracken minimum reads | `10` |
| Output rank | Species/vOTU |
| Normalization | Genome-length correction followed by relative abundance |
| Taxonomy and lengths | Automatically loaded from packaged HRGV v8 metadata |
| Parallelism | One worker per stage; one Kraken2 thread |

The main result is `results/repr_votus/04_tables/species_relative_abundance.tsv`.
Logs, intermediate reports and sample statistics are saved in the same output
directory.

To add genus or family tables, append **`--rank genus`** or **`--rank family`**.
To use 10 Kraken2 threads, append **`--cpus 10 --kraken2-threads 10`**.
For a concat database, change `--db` and `--db-path` to the matching DB; its
coverage level, Bracken level and normalization lengths are selected automatically.

## Quick test with example reads

The repository includes **three paired-end samples with 10,000 read pairs each**
(six compressed FASTQs, about 3 MB total). After installation and DB extraction,
run these commands from the repository directory:

```bash
python examples/prepare_samples.py
hrgv-profiler taxonomy --input examples/samples.tsv --db repr_votus --db-path /absolute/path/to/repr_votus_db --out-dir example_results
python examples/check_results.py example_results
```

Replace the database path with your extracted representative DB directory.
The script prepares absolute read paths automatically. The workflow uses default
analysis settings; the final check prints `PASS` on success. To use ten Kraken2
threads, append `--cpus 10 --kraken2-threads 10` to the profiling command.

This is an execution check, not a biological benchmark. Low-depth input may
retain few features; the full database still needs to be loaded. See the
[example guide](examples/README.md) for provenance, outputs and optional ranks.

## Installation

Choose **one** installation method. Both install the same development version;
the difference is how dependencies are managed.

| Method | Best for | Installed automatically | Prepare separately |
|---|---|---|---|
| **Conda environment** | A new, complete analysis environment | Python, NumPy, pandas, Kraken2, Bracken and HRGV-Profiler | Conda and Git |
| **GitHub source** | An existing Python/tool environment | HRGV-Profiler and its Python library dependencies | Python ≥3.10, Git, Kraken2 and Bracken |

Both methods include matching HRGV length and taxonomy metadata automatically.
The Kraken2 database is downloaded and extracted separately as described in the
[next section](#choose-and-prepare-a-database).

### Option A: Conda environment (recommended)

On Linux, clone the repository and create the environment **from the repository
directory**:

```bash
git clone https://github.com/netbiolab/HRGV-Profiler.git
cd HRGV-Profiler
conda env create -f environment.yml
conda activate hrgv-profiler
hrgv-profiler --version
hrgv-profiler taxonomy -h
```

`conda env create` installs all of the following in one environment:

| Component | Version constraint |
|---|---|
| Python | 3.10 |
| Kraken2 | 2.17.2 |
| Bracken | 3.1 |
| NumPy | ≥1.23, <3 |
| pandas | ≥1.5, <3 |
| HRGV-Profiler | Source version in the cloned repository |

The environment file installs the external tools through `conda-forge` and
`bioconda`, then installs the local profiler using its `pip: .` entry. No
additional `pip install` or manual `PATH` change is required. After activation,
`hrgv-profiler` works from any directory.

For subsequent sessions, simply activate the environment:

```bash
conda activate hrgv-profiler
```

This configuration targets Linux. The pinned tool packages are listed on
Bioconda: [Kraken2](https://anaconda.org/bioconda/kraken2/files?channel=main) and
[Bracken](https://anaconda.org/bioconda/bracken/files?page=1&version=3.1).
The pinned Bracken release is not available for macOS.

**Conda environment installation is currently supported; a published
`conda install hrgv-profiler` package is not yet available.** Use the
`environment.yml` command above.

### Option B: GitHub source

Use this method if you already have Python **3.10 or later**, Kraken2 **2.17.2**
and Bracken **3.1**, or manage these tools separately.

```bash
git clone https://github.com/netbiolab/HRGV-Profiler.git
cd HRGV-Profiler

python3 -m venv .venv
source .venv/bin/activate
python -m pip install .

hrgv-profiler --version
hrgv-profiler taxonomy -h
```

If you already have a suitable Python environment, activate it and skip the
virtual-environment creation steps. `pip install .` installs the profiler,
NumPy and pandas, but **does not install Kraken2 or Bracken**.

Confirm that the external tools are available:

```bash
command -v kraken2
command -v bracken
```

If they are outside `PATH`, add these options to your profiling command:

```bash
--kraken2-executable /absolute/path/to/kraken2 --bracken-executable /absolute/path/to/bracken
```

For subsequent sessions, activate the same environment. For the virtual
environment above:

```bash
source /absolute/path/to/HRGV-Profiler/.venv/bin/activate
```

You can also run `python hrgv_profiler.py taxonomy ...` directly from the
repository after installing its dependencies, but installing the command with
`pip install .` lets you work from any directory.

### Update an installation

Activate the environment used for installation, then run these commands **from
the repository directory**:

```bash
git pull
python -m pip install .
```

For a Conda installation, if `environment.yml` has changed, use this instead
after `git pull`:

```bash
conda env update -f environment.yml
```

Database paths are independent of the installation method. By default,
databases live outside the software environment and can be reused after an
update. The run configuration records executable paths and reported versions;
some tested tool releases report older internal version strings than their
release tags.

## Choose and prepare a database

| `--db` | Lowest classification level | Coverage filtering | Length used for normalization |
|---|---|---|---|
| `repr_votus` | vOTU | vOTU | Representative genome length |
| `concat_variants` | Variant | Variant | Median genome length of all members of the corresponding vOTU |
| `concat_votus` | vOTU | vOTU | Median genome length of all members of the corresponding vOTU |

In the output tables, **species means vOTU**. The two concat databases differ in their lowest classification level. Normalization uses member-genome median lengths, not concatenated sequence lengths.

### Download

Download only the database you intend to use:

```bash
hrgv-profiler download-db --db repr_votus
hrgv-profiler download-db --db concat_variants
hrgv-profiler download-db --db concat_votus
```

The default database root is `~/.local/share/hrgv-profiler/databases`. To use another location:

```bash
export HRGV_DB_DIR=/absolute/path/to/hrgv_databases
hrgv-profiler download-db --db repr_votus
```

`--db-dir` overrides `HRGV_DB_DIR`. Use `download-db --db repr_votus --list-url` to show the download URL and destination without downloading.

Downloads show progress, speed and estimated time remaining, and are checked against the file size and checksum supplied by Zenodo. Existing verified archives are reused. Interrupted downloads currently restart rather than resume.

### Extract and select the database directory

**Downloads are archives only; extraction is manual.** For example, using the default download location:

```bash
mkdir -p /absolute/path/to/extracted_db
tar -xzf "$HOME/.local/share/hrgv-profiler/databases/repr_votus/HRGV_vOTU_REPR_KRAKEN2_DB.tar.gz" -C /absolute/path/to/extracted_db
```

Set `--db-path` to the extracted directory that directly contains the following files, accounting for any enclosing directory in the archive:

```text
hash.k2d
opts.k2d
taxo.k2d
inspect.out
taxonomy/nodes.dmp
database<N>mers.kmer_distrib
```

`--db-path` overrides database-root lookup. Always also specify `--db` to select the correct filtering and normalization rules.

### Automatic taxonomy and genome lengths

**Users do not need to prepare or specify feature metadata.** Both GitHub source
and Conda installations include compact resources for all three HRGV databases.
Selecting `--db` automatically loads the appropriate taxonomy and genome lengths.

The resources use the authoritative `HRGV_ALL_GENOMES_META_v8.tsv`, including
**`HRGV_ICTV_RESOLVED_TAXONOMY`** for genus, family and resolved species annotations.
HRGV labels present in that column are retained where an ICTV name is unavailable.
vOTU and variant IDs remain stable; genus and family tables use the resolved labels.

- `repr_votus`: representative genome length.
- `concat_variants` and `concat_votus`: median genome length of all members of each vOTU.

The original metadata file is not needed on the user's machine. Package resources
include provenance and checksums. The annotations used for output features are
saved to `05_summary/feature_annotations.tsv`.

## Prepare the sample manifest

Create a **tab-separated** file containing a unique sample ID and absolute FASTQ paths. A header is optional.

Paired-end reads:

```tsv
sample_id	read1	read2
sample_A	/data/sample_A_R1.fastq.gz	/data/sample_A_R2.fastq.gz
sample_B	/data/sample_B_R1.fastq.gz	/data/sample_B_R2.fastq.gz
```

Single-end reads:

```tsv
sample_id	read1
sample_A	/data/sample_A.fastq.gz
sample_B	/data/sample_B.fastq
```

- Use actual tab characters, not spaces or literal `\t` text.
- Sample IDs must start with a letter or digit and contain only letters, digits, underscores, periods or hyphens.
- Paths must be absolute and point to existing files.
- Gzip is detected from file contents; paired files must use the same compression format.
- Blank lines and lines beginning with `#` are ignored.
- Supply already-preprocessed reads. Read trimming, quality control and host-read removal are not performed.

## Run profiling

### Example with explicit resource settings

The [Easy run](#easy-run) command uses all defaults. To request genus tables and
explicit resource settings, use the following example after activating either
installation environment:

```bash
hrgv-profiler taxonomy \
  --input samples.tsv \
  --db repr_votus \
  --db-path /absolute/path/to/repr_votus_db \
  --out-dir results/repr_votus \
  --cpus 10 --kraken2-threads 10 \
  --coverage-workers 3 --bracken-workers 3 --table-workers 3 \
  --rank genus
```

This runs the full workflow with Kraken2 confidence **0.2**, minimizer coverage threshold **0.1**, automatic Bracken read-length selection, length normalization and relative abundance. Species tables and genus tables are saved together.

The output directory must be **new or empty**. `--out-dir` is the result directory itself; no additional confidence-named folder is appended.

### One-line commands for each DB

Replace the example database paths with your own extracted database directories:

```bash
hrgv-profiler taxonomy --input samples.tsv --db repr_votus --db-path /data/db/repr_votus --out-dir results/repr_votus --cpus 10 --kraken2-threads 10 --coverage-workers 3 --bracken-workers 3 --table-workers 3 --rank genus
```

```bash
hrgv-profiler taxonomy --input samples.tsv --db concat_variants --db-path /data/db/concat_variants --out-dir results/concat_variants --cpus 10 --kraken2-threads 10 --coverage-workers 3 --bracken-workers 3 --table-workers 3 --rank genus
```

```bash
hrgv-profiler taxonomy --input samples.tsv --db concat_votus --db-path /data/db/concat_votus --out-dir results/concat_votus --cpus 10 --kraken2-threads 10 --coverage-workers 3 --bracken-workers 3 --table-workers 3 --rank genus
```

### Preview before running

Show settings without reading the input files:

```bash
hrgv-profiler taxonomy --db repr_votus --show-config
```

Validate a manifest and preview Bracken read-length selection without running the analysis tools:

```bash
hrgv-profiler taxonomy --input samples.tsv --db repr_votus --db-path /data/db/repr_votus --out-dir preview --dry-run
```

A dry run writes a log and configuration files. Use a **different output directory** for the actual analysis. A dry run is not a complete check of executable availability, packaged metadata or database integrity.

## Options

Run `hrgv-profiler taxonomy -h` for the full grouped help.

### Kraken2 and coverage

| Option | Default | Description |
|---|---|---|
| `--kraken2-confidence` | `0.2` | Kraken2 confidence threshold |
| `--kraken2-minimum-hit-groups` | `2` | Minimum hit groups |
| `--kraken2-memory-mapping` | Off | Enable Kraken2 memory mapping |
| `--coverage-threshold` | `0.1` | Minimum minimizer coverage |
| `--coverage-rank` | `auto` | Variant for `concat_variants`; vOTU for the other DBs |

Kraken2 always uses `--report-zero-counts` and `--report-minimizer-data`. Coverage is calculated from observed unique minimizers divided by the taxon's directly assigned minimizers in `inspect.out`. Taxa with fewer than five database minimizers do not pass coverage filtering.

### Bracken

| Option | Default | Description |
|---|---|---|
| `--bracken-sample-reads` | `10000` | Maximum prefix reads or read pairs used to estimate mean length |
| `--bracken-read-length` | Automatic | Override with an existing DB read-length distribution |
| `--bracken-threshold` | `10` | Minimum reads for Bracken estimation |
| `--bracken-level` | DB-dependent | `S1` for `concat_variants`; `S` for the other DBs |

By default, HRGV-Profiler reads the first **up to 10,000 reads or read pairs** from each sample. For paired reads, both mates contribute to the mean. It selects the nearest available `database<N>mers.kmer_distrib`; ties use the smaller length. Values outside the available range use the nearest endpoint with a warning.

This is a prefix sample, not a full-file or random-sample mean. To use a fixed length, add `--bracken-read-length 150`; the corresponding distribution must exist. Manual selection skips FASTQ length sampling. Incompatible coverage-rank or Bracken-level overrides are rejected.

### Resources and logging

| Option | Default | Description |
|---|---|---|
| `--cpus` | Detected CPU count | CPU budget for this run |
| `--kraken2-threads` | `1` | Threads per Kraken2 process |
| `--kraken2-workers` | `1` | Concurrent Kraken2 samples |
| `--coverage-workers` | `1` | Concurrent coverage-filtering samples |
| `--bracken-workers` | `1` | Concurrent Bracken samples |
| `--table-workers` | `1` | Workers reading Bracken tables |
| `--quiet` | Off | Hide the banner and informational console messages |
| `--verbose` | Off | Enable detailed console logging |
| `--no-color` | Off | Disable colored console output |

Worker counts are capped by sample count and CPU budget. Kraken2 concurrency also accounts for threads per process. Increasing workers can increase memory use; use one Kraken2 worker when memory is limited.

Interactive terminals show progress on a single updating line. Saved logs and redirected output contain plain-text messages and sparse progress checkpoints.

## Outputs

```text
results/repr_votus/
├── README.txt
├── hrgv-profiler.log
├── 01_kraken2/      # Per-sample Kraken2 reports
├── 02_coverage/     # Filtered reports and per-feature keep/remove decisions
├── 03_bracken/      # Per-sample abundance estimates and reports
├── 04_tables/      # Combined abundance tables
├── 05_summary/     # Sample statistics, read lengths, manifest and configuration
└── logs/           # Detailed tool logs and commands.jsonl
```

Start with these files:

| File | Contents |
|---|---|
| `04_tables/species_estimated_reads.tsv` | Bracken `new_est_reads`, aggregated to vOTUs when needed |
| `04_tables/species_length_normalized.tsv` | Length-normalized vOTU abundance |
| `04_tables/species_relative_abundance.tsv` | vOTU relative abundance, as fractions |
| `04_tables/genus_relative_abundance.tsv` | Genus relative abundance when `--rank genus` is requested |
| `04_tables/family_relative_abundance.tsv` | Family relative abundance when `--rank family` is requested |
| `05_summary/sample_statistics.tsv` | Total, classified and unclassified reads; retained features; Bracken totals |
| `05_summary/bracken_read_lengths.tsv` | Sampled mean lengths and selected Bracken distributions |
| `05_summary/run_config.json` | Settings, worker counts, tool paths, versions and metadata source |
| `05_summary/feature_annotations.tsv` | Genome lengths and resolved taxonomy for output features |
| `05_summary/table_validation.json` | Table dimensions and relative-abundance column sums |

Tables have **features as rows and samples as columns**. `concat_variants` additionally writes variant tables. `--rank family` writes family tables instead of genus tables. Length-normalized files are omitted when length normalization is disabled.

For paired-end input, classification counts are **read pairs**, not individual mates. Classified/unclassified statistics describe Kraken2 output **before coverage filtering**. Individual per-read Kraken2 assignments are not saved.

## Normalization and taxonomic ranks

The default calculation is:

```text
Length-normalized abundance = Bracken estimated reads / genome length in bp × 1,000,000
Relative abundance          = normalized abundance / sum within the sample
```

Length correction is applied at the lowest estimated rank before aggregation. For `concat_variants`, variants are corrected using their parent vOTU's median member-genome length, then summed to vOTUs and the requested higher rank.

| `--rank` | Availability | Tables |
|---|---|---|
| `species` (default) | All DBs | vOTU tables; variant tables also retained for `concat_variants` |
| `genus` | All DBs | Adds genus tables |
| `family` | All DBs | Adds family tables |
| `variant` | `concat_variants` only | Variant and vOTU tables |

Use `--no-length-normalization` to calculate relative abundance directly from estimated reads. Relative-abundance columns sum to **1**, not 100. Samples with zero estimated abundance retain zero-valued relative abundances and emit a warning. Log and CLR transformations are not included.

## Troubleshooting

| Message or situation | Action |
|---|---|
| `hrgv-profiler` not found | Activate the Conda or Python environment used for installation. For source installation, confirm that `python -m pip install .` completed. |
| Kraken2 or Bracken not found | The Conda method installs both. For GitHub source installation, install them separately and update `PATH` or provide explicit executable paths. |
| `conda install hrgv-profiler` cannot find a package | Use `conda env create -f environment.yml` from the cloned repository; direct channel installation is not yet available. |
| Conda environment already exists | Activate the existing environment, or update it with `conda env update -f environment.yml`. |
| Missing DB file | Point `--db-path` to the directory containing `hash.k2d`, not its parent or the archive. |
| Packaged metadata is missing | Reinstall HRGV-Profiler; ensure that the `hrgv_data/` directory is included in the source checkout. |
| Missing Bracken distribution | Check the extracted `database<N>mers.kmer_distrib` files or choose an available manual length. |
| Output directory is not empty | Choose a new directory. Existing results are not overwritten or resumed. |
| Tool execution failed | Read `hrgv-profiler.log` and the corresponding file in `logs/`. |
| Individual stage does not execute | Use the complete `taxonomy` workflow; stage execution is not yet implemented. |

Local end-to-end tests covered three paired-end samples with each database,
including species/vOTU, genus and family outputs, and variant outputs for
`concat_variants`. Checks included read-count accounting, length normalization,
aggregation against the v8 taxonomy, and relative-abundance sums. A fresh Conda
installation was also tested from outside the source directory. These checks
cover the tested inputs and default analysis settings, not every possible input
or parameter combination. Portable example reads and a result checker are
provided under `examples/`; local development datasets are not distributed.

## Resources

- [HRGV resources on Zenodo](https://doi.org/10.5281/zenodo.24434073): viral genomes, proteins, metadata and Kraken2 databases.
- [HRGV analysis repository](https://github.com/netbiolab/HRGV): analysis code and associated research resources.
- [HRGV-Profiler](https://github.com/netbiolab/HRGV-Profiler): profiler source code.

## License

This project is licensed under the [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/deed.en).

[![CC BY 4.0][cc-by-shield]][cc-by]

[cc-by]: http://creativecommons.org/licenses/by/4.0/
[cc-by-shield]: https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg
