# Three-sample smoke test

These paired-end FASTQs contain the first 10,000 read pairs from each of three
preprocessed Douglas_2017 samples: ERR2045159, ERR2045158 and ERR2045157.
They exercise the complete workflow; they are not intended for biological
interpretation or reproducing full-sample abundances. No trimming or host-read
removal is performed by HRGV-Profiler.

Source accessions: [ERR2045159](https://www.ebi.ac.uk/ena/browser/view/ERR2045159),
[ERR2045158](https://www.ebi.ac.uk/ena/browser/view/ERR2045158),
[ERR2045157](https://www.ebi.ac.uk/ena/browser/view/ERR2045157).
The files are subsets of locally preprocessed reads, not unmodified archive
FASTQs. File checksums and pair counts are recorded in `reads_manifest.json`.

## Run

From the cloned repository, with the HRGV-Profiler environment activated and
the representative database extracted:

```bash
python examples/prepare_samples.py
hrgv-profiler taxonomy --input examples/samples.tsv --db repr_votus --db-path /absolute/path/to/repr_votus_db --out-dir example_results
python examples/check_results.py example_results
```

Replace the database path with the directory containing `hash.k2d`.
The preparation script automatically writes absolute paths for your checkout;
regenerate `samples.tsv` if you move it. All analysis settings use their defaults.
Use a new output directory when repeating the test.

Optional: append `--cpus 10 --kraken2-threads 10` to use ten Kraken2 threads,
and `--rank genus` or `--rank family` to also produce the corresponding tables.
The small read set reduces classification work, but the full Kraken2 database
must still be loaded. Database memory requirements do not shrink with input size.

## Check

The checker verifies three samples, 10,000 classified plus unclassified read
pairs per sample, non-negative finite abundance tables and relative-abundance
sums of one (or zero when no abundance is estimated). It also requires the
saved configuration, logs and annotations. A successful check prints `PASS`.

Main results:

- `04_tables/species_relative_abundance.tsv`: vOTU relative abundances.
- `05_summary/sample_statistics.tsv`: classification and filtering statistics.
- `05_summary/bracken_read_lengths.tsv`: sampled lengths and selected DB lengths.
- `hrgv-profiler.log` and `logs/`: workflow and external-tool logs.

Low-depth samples can retain few or no features after coverage filtering.
Exact feature abundances are not a portable pass/fail criterion across database
versions. The example reads are provided for testing, not as a reference profile.
