#!/usr/bin/env python3
"""Command-line interface for downloads, taxonomic profiling and enterotyping."""
import argparse
import csv
import hashlib
import json
import logging
import os
from pathlib import Path
import sys
import time
import urllib.request
from .utils.bracken_lengths import available_lengths, choose_length
from .utils.progress_display import ProgressDisplay, HideLiveCheckpoints

VERSION = '0.1.0.dev0'
RECORD = '24434073'
DATABASES = {
    'repr_votus': 'HRGV_vOTU_REPR_KRAKEN2_DB.tar.gz',
    'concat_variants': 'HRGV_CONCAT_VARIANT_KRAKEN2_DB.tar.gz',
    'concat_votus': 'HRGV_CONCAT_vOTUs_KRAKEN2_DB.tar.gz',
}
DB_DEFAULTS = {
    'repr_votus': {'coverage_rank': 'votu', 'genome_length_basis': 'votu_representative_genome_length'},
    'concat_variants': {'coverage_rank': 'variant', 'genome_length_basis': 'votu_member_genome_median_length'},
    'concat_votus': {'coverage_rank': 'votu', 'genome_length_basis': 'votu_member_genome_median_length'},
}
STAGES = ('kraken2', 'coverage', 'bracken', 'table', 'normalize')
LOGO = r'''
 HH    HH  RRRRRRR    GGGGGG   VV      VV
 HH    HH  RR    RR  GG    GG  VV      VV
 HH    HH  RR    RR  GG         VV    VV
 HHHHHHHH  RRRRRRR   GG  GGGG   VV    VV
 HH    HH  RR  RR    GG    GG    VV  VV
 HH    HH  RR   RR   GG    GG    VV  VV
 HH    HH  RR    RR   GGGGGG      VVVV

              H R G V - P r o f i l e r
           Human Reference Gut Virome
'''


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError('must be a positive integer')
    return n


def fraction(value):
    n = float(value)
    if not 0 <= n <= 1:
        raise argparse.ArgumentTypeError('must be between 0 and 1')
    return n


def db_root(value=None):
    return Path(value or os.environ.get('HRGV_DB_DIR') or
                '~/.local/share/hrgv-profiler/databases').expanduser().resolve()


def resolve_database(args):
    if args.db_path:
        return Path(args.db_path).expanduser().resolve()
    if not args.db:
        raise ValueError('Select --db or provide --db-path to resolve Bracken lengths')
    root = db_root(args.db_dir)
    local_names = {'repr_votus': '1.HRGV_vOTU_REPR',
                   'concat_variants': '2.HRGV_CONCAT_VAR',
                   'concat_votus': '3.HRGV_COCNAT_vOTU'}
    candidates = [root / args.db, root / local_names[args.db]]
    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    raise ValueError('Extracted DB not found; use --db-path or --db-dir: '+str(candidates[0]))


def plan_bracken_lengths(args, samples, logger):
    directory = resolve_database(args)
    lengths = available_lengths(directory)
    reads_by_id = {s['sample']: s['paths'] for s in samples} if args.stage == 'all' else {}
    reads_manifest = getattr(args, 'bracken_reads_manifest', None)
    if args.bracken_read_length is None and args.stage == 'bracken':
        if not reads_manifest:
            raise ValueError('Auto Bracken length selection requires --bracken-reads-manifest for this stage')
        reads_by_id = {s['sample']: s['paths'] for s in manifest(reads_manifest, True)}
    rows = []
    for sample in samples:
        name = sample['sample']
        if args.bracken_read_length is None and name not in reads_by_id:
            raise ValueError('FASTQ manifest is missing sample '+name)
        info = choose_length(reads_by_id.get(name, []), lengths,
                             args.bracken_read_length, args.bracken_sample_reads)
        info['sample'] = name
        rows.append(info)
        if info['method'] == 'manual':
            logger.info('%s | Bracken read length: %d bp (manual; sampling skipped)', name, info['selected_read_length'])
        else:
            logger.info('%s | Mean read length: %.2f bp (%d %s, prefix sample) | Bracken -r %d',
                        name, info['estimated_mean_bp'], info['sampled_units'],
                        info['sampling_unit'], info['selected_read_length'])
            if info['outside_available_range']:
                logger.warning('%s | Mean length is outside available DB range %d–%d bp; nearest endpoint selected', name, lengths[0], lengths[-1])
    return directory, lengths, rows


def url_for(name):
    return 'https://zenodo.org/records/{}/files/{}?download=1'.format(RECORD, DATABASES[name])


def common_logging(p):
    g = p.add_argument_group('Logging')
    m = g.add_mutually_exclusive_group()
    m.add_argument('--verbose', action='store_true', help='Show detailed logs')
    m.add_argument('--quiet', action='store_true', help='Show warnings and errors only')
    g.add_argument('--no-color', action='store_true', help='Disable terminal colors')


def taxonomy_options(p, stage):
    all_stages = stage == 'all'
    g = p.add_argument_group('Input / Output')
    g.add_argument('-i', '--input', help='TSV: sample ID, absolute input path(s); optional header')
    g.add_argument('-o', '--output', '--out-dir', dest='output',
                   help='One self-contained result directory (no extra confidence subfolder)')
    g.add_argument('--db', choices=tuple(DATABASES), help='Database selection')
    g.add_argument('--db-path', help='Exact directory of an existing extracted DB (overrides DB root lookup)')
    g.add_argument('--db-dir', help='DB root: --db-dir > HRGV_DB_DIR > ~/.local/share/hrgv-profiler/databases')
    g.add_argument('--feature-metadata', help='Advanced: override HRGV-Profiler genome lengths and taxonomy')
    g.add_argument('--kraken2-executable', default='kraken2', help='Kraken2 executable or path')
    g.add_argument('--bracken-executable', default='bracken', help='Bracken executable or path')
    g.add_argument('--show-config', action='store_true', help='Print settings as JSON; do not run analysis')
    g.add_argument('--dry-run', action='store_true', help='Validate manifest and preview settings; do not run analysis')
    g = p.add_argument_group('Resources')
    g.add_argument('--cpus', type=positive, default=os.cpu_count() or 1, help='Total CPU budget')
    if all_stages or stage == 'kraken2':
        g = p.add_argument_group('Kraken2 options (target: 2.17.2)',
            'Always enabled: --report-zero-counts --report-minimizer-data. Compression auto-detected.')
        g.add_argument('--kraken2-workers', type=positive, default=1, help='Concurrent samples')
        g.add_argument('--kraken2-threads', type=positive, default=1, help='Threads per sample')
        g.add_argument('--kraken2-confidence', type=fraction, default=0.2, help='Confidence threshold')
        g.add_argument('--kraken2-minimum-hit-groups', type=positive, default=2, help='Minimum hit groups')
        g.add_argument('--kraken2-memory-mapping', action='store_true', help='Enable DB memory mapping')
    if all_stages or stage == 'coverage':
        g = p.add_argument_group('Coverage filtering options')
        g.add_argument('--coverage-workers', type=positive, default=1, help='Concurrent samples')
        g.add_argument('--coverage-threshold', type=fraction, default=0.1, help='Minimum minimizer coverage')
        g.add_argument('--coverage-rank', choices=('auto', 'variant', 'votu'), default='auto',
                       help='Filtering level: auto uses variant for concat_variants, vOTU for other DBs')
    if all_stages or stage == 'bracken':
        g = p.add_argument_group('Bracken options (target: 3.1)')
        g.add_argument('--bracken-workers', type=positive, default=1, help='Concurrent samples')
        g.add_argument('--bracken-read-length', type=positive,
                       help='Override auto selection; must match an existing DB length; skips sampling')
        g.add_argument('--bracken-sample-reads', type=positive, default=10000,
                       help='Maximum prefix reads (SE) or read pairs (PE) used to estimate mean length')
        if stage == 'bracken':
            g.add_argument('--bracken-reads-manifest', help='FASTQ TSV matching report sample IDs, required for auto length selection')
        g.add_argument('--bracken-level', help='Estimation level in the selected DB; not final table rank')
        g.add_argument('--bracken-threshold', type=positive, default=10, help='Minimum reads')
    if all_stages or stage in ('table', 'normalize'):
        g = p.add_argument_group('Table / Normalization options')
        g.add_argument('--table-workers', type=positive, default=1, help='Workers reading Bracken new_est_reads')
        g.add_argument('--rank', choices=('variant', 'species', 'genus', 'family'), help='Final table rank')
        g.add_argument('--no-length-normalization', action='store_true',
                       help='Disable default length normalization before relative abundance')
    common_logging(p)


def build_parser():
    p = argparse.ArgumentParser(prog='hrgv-profiler', description='Human Reference Gut Virome profiler.')
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    sub = p.add_subparsers(dest='command')
    sub.required = True
    fmt = argparse.ArgumentDefaultsHelpFormatter
    d = sub.add_parser('download-db', formatter_class=fmt,
        help='Download and verify a Zenodo database archive',
        description='Downloads .tar.gz archives only; extraction is a separate step.')
    d.add_argument('--db', choices=tuple(DATABASES), required=True)
    d.add_argument('--db-dir', help='Download root; defaults to HRGV_DB_DIR or ~/.local/share/hrgv-profiler/databases')
    d.add_argument('--list-url', action='store_true', help='Print URL and destination without downloading')
    common_logging(d)
    t = sub.add_parser('taxonomy', formatter_class=fmt,
        help='Whole workflow or individual stage preview',
        description='Run the complete taxonomy workflow with any HRGV DB. Individual stages currently support previews only.',
        epilog='Individual stages: taxonomy {kraken2,coverage,bracken,table,normalize} -h')
    taxonomy_options(t, 'all')
    t.set_defaults(stage='all')
    stages = t.add_subparsers(dest='stage_command')
    for stage in STAGES:
        s = stages.add_parser(stage, formatter_class=fmt, help=stage+' stage preview')
        taxonomy_options(s, stage)
        s.set_defaults(stage=stage)
    e = sub.add_parser('enterotype', formatter_class=fmt,
        help='Assign Toyama-vET / Alis-vET with the frozen HRGV model',
        description='Predict viral enterotypes using HRGV-Profiler genus taxonomy and relative abundance. '
                    'Rows are features, columns are samples. Family input cannot resolve genera.')
    e.add_argument('-i', '--input', required=True, help='Length-corrected relative abundance TSV (.gz supported)')
    e.add_argument('--input-rank', choices=('genus', 'species', 'variant'), required=True,
                   help='Input rank; species/vOTU and variant rows are summed using HRGV-Profiler genus taxonomy')
    e.add_argument('-o', '--output', '--out-dir', dest='output', required=True,
                   help='New or empty output directory')
    e.add_argument('--abundance-unit', choices=('fraction', 'percent'), default='fraction',
                   help='Input scale: fractions (0–1) or percentages (0–100); no reclosure is performed')
    e.add_argument('--threads', type=positive, default=1, help='XGBoost CPU threads')
    common_logging(e)
    return p


def setup_logging(args):
    logger = logging.getLogger('hrgv')
    logger.handlers.clear()
    logger.setLevel(logging.DEBUG)
    handler = logging.StreamHandler(sys.stderr)
    handler.setLevel(logging.WARNING if args.quiet else logging.DEBUG if args.verbose else logging.INFO)
    color = sys.stderr.isatty() and not args.no_color and 'NO_COLOR' not in os.environ
    class Formatter(logging.Formatter):
        def format(self, record):
            line = super().format(record)
            colors = {logging.INFO: '36', logging.WARNING: '33', logging.ERROR: '31'}
            return '\033[{}m{}\033[0m'.format(colors.get(record.levelno, '37'), line) if color else line
    handler.addFilter(HideLiveCheckpoints())
    handler.setFormatter(Formatter('%(asctime)s  %(levelname)-7s %(message)s', '%H:%M:%S'))
    logger.addHandler(handler)
    if not args.quiet:
        banner = LOGO+'                      v'+VERSION+'\n'
        sys.stderr.write(('\033[36m'+banner+'\033[0m') if color else banner)
    return logger


def file_log(logger, directory):
    directory.mkdir(parents=True, exist_ok=True)
    h = logging.FileHandler(str(directory/'hrgv-profiler.log'))
    h.setFormatter(logging.Formatter('%(asctime)s  %(levelname)-7s %(message)s'))
    logger.addHandler(h)


def prepare_output(directory):
    """Shared directory layout for previews and future production runs."""
    root = Path(directory).expanduser().resolve()
    paths = {name: root / folder for name, folder in (
        ('kraken2', '01_kraken2'), ('coverage', '02_coverage'),
        ('bracken', '03_bracken'), ('tables', '04_tables'),
        ('summary', '05_summary'), ('logs', 'logs'))}
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    paths['run_log'] = root / 'hrgv-profiler.log'
    return paths


def manifest(path, reads):
    samples, seen = [], set()
    with open(path, newline='') as f:
        for line, row in enumerate(csv.reader(f, delimiter='\t'), 1):
            if not row or all(not x.strip() for x in row) or row[0].startswith('#'):
                continue
            if not samples and row[0].strip().lower() in ('sample', 'sample_id', 'sample_name', 'index') and len(row)>1 and not os.path.isabs(row[1]):
                continue
            if len(row) not in ((2, 3) if reads else (2,)):
                raise ValueError('Manifest line {}: expected {} columns'.format(line, '2 or 3' if reads else '2'))
            name = row[0]
            if not name.strip() or name in seen:
                raise ValueError('Manifest line {}: empty or duplicate sample ID'.format(line))
            paths = row[1:]
            compression = []
            for value in paths:
                p = Path(value)
                if not p.is_absolute() or not p.is_file():
                    raise ValueError('Manifest line {}: input must be an existing absolute file path: {}'.format(line, value))
                if reads:
                    with p.open('rb') as stream:
                        compression.append('gzip' if stream.read(2) == b'\x1f\x8b' else 'plain')
            if len(set(compression)) > 1:
                raise ValueError('{}: paired-end compression formats differ'.format(name))
            seen.add(name)
            sample = {'sample': name, 'paths': paths}
            if reads:
                sample.update(compression=compression[0], paired=len(paths)==2)
            samples.append(sample)
    if not samples:
        raise ValueError('Manifest contains no samples')
    return samples


def checksum(path, algorithm):
    digest = hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def download(args, logger):
    directory = db_root(args.db_dir)/args.db
    dest = directory/DATABASES[args.db]
    if args.list_url:
        print(json.dumps({'url': url_for(args.db), 'archive': str(dest)}, indent=2))
        return
    file_log(logger, directory)
    with ProgressDisplay(logger, 'Fetching database metadata', quiet=args.quiet):
        with urllib.request.urlopen('https://zenodo.org/api/records/'+RECORD, timeout=60) as response:
            record = json.load(response)
    entry = next(f for f in record['files'] if f['key'] == DATABASES[args.db])
    algorithm, expected = entry['checksum'].split(':', 1)
    if dest.exists():
        with ProgressDisplay(logger, 'Verifying existing archive', quiet=args.quiet):
            verified = dest.stat().st_size == entry['size'] and checksum(dest, algorithm) == expected
        if verified:
            logger.info('Database archive already downloaded and checksum verified: %s', dest)
            return
        raise ValueError('Existing archive failed verification; move it aside before retrying: '+str(dest))
    part = dest.with_name(dest.name+'.part')
    logger.info('Downloading %s (%.2f GB); incomplete previous downloads restart', args.db, entry['size']/1e9)
    with ProgressDisplay(logger, 'Download '+args.db, total=entry['size'], quiet=args.quiet) as progress:
        with urllib.request.urlopen(url_for(args.db), timeout=60) as response, part.open('wb') as out:
            done = 0
            while True:
                block = response.read(1024*1024)
                if not block:
                    break
                out.write(block)
                done += len(block)
                progress.update(done)
            if done != entry['size']:
                raise ValueError('Download size mismatch: '+str(part))
    with ProgressDisplay(logger, 'Verifying archive checksum', quiet=args.quiet):
        if checksum(part, algorithm) != expected:
            raise ValueError('Download checksum mismatch: '+str(part))
    part.rename(dest)
    logger.info('Download verified: %s', dest)
    logger.info('Archive only; extract separately before profiling.')


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    logger = setup_logging(args)
    try:
        if args.command == 'download-db':
            download(args, logger)
            return 0
        if args.command == 'enterotype':
            from .enterotype import run_enterotype
            run_enterotype(args, logger)
            return 0
        if not (args.dry_run or args.show_config):
            from .taxonomy import run_pipeline
            run_pipeline(args, logger)
            return 0
        config = vars(args).copy()
        config['database_root'] = str(db_root(args.db_dir))
        defaults = DB_DEFAULTS.get(args.db, {})
        if hasattr(args, 'coverage_rank'):
            config['coverage_rank_requested'] = args.coverage_rank
            config['coverage_rank'] = (defaults.get('coverage_rank')
                                       if args.coverage_rank == 'auto' else args.coverage_rank)
        if hasattr(args, 'no_length_normalization'):
            config['length_normalization_enabled'] = not args.no_length_normalization
            config['genome_length_basis'] = defaults.get('genome_length_basis')
        if args.db is None:
            logger.warning('No DB selected: database-dependent defaults remain unresolved.')
        config['target_versions'] = {'kraken2': '2.17.2', 'bracken': '3.1'}
        if args.stage in ('all', 'kraken2'):
            config['kraken2_required_flags'] = ['--report-zero-counts', '--report-minimizer-data']
        config['profiling_implemented'] = args.stage == 'all' and args.db in DATABASES
        if args.dry_run:
            if not args.input or not args.output:
                raise ValueError('--dry-run requires --input and --output')
            reads = args.stage in ('all', 'kraken2')
            samples = manifest(args.input, reads)
            config['samples'] = samples
            cpus = min(args.cpus, os.cpu_count() or 1)
            workers = {}
            for stage in ('kraken2', 'coverage', 'bracken', 'table'):
                requested = getattr(args, stage+'_workers', None)
                if requested is not None:
                    threads = getattr(args, 'kraken2_threads', 1) if stage == 'kraken2' else 1
                    if threads > cpus:
                        raise ValueError('Kraken2 threads exceed available CPU budget')
                    workers[stage] = min(requested, len(samples), cpus//threads)
            config['effective_workers'] = workers
            config['output_paths'] = {key: str(path) for key, path in prepare_output(args.output).items()}
            file_log(logger, Path(args.output).expanduser())
            if args.stage in ('all', 'bracken'):
                directory, lengths, rows = plan_bracken_lengths(args, samples, logger)
                config['resolved_database'] = str(directory)
                config['available_bracken_lengths'] = lengths
                config['bracken_length_plan'] = rows
                fields = ['sample', 'method', 'estimated_mean_bp', 'selected_read_length',
                          'sampled_units', 'sampled_reads', 'sampling_unit', 'sampling_limit',
                          'outside_available_range']
                with (Path(config['output_paths']['summary']) / 'bracken_read_lengths.tsv').open('w', newline='') as stream:
                    writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
                    writer.writeheader()
                    writer.writerows(rows)
            (Path(config['output_paths']['summary']) / 'run_config.json').write_text(json.dumps(config, indent=2))
            logger.info('Preview only: %d samples; target versions Kraken2 2.17.2 / Bracken 3.1 (not checked locally)', len(samples))
            for stage, count in workers.items():
                logger.info('%s: %d inputs; %d workers (requested: %d)', stage, len(samples), count, getattr(args, stage+'_workers'))
            logger.info('No profiling tools executed; only input/settings and available Bracken length files were checked where applicable.')
        print(json.dumps(config, indent=2))
        return 0
    except KeyboardInterrupt:
        logger.warning('Interrupted by user')
        return 130
    except (ValueError, OSError, KeyError, StopIteration, RuntimeError, ImportError) as exc:
        logger.error('%s', exc)
        return 2


if __name__ == '__main__':
    sys.exit(main())
