"""End-to-end HRGV profiling through the public CLI."""
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from progress_display import ProgressDisplay


def run_pipeline(args, logger):
    import pandas as pd
    import numpy as np
    from hrgv_profiler import manifest, resolve_database, prepare_output, file_log, plan_bracken_lengths
    if args.stage != 'all' or args.db not in ('repr_votus','concat_variants','concat_votus'):
        raise ValueError('Choose an HRGV database; individual stages currently support previews only.')
    variant_db = args.db == 'concat_variants'
    lowest = 'variant' if variant_db else 'species'
    coverage_code = 'S1' if variant_db else 'S'
    coverage_name = 'Strain' if variant_db else 'species'
    coverage_level = 'variant' if variant_db else 'votu'
    if not args.input or not args.output:
        raise ValueError('Execution requires --input and --out-dir')
    if args.coverage_rank not in ('auto', coverage_level) or args.bracken_level not in (None, coverage_code):
        raise ValueError('{} requires {} coverage and Bracken level {}'.format(args.db,coverage_level,coverage_code))
    if args.rank == 'variant' and not variant_db:
        raise ValueError('Variant tables require concat_variants')
    samples = manifest(args.input, True)
    if not samples:
        raise ValueError('Input manifest contains no samples')
    for s in samples:
        if not re.match(r'^[A-Za-z0-9][A-Za-z0-9_.-]*$', s['sample']):
            raise ValueError('Sample IDs must start with a letter/digit and contain only letters, digits, _, . or -')
    db = resolve_database(args)
    for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d', 'inspect.out', 'taxonomy/nodes.dmp'):
        if not (db/name).is_file():
            raise ValueError('Missing DB file: '+str(db/name))
    binaries = {}
    for name in ('kraken2', 'bracken'):
        binaries[name] = shutil.which(getattr(args, name+'_executable'))
        if not binaries[name]:
            raise ValueError(name+' executable not found')
    from hrgv_data import metadata_path as bundled_metadata_path
    metadata_path = Path(args.feature_metadata).expanduser() if args.feature_metadata else bundled_metadata_path(args.db)
    metadata_source = 'custom' if args.feature_metadata else 'bundled HRGV v8 / HRGV_ICTV_RESOLVED_TAXONOMY'
    logger.info('Loading taxonomy and genome lengths: %s', metadata_source)
    meta = pd.read_csv(metadata_path, sep='\t', dtype={'feature':str}).set_index('feature')
    if meta.index.has_duplicates or 'length_bp' not in meta:
        raise ValueError('Feature metadata needs unique feature IDs and length_bp')
    if not np.isfinite(meta.length_bp).all() or not (meta.length_bp > 0).all():
        raise ValueError('All normalization lengths must be finite and positive')
    rank = args.rank or 'species'
    if rank not in ('species','variant') and (rank not in meta or meta[rank].isna().any()):
        raise ValueError('Feature metadata needs complete '+rank+' annotations')
    if variant_db and ('species' not in meta or meta.species.isna().any()):
        raise ValueError('Variant metadata requires a species column')
    cpus = min(args.cpus, os.cpu_count() or 1)
    if args.kraken2_threads > cpus:
        raise ValueError('Kraken2 threads exceed CPU budget')
    workers = {s:min(getattr(args,s+'_workers'),len(samples),cpus//(args.kraken2_threads if s=='kraken2' else 1))
               for s in ('kraken2','coverage','bracken','table')}
    out = Path(args.output).expanduser().resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError('Output directory must be empty: '+str(out))
    paths = prepare_output(out)
    file_log(logger,out)
    _, available, plans = plan_bracken_lengths(args,samples,logger)
    plans_by_id = {p['sample']:p for p in plans}
    pd.DataFrame(plans).to_csv(paths['summary']/'bracken_read_lengths.tsv',sep='\t',index=False)
    shutil.copyfile(args.input,paths['summary']/'samples.tsv')
    env = os.environ.copy()
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
        env[key]='1'
    # Bracken invokes `python`; bind that command to this running interpreter.
    import tempfile
    shim = tempfile.TemporaryDirectory(prefix='hrgv-python-')
    os.symlink(sys.executable,str(Path(shim.name)/'python'))
    env['PATH'] = shim.name+os.pathsep+env.get('PATH','')
    lock = threading.Lock()
    active = set()
    def command(cmd, log):
        cmd = list(map(str,cmd))
        with lock:
            with (paths['logs']/'commands.jsonl').open('a') as f:
                f.write(json.dumps(cmd)+'\n')
        with log.open('w') as f:
            proc = subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
            with lock: active.add(proc)
            try:
                code=proc.wait()
                if code:
                    raise RuntimeError('Command failed (exit {}); see {}'.format(code,log))
            finally:
                with lock: active.discard(proc)
    def parallel(label, worker, count):
        executor=ThreadPoolExecutor(max_workers=count)
        try:
            with ProgressDisplay(logger,label,quiet=args.quiet):
                futures=[executor.submit(worker,s) for s in samples]
                values=[f.result() for f in futures]
            return values
        except BaseException:
            for f in futures: f.cancel()
            with lock:
                for proc in active: proc.terminate()
            raise
        finally:
            executor.shutdown(wait=True)
    reports={s['sample']:paths['kraken2']/(s['sample']+'.report') for s in samples}
    def kraken(s):
        cmd=[binaries['kraken2'],'--db',db,'--threads',args.kraken2_threads,
             '--report-zero-counts','--report-minimizer-data','--confidence',args.kraken2_confidence,
             '--minimum-hit-groups',args.kraken2_minimum_hit_groups,
             '--output',os.devnull,'--report',reports[s['sample']]]
        if s['paired']: cmd+=['--paired']
        if s['compression']=='gzip': cmd+=['--gzip-compressed']
        if args.kraken2_memory_mapping: cmd+=['--memory-mapping']
        command(cmd+s['paths'],paths['logs']/(s['sample']+'.kraken2.log'))
    try:
        versions={}
        for name,binary in binaries.items():
            v=subprocess.run([binary,'--version'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,universal_newlines=True)
            versions[name]=v.stdout.strip()
        config=dict(vars(args),effective_workers=workers,resolved_database=str(db),executables=binaries,
                    reported_versions=versions,feature_metadata=str(metadata_path.resolve()),feature_metadata_source=metadata_source,
                    available_bracken_lengths=available,bracken_length_plan=plans,coverage_level=coverage_level,bracken_level_effective=coverage_code,genome_length_basis=('vOTU representative genome' if args.db=='repr_votus' else 'median length of all vOTU member genomes'),
                    normalization='new_est_reads / length_bp * 1e6, then total-sum scaling' if not args.no_length_normalization else 'total-sum scaling of new_est_reads')
        (paths['summary']/'run_config.json').write_text(json.dumps(config,indent=2))
        logger.info('Running %d samples | CPU budget %d | workers %s',len(samples),cpus,workers)
        parallel('Kraken2 classification',kraken,workers['kraken2'])
        listing=paths['logs']/'coverage_inputs.tsv'
        listing.write_text('\n'.join(str(reports[s['sample']]) for s in samples)+'\n')
        with ProgressDisplay(logger,'Minimizer coverage filtering',quiet=args.quiet):
            command([sys.executable,Path(__file__).with_name('coverage_filtering.py'),'-i',listing,'-d',db,
                     '-t',workers['coverage'],'-c',args.coverage_threshold,'-r',coverage_code,'-n',coverage_name,'-s','2'],paths['logs']/'coverage.log')
        filtered={}
        for s in samples:
            report=reports[s['sample']]
            for src in report.parent.glob(report.name+'.'+coverage_code+'.*'):
                if src.name.endswith('.filtered.tsv'):
                    dst=paths['coverage']/src.name
                    src.rename(dst); filtered[s['sample']]=dst
                elif '.filtering_decisions.' in src.name: src.rename(paths['coverage']/src.name)
                else: src.unlink()
            if s['sample'] not in filtered: raise RuntimeError('Coverage output missing: '+s['sample'])
        listing.unlink()
        def bracken(s):
            name=s['sample']
            command([binaries['bracken'],'-d',db,'-i',filtered[name],'-o',paths['bracken']/(name+'.bracken'),
                     '-r',plans_by_id[name]['selected_read_length'],'-l',coverage_code,'-t',args.bracken_threshold],paths['logs']/(name+'.bracken.log'))
        parallel('Bracken abundance estimation',bracken,workers['bracken'])
        for src in paths['coverage'].glob('*_bracken_*'): src.rename(paths['bracken']/src.name)
        def read_table(s):
            table=pd.read_csv(paths['bracken']/(s['sample']+'.bracken'),sep='\t',index_col='name')
            if table.index.has_duplicates: raise ValueError('Duplicate Bracken features: '+s['sample'])
            return table['new_est_reads']
        columns=parallel('Building abundance tables',read_table,workers['table'])
        counts=pd.DataFrame(dict(zip([s['sample'] for s in samples],columns))).fillna(0).sort_index()
        missing=counts.index.difference(meta.index)
        if len(missing): raise ValueError('Missing length metadata for {} features'.format(len(missing)))
        meta.reindex(counts.index).rename_axis('feature').to_csv(paths['summary']/'feature_annotations.tsv',sep='\t')
        base=counts if args.no_length_normalization else counts.div(meta.length_bp.reindex(counts.index),axis=0)*1e6
        tables={lowest+'_estimated_reads':counts}
        if not args.no_length_normalization: tables[lowest+'_length_normalized']=base
        tables[lowest+'_relative_abundance']=base.div(base.sum().replace(0,1),axis=1)
        species_counts=counts.groupby(meta.species.reindex(counts.index)).sum() if variant_db else counts
        if variant_db:
            species_base=base.groupby(meta.species.reindex(base.index)).sum()
            tables['species_estimated_reads']=species_counts
            if not args.no_length_normalization: tables['species_length_normalized']=species_base
            tables['species_relative_abundance']=species_base.div(species_base.sum().replace(0,1),axis=1)
        if rank not in ('species','variant'):
            grouped=base.groupby(meta[rank].reindex(base.index)).sum()
            tables[rank+('_estimated_reads' if args.no_length_normalization else '_length_normalized')]=grouped
            tables[rank+'_relative_abundance']=grouped.div(grouped.sum().replace(0,1),axis=1)
        for name,table in tables.items():
            if not np.isfinite(table.to_numpy()).all() or (table<0).any().any(): raise ValueError('Invalid abundance values: '+name)
            if 'relative_abundance' in name and not np.allclose(table.sum(),(base.sum()>0).astype(int)):
                raise ValueError('Relative abundance sums invalid: '+name)
            table.index.name='feature'; table.to_csv(paths['tables']/(name+'.tsv'),sep='\t')
        statistics=[]
        for s,col in zip(samples,columns):
            name=s['sample']; report=pd.read_csv(reports[name],sep='\t',header=None).set_index(6)
            classified=int(report.loc[1,1]); unclassified=int(report.loc[0,1]);total=classified+unclassified
            fd=pd.read_csv(filtered[name],sep='\t',header=None)
            statistics.append(dict(sample=name,count_unit='read_pairs' if s['paired'] else 'reads',
                total=total,classified=classified,unclassified=unclassified,
                classified_percent=100*classified/total if total else 0,
                unclassified_percent=100*unclassified/total if total else 0,
                coverage_level=coverage_level,features_retained_by_coverage=int((fd[5]==coverage_code).sum()),bracken_features=len(col),
                bracken_estimated_reads=float(col.sum())))
            if col.sum()==0: logger.warning('%s: no estimated abundance; relative abundance is all zero',name)
        pd.DataFrame(statistics).to_csv(paths['summary']/'sample_statistics.tsv',sep='\t',index=False)
        (paths['summary']/'table_validation.json').write_text(json.dumps({
            'sample_count':len(samples),'species':len(species_counts),'lowest_rank':lowest,'lowest_rank_features':len(counts),
            'table_dimensions':{k:list(v.shape) for k,v in tables.items()},
            'relative_column_sums':tables['species_relative_abundance'].sum().to_dict()},indent=2))
        (out/'README.txt').write_text('Final tables: 04_tables/\nStatistics, settings and input manifest: 05_summary/\nRun log: hrgv-profiler.log\nTool logs and commands: logs/\nClassification statistics are before coverage filtering; paired-end counts represent read pairs.\n')
        logger.info('Completed: %s | %d species | %d samples',out,len(species_counts),len(samples))
    except BaseException:
        logger.exception('Pipeline failed; see stage logs')
        raise
    finally:
        shim.cleanup()
