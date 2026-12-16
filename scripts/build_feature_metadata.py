"""Maintainer-only: build distributable resources from the curated HRGV metadata."""
import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd


def build(source, output):
    columns=['Unnamed: 0','contig_length','HRGV_vOTUs','HRGV_vOTU_REPRESENTATIVE','HRGV_ICTV_RESOLVED_TAXONOMY']
    data=pd.read_csv(source,sep='\t',usecols=columns)
    if data.isna().any().any() or data['Unnamed: 0'].duplicated().any() or not (data.contig_length>0).all():
        raise ValueError('Invalid, missing or duplicate genome metadata')
    reps=data[data.HRGV_vOTU_REPRESENTATIVE.eq(True)].copy()
    if reps.HRGV_vOTUs.duplicated().any() or set(reps.HRGV_vOTUs)!=set(data.HRGV_vOTUs):
        raise ValueError('Exactly one representative is required for each vOTU')
    for rank,prefix in [('genus','g'),('family','f'),('resolved_species','s')]:
        data[rank]=data.HRGV_ICTV_RESOLVED_TAXONOMY.str.extract(r'(?:^|;)('+prefix+r'__[^;]+)',expand=False)
        if data[rank].isna().any() or (data.groupby('HRGV_vOTUs')[rank].nunique()>1).any():
            raise ValueError('Missing or inconsistent resolved taxonomy: '+rank)
    median=data.groupby('HRGV_vOTUs').contig_length.median()
    representative=reps.set_index('HRGV_vOTUs').contig_length
    base=pd.DataFrame({'feature':'var__'+data['Unnamed: 0'],'species':'s__'+data.HRGV_vOTUs,
        'length_bp':data.HRGV_vOTUs.map(median),'genus':data.genus,'family':data.family,
        'resolved_species':data.resolved_species})
    output.mkdir(parents=True,exist_ok=True)
    result={}
    for db in ['repr_votus','concat_variants','concat_votus']:
        frame=base.copy()
        if db!='concat_variants':
            frame['feature']=frame.species
            frame=frame.drop_duplicates('feature')
        if db=='repr_votus':
            frame['length_bp']=frame.feature.str.removeprefix('s__').map(representative)
        frame=frame.sort_values('feature')
        target=output/(db+'.tsv.gz')
        frame.to_csv(target,sep='\t',index=False,compression={'method':'gzip','mtime':0})
        result[db]={'features':len(frame),'sha256':hashlib.sha256(target.read_bytes()).hexdigest()}
        print(db,len(frame),target.stat().st_size,flush=True)
    provenance={'source_file':source.name,'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'taxonomy_column':'HRGV_ICTV_RESOLVED_TAXONOMY','genomes':len(data),'votus':len(reps),
        'length_rules':{'repr_votus':'representative genome length','concat_variants':'median of all vOTU member genome lengths','concat_votus':'median of all vOTU member genome lengths'},'resources':result}
    (output/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'hrgv_data')
    args=parser.parse_args(); build(args.source,args.output)
