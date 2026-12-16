"""Versioned, compact HRGV length and ICTV-resolved taxonomy resources."""
from importlib.resources import files


def metadata_path(database):
    if database not in ('repr_votus', 'concat_variants', 'concat_votus'):
        raise ValueError('Unknown HRGV database: '+str(database))
    return files(__package__).joinpath(database+'.tsv.gz')
