"""Frozen HRGV viral-enterotype inference, preserving the training feature scale."""
import csv
import gzip
import hashlib
from importlib.resources import files, as_file
import json
from pathlib import Path

import numpy as np
import pandas as pd

from hrgv_data import metadata_path


def load_reference():
    root = files('hrgv_data').joinpath('enterotype')
    manifest = json.loads(root.joinpath('manifest.json').read_text())
    for name, expected in manifest['sha256'].items():
        if hashlib.sha256(root.joinpath(name).read_bytes()).hexdigest() != expected:
            raise ValueError('Enterotype resource checksum mismatch: ' + name)
    features = root.joinpath('features.tsv').read_text().splitlines()[1:]
    if len(features) != manifest['n_features'] or len(set(features)) != len(features):
        raise ValueError('Invalid ordered enterotype feature list')
    return root, manifest, features


def read_abundance(path, unit='fraction'):
    path = Path(path).expanduser()
    # Inspect the original header before pandas can rename duplicate sample IDs.
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        header = next(reader, [])
    if len(header) < 2 or any(not x.strip() for x in header[1:]):
        raise ValueError('Expected a TSV with feature rows and named sample columns')
    if len(set(header[1:])) != len(header[1:]):
        raise ValueError('Duplicate sample IDs in abundance table')
    # Preserve IDs such as "001" and reject missing values rather than imputing them.
    frame = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, encoding='utf-8-sig')
    if len(frame.columns) != len(header):
        raise ValueError('Malformed TSV header')
    feature_ids = frame.iloc[:, 0]
    if feature_ids.duplicated().any() or feature_ids.str.strip().eq('').any():
        raise ValueError('Feature IDs must be nonempty and unique')
    frame = frame.iloc[:, 1:].copy()
    frame.columns = header[1:]
    frame.index = pd.Index(feature_ids, name='feature')
    try:
        frame = frame.astype('float64')
    except (ValueError, TypeError) as exc:
        raise ValueError('Abundances must be numeric with no empty cells') from exc
    values = frame.to_numpy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError('Abundances must be finite and nonnegative')
    if unit not in ('fraction', 'percent'):
        raise ValueError('Unknown abundance unit: ' + str(unit))
    if unit == 'percent':
        frame = frame / 100.0
    if (frame.sum(axis=0) > 1.00001).any():
        raise ValueError('Abundance sums exceed 1. Supply length-corrected relative abundance, '
                         'or use --abundance-unit percent for percentage input; counts are not accepted.')
    return frame


def to_genus(frame, rank):
    if rank not in ('genus', 'species', 'variant'):
        raise ValueError('Input rank must be genus, species or variant; family cannot resolve genus composition')
    database = 'concat_variants' if rank == 'variant' else 'repr_votus'
    with as_file(metadata_path(database)) as path:
        meta = pd.read_csv(path, sep='\t', usecols=['feature', 'genus'], dtype=str)
    if rank == 'genus':
        known = pd.Index(meta.genus.unique())
    else:
        known = pd.Index(meta.feature)
    unknown = frame.index.difference(known)
    if len(unknown):
        raise ValueError('{} input IDs are not recognized in HRGV-Profiler {} taxonomy: {}. '
                         'Check --input-rank and use profiler feature IDs including their prefixes.'
                         .format(len(unknown), rank, ', '.join(unknown[:5])))
    if rank == 'genus':
        return frame
    mapping = meta.set_index('feature').genus
    # Inputs have already undergone genome-length correction. Sum, never renormalize.
    return frame.groupby(mapping.reindex(frame.index).to_numpy(), sort=True).sum()


def predict_genus(genus, features, classifier, manifest):
    aligned = genus.reindex(features, fill_value=0).T
    mass = aligned.sum(axis=1)
    valid = mass > 0
    result = pd.DataFrame(index=aligned.index)
    result.index.name = 'sample'
    result['enterotype'] = 'Unassigned'
    result['enterotype_name'] = 'Unassigned'
    result['prob_Toyama_vET'] = np.nan
    result['prob_Alis_vET'] = np.nan
    result['predicted_probability'] = np.nan
    result['model_feature_abundance'] = mass
    result['detected_model_genera'] = (aligned > 0).sum(axis=1)
    result['input_genus_abundance'] = genus.sum(axis=0).reindex(aligned.index)
    if valid.any():
        matrix = aligned.loc[valid].to_numpy(dtype='float32')
        probabilities = classifier.predict_proba(matrix)
        classes = np.asarray(classifier.classes_)
        if set(classes.tolist()) != {0, 1} or probabilities.shape != (int(valid.sum()), 2):
            raise ValueError('Unexpected enterotype model classes or probability dimensions')
        predicted = classifier.predict(matrix).astype(int)
        labels = manifest['class_labels']
        result.loc[valid, 'enterotype'] = [labels[str(x)]['enterotype'] for x in predicted]
        result.loc[valid, 'enterotype_name'] = [labels[str(x)]['name'] for x in predicted]
        for code, column in [(1, 'prob_Toyama_vET'), (0, 'prob_Alis_vET')]:
            result.loc[valid, column] = probabilities[:, np.flatnonzero(classes == code)[0]]
        positions = {int(c): i for i, c in enumerate(classes)}
        result.loc[valid, 'predicted_probability'] = probabilities[
            np.arange(len(predicted)), [positions[int(x)] for x in predicted]]
    return result


def run_enterotype(args, logger):
    try:
        import xgboost
        from xgboost import XGBClassifier
    except ImportError as exc:
        raise ImportError('Enterotyping requires XGBoost. Install from the source directory with '
                          'python -m pip install ".[enterotype]"') from exc
    out = Path(args.output).expanduser()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError('Enterotype output directory must be new or empty: ' + str(out))
    root, manifest, features = load_reference()
    logger.info('Loading %s relative abundance: %s', args.input_rank, args.input)
    frame = read_abundance(args.input, args.abundance_unit)
    genus = to_genus(frame, args.input_rank)
    logger.info('Using frozen model %s (%d genera)', manifest['model_id'], len(features))
    clf = XGBClassifier(n_jobs=args.threads, device='cpu')
    with as_file(root.joinpath('model.json')) as model_path:
        clf.load_model(model_path)
    # Loading a serialized model may restore its saved parameters.
    clf.set_params(n_jobs=args.threads, device='cpu')
    if clf.get_booster().num_features() != len(features):
        raise ValueError('Model and feature-list dimensions differ')
    result = predict_genus(genus, features, clf, manifest)
    found = sum(f in genus.index for f in features)
    if found == 0:
        logger.warning('No model genera are represented in the input; all samples are Unassigned')
    unassigned = int(result.enterotype.eq('Unassigned').sum())
    if unassigned:
        logger.warning('%d samples have zero model-feature abundance and are Unassigned', unassigned)
    out.mkdir(parents=True, exist_ok=True)
    result.to_csv(out/'enterotypes.tsv', sep='\t', na_rep='NA')
    pd.DataFrame({'feature': features, 'present_in_input': [f in genus.index for f in features]}).to_csv(
        out/'model_feature_coverage.tsv', sep='\t', index=False)
    config = dict(model_id=manifest['model_id'], model_resource_version=manifest['resource_version'],
                  model_files_sha256=manifest['sha256'], input=str(Path(args.input).expanduser().resolve()),
                  input_rank=args.input_rank, abundance_unit=args.abundance_unit, threads=args.threads,
                  taxonomy_column=manifest['taxonomy_column'], xgboost_version=xgboost.__version__,
                  training_library_version=manifest['training_library_version'], samples=len(result),
                  input_features=len(frame), model_features=len(features),
                  model_features_present=found, unassigned_samples=unassigned,
                  class_labels=manifest['class_labels'], zero_model_mass=manifest['zero_model_mass'],
                  preprocessing=manifest['input'], missing_model_genera='filled with zero',
                  probability_rejection_threshold=None)
    (out/'run_config.json').write_text(json.dumps(config, indent=2)+'\n')
    logger.info('Assigned %d/%d samples. Results: %s', len(result)-unassigned, len(result), out/'enterotypes.tsv')
