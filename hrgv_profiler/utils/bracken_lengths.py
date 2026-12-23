"""Bounded FASTQ prefix sampling and selection of existing Bracken distributions."""
import gzip
from contextlib import ExitStack
from pathlib import Path
import re


def available_lengths(directory):
    lengths = []
    for path in Path(directory).glob('database*mers.kmer_distrib'):
        match = re.fullmatch(r'database([1-9][0-9]*)mers\.kmer_distrib', path.name)
        if match and path.is_file() and path.stat().st_size > 0:
            lengths.append(int(match.group(1)))
    if not lengths:
        raise ValueError('No nonempty Bracken length distributions found in '+str(directory))
    return sorted(set(lengths))


def open_fastq(path):
    with open(str(path), 'rb') as stream:
        compressed = stream.read(2) == b'\x1f\x8b'
    return gzip.open(str(path), 'rb') if compressed else open(str(path), 'rb')


def read_record(stream, path):
    header = stream.readline()
    if not header:
        return None
    sequence = stream.readline().rstrip(b'\r\n')
    plus = stream.readline()
    quality = stream.readline().rstrip(b'\r\n')
    if not header.startswith(b'@') or not plus.startswith(b'+') or not sequence or len(sequence) != len(quality):
        raise ValueError('Malformed four-line FASTQ record in '+str(path))
    return len(sequence)


def estimate_length(paths, limit=10000):
    """Read at most limit records per mate; prefix sample, not a random sample."""
    if limit < 1 or len(paths) not in (1, 2):
        raise ValueError('Expected one/two FASTQs and a positive sampling limit')
    total_bases, units = 0, 0
    with ExitStack() as stack:
        streams = [stack.enter_context(open_fastq(path)) for path in paths]
        for _ in range(limit):
            lengths = [read_record(stream, path) for stream, path in zip(streams, paths)]
            if all(length is None for length in lengths):
                break
            if any(length is None for length in lengths):
                raise ValueError('Paired FASTQs have different record counts within the sampled prefix')
            total_bases += sum(lengths)
            units += 1
    if units == 0:
        raise ValueError('Cannot estimate read length from empty FASTQ input')
    return {'estimated_mean_bp': total_bases / (units * len(paths)),
            'sampled_units': units, 'sampled_reads': units * len(paths),
            'sampling_unit': 'read_pairs' if len(paths) == 2 else 'reads',
            'sampling_limit': limit, 'method': 'fastq_prefix'}


def choose_length(paths, lengths, override=None, limit=10000):
    if override is not None:
        if override not in lengths:
            raise ValueError('Requested Bracken read length {} is unavailable; available: {}'.format(
                override, ', '.join(map(str, lengths))))
        return {'selected_read_length': override, 'method': 'manual',
                'estimated_mean_bp': None, 'sampled_units': 0, 'sampled_reads': 0}
    result = estimate_length(paths, limit)
    mean = result['estimated_mean_bp']
    # Deterministic tie: choose the smaller available length.
    result['selected_read_length'] = min(lengths, key=lambda n: (abs(n - mean), n))
    result['outside_available_range'] = mean < min(lengths) or mean > max(lengths)
    return result
