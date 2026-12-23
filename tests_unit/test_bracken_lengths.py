import gzip
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hrgv_profiler.utils.bracken_lengths import available_lengths, choose_length, estimate_length


def record(length):
    return b'@r\n'+b'A'*length+b'\n+\n'+b'I'*length+b'\n'


class LengthTests(unittest.TestCase):
    def test_bounded_sampling_and_gzip_magic(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp)/'plain', Path(tmp)/'gzip_without_extension'
            a.write_bytes(record(80)*3+b'invalid beyond limit')
            with gzip.open(str(b), 'wb') as f:
                f.write(record(100)*3+b'invalid beyond limit')
            result=choose_length([a,b], [80,100], limit=3)
            self.assertEqual(result['estimated_mean_bp'],90)
            self.assertEqual(result['sampled_reads'],6)
            self.assertEqual(result['selected_read_length'],80)

    def test_short_single_input_and_nonuniform_lengths(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'read';p.write_bytes(record(75)+record(105))
            r=choose_length([p], [50,90,125])
            self.assertEqual(r['sampled_units'],2)
            self.assertEqual(r['selected_read_length'],90)

    def test_override_skips_fastq(self):
        with patch('hrgv_profiler.utils.bracken_lengths.estimate_length',side_effect=AssertionError('must not sample')):
            self.assertEqual(choose_length([], [90,100], override=100)['method'],'manual')
            with self.assertRaises(ValueError): choose_length([], [90,100],override=125)

    def test_discovery_ignores_invalid_or_empty_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            (d/'database100mers.kmer_distrib').write_bytes(b'data')
            (d/'database90mers.kmer_distrib').touch()
            (d/'databasejunkmers.kmer_distrib').write_bytes(b'data')
            self.assertEqual(available_lengths(d),[100])

    def test_empty_truncated_and_mismatched_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            a,b=Path(tmp)/'a',Path(tmp)/'b'
            a.touch()
            with self.assertRaises(ValueError): estimate_length([a])
            a.write_bytes(b'@r\nAC\n+\nI\n')
            with self.assertRaises(ValueError): estimate_length([a])
            a.write_bytes(record(90));b.write_bytes(record(90)*2)
            with self.assertRaises(ValueError): estimate_length([a,b])

if __name__=='__main__': unittest.main()
