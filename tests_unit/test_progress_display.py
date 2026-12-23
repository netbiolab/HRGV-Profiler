import io
import json
import gzip
import hashlib
import logging
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hrgv_profiler.utils.progress_display import ProgressDisplay, HideLiveCheckpoints
from hrgv_profiler import cli as h


class Terminal(io.StringIO):
    def isatty(self): return True


class ProgressTests(unittest.TestCase):
    def logger(self, stream):
        log=logging.Logger('test',level=logging.INFO)
        console=logging.StreamHandler(stream);console.addFilter(HideLiveCheckpoints());log.addHandler(console)
        saved=io.StringIO();log.addHandler(logging.StreamHandler(saved))
        return log,saved

    def test_live_line_and_plain_log(self):
        terminal=Terminal();log,saved=self.logger(terminal)
        with patch.dict('os.environ',{'TERM':'xterm'}):
            with ProgressDisplay(log,'Download',total=100,stream=terminal,refresh=100,checkpoint=0) as p:
                p.update(20);p.render()
                p.update(50);p.render()
                p.update(100)
        self.assertIn('\r',terminal.getvalue())
        self.assertEqual(terminal.getvalue().count('\n'),2) # start/end only
        self.assertNotIn('\r',saved.getvalue())
        self.assertIn('100.0%',saved.getvalue())
        self.assertNotIn('\x1b',saved.getvalue())

    def test_redirected_output_is_sparse(self):
        stream=io.StringIO();log,saved=self.logger(stream)
        with ProgressDisplay(log,'Download',total=100,stream=stream) as p:
            for n in range(101): p.update(n)
        self.assertNotIn('\r',stream.getvalue())
        self.assertEqual(stream.getvalue().count('\n'),2)

    def test_error_and_spinner_cleanup(self):
        stream=Terminal();log,saved=self.logger(stream)
        with patch.dict('os.environ',{'TERM':'xterm'}):
            with self.assertRaises(ValueError):
                with ProgressDisplay(log,'Checksum',stream=stream,refresh=0.001) as p:
                    raise ValueError('broken')
        self.assertFalse(p.thread.is_alive())
        self.assertIn('failed',saved.getvalue())

    def test_quiet_disables_animation(self):
        stream=Terminal();log,saved=self.logger(stream)
        with ProgressDisplay(log,'Download',total=10,stream=stream,quiet=True) as p:
            self.assertFalse(p.live);p.update(10)
        self.assertNotIn('\r',stream.getvalue())

    def test_mock_download_and_integrity(self):
        payload=b'abc'*1000
        record={'files':[{'key':h.DATABASES['repr_votus'],'size':len(payload),'checksum':'md5:'+hashlib.md5(payload).hexdigest()}]}
        def fetch(url,timeout=60):
            return io.BytesIO(json.dumps(record).encode() if '/api/' in url else payload)
        with tempfile.TemporaryDirectory() as tmp:
            args=h.build_parser().parse_args(['download-db','--db','repr_votus','--db-dir',tmp,'--quiet'])
            log,saved=self.logger(io.StringIO())
            with patch.object(h.urllib.request,'urlopen',side_effect=fetch):
                h.download(args,log)
            dest=Path(tmp)/'repr_votus'/h.DATABASES['repr_votus']
            self.assertEqual(dest.read_bytes(),payload)
            text=(dest.parent/'hrgv-profiler.log').read_text()
            self.assertIn('Download verified',text)
            self.assertNotIn('\r',text)
            for handler in log.handlers: handler.close()

if __name__=='__main__': unittest.main()
