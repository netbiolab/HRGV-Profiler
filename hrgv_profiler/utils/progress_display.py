"""Single-line terminal progress with sparse, plain-text log checkpoints."""
import logging
import os
import shutil
import sys
import threading
import time


def duration(seconds):
    if seconds is None:
        return '--:--:--'
    hours, remainder = divmod(max(0, int(seconds)), 3600)
    minutes, seconds = divmod(remainder, 60)
    return '{:02d}:{:02d}:{:02d}'.format(hours, minutes, seconds)


class ProgressDisplay:
    def __init__(self, logger, label, total=None, quiet=False, stream=None,
                 refresh=0.2, checkpoint=60):
        self.logger, self.label, self.total = logger, label, total
        self.stream = sys.stderr if stream is None else stream
        self.live = (not quiet and self.stream.isatty()
                     and os.environ.get('TERM') != 'dumb')
        self.refresh, self.checkpoint = refresh, checkpoint
        self.done = 0
        self.started = self.last_checkpoint = time.monotonic()
        self.stop = threading.Event()
        self.thread = None
        self.width = 0
        self.frame = 0

    def message(self):
        elapsed = max(0, time.monotonic() - self.started)
        if self.total is None:
            position = self.frame % 14
            bar = ' ' * position + '==>' + ' ' * (13 - position)
            return '{} [{}] Elapsed {}'.format(self.label, bar, duration(elapsed))
        ratio = min(1.0, self.done / self.total) if self.total else 0.0
        filled = int(ratio * 14)
        bar = '=' * filled + ('>' if filled < 14 else '')
        bar = bar.ljust(14, '.')
        speed = self.done / elapsed if elapsed > 0 else 0
        eta = max(0, self.total - self.done) / speed if speed else None
        return '{} [{}] {:5.1f}% {:.2f}/{:.2f} GiB {:.2f} MiB/s avg ETA {}'.format(
            self.label, bar, ratio * 100, self.done / 1024**3,
            self.total / 1024**3, speed / 1024**2, duration(eta))

    def render(self):
        # Keep a spare column to avoid automatic wrapping at the terminal edge.
        columns = shutil.get_terminal_size(fallback=(100, 24)).columns
        text = self.message()[:max(1, columns - 1)]
        self.stream.write('\r' + ' ' * min(self.width, max(1, columns-1)) + '\r' + text)
        self.stream.flush()
        self.width = len(text)
        self.frame += 1

    def animate(self):
        while not self.stop.wait(self.refresh):
            self.render()

    def __enter__(self):
        self.started = self.last_checkpoint = time.monotonic()
        self.logger.info('%s started', self.label)
        if self.live:
            self.render()
            self.thread = threading.Thread(target=self.animate, daemon=True)
            self.thread.start()
        return self

    def update(self, done):
        self.done = done
        now = time.monotonic()
        if now - self.last_checkpoint >= self.checkpoint:
            # Live progress replaces the console copy; the file still gets it.
            self.logger.info(self.message(), extra={'progress_live': self.live})
            self.last_checkpoint = now

    def __exit__(self, exc_type, exc, tb):
        self.stop.set()
        if self.thread:
            self.thread.join()
        if self.live:
            self.stream.write('\r' + ' ' * self.width + '\r')
            self.stream.flush()
        elapsed = duration(time.monotonic() - self.started)
        if exc_type is None:
            self.logger.info('%s completed | %s | Elapsed %s', self.label,
                             self.message() if self.total is not None else 'done', elapsed)
        elif exc_type is KeyboardInterrupt:
            self.logger.warning('%s interrupted | Elapsed %s', self.label, elapsed)
        else:
            self.logger.error('%s failed | Elapsed %s', self.label, elapsed)
        return False


class HideLiveCheckpoints(logging.Filter):
    def filter(self, record):
        return not getattr(record, 'progress_live', False)
