"""Stream generated benchmark inputs directly into BGZF files."""

from contextlib import contextmanager
import subprocess


@contextmanager
def bgzf_writer(path):
    """Yield bgzip's input stream and check that compression succeeds."""
    with path.open("wb") as dst, subprocess.Popen(
        ["bgzip", "-@", "4", "-c"], stdin=subprocess.PIPE, stdout=dst
    ) as proc:
        with proc.stdin as out:
            yield out
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, proc.args)
