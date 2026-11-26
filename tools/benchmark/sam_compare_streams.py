"""Disk-bounded exact SAM ordering for comparison, outside timed aligner runs."""
from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def sam_header(path, mode='sq'):
    header=[]
    with Path(path).open('rb') as source:
        for line in source:
            if not line.startswith(b'@'):break
            if mode=='all' or (mode=='sq' and line.startswith(b'@SQ\t')):
                header.append(line.rstrip(b'\n'))
    return header


def gnu_sort():
    for name in ('gnusort','gsort','sort'):
        executable=shutil.which(name)
        if executable and 'GNU coreutils' in subprocess.check_output([executable,'--version'],text=True):
            return executable
    raise RuntimeError('Exact unordered SAM comparison requires GNU sort')


@contextmanager
def sorted_sam_records(path):
    """Yield a byte-record iterator; preserve all fields and duplicate multiplicity.

    Temporary runs are compressed on the SAM filesystem, never loaded as a
    Python list. The caller must exit the context even on an early mismatch.
    """
    path=Path(path).resolve(strict=True)
    executable=gnu_sort();zstd=shutil.which('zstd')
    if not zstd:raise RuntimeError('Exact unordered SAM comparison requires zstd')
    with tempfile.TemporaryDirectory(prefix='.sam-compare-',dir=path.parent) as temporary:
        directory=Path(temporary);wrapper=directory/'compress'
        wrapper.write_text('#!/usr/bin/env python3\nimport os,sys\n'
                           f'os.execv({zstd!r},[{zstd!r},"-q","-1","-T1","-c",*sys.argv[1:]])\n')
        wrapper.chmod(0o700)
        with (directory/'stderr').open('w+b') as error:
            proc=subprocess.Popen([executable,'--parallel=4','--buffer-size=1048576K',
                '--compress-program='+str(wrapper),'--temporary-directory='+temporary,str(path)],
                stdout=subprocess.PIPE,stderr=error,env={**os.environ,'LC_ALL':'C'})
            def records():
                for line in proc.stdout:
                    if line.startswith(b'@'):continue
                    if line.count(b'\t')<10:raise ValueError('Malformed SAM record in '+str(path))
                    yield line.rstrip(b'\n')
                if proc.wait():
                    error.seek(0)
                    raise RuntimeError('SAM external sort failed: '+error.read().decode(errors='replace'))
            try:yield records()
            finally:
                proc.stdout.close()
                if proc.poll() is None:
                    proc.terminate()
                    try:proc.wait(timeout=10)
                    except subprocess.TimeoutExpired:proc.kill();proc.wait()
