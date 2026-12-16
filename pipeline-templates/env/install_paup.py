#!/usr/bin/env python3
"""Install the checksum-pinned official Linux PAUP binary without changing Python."""
import argparse
import gzip
import hashlib
from pathlib import Path
import os
import tempfile
import urllib.request

URL = 'https://phylosolutions.com/paup-test/paup4a168_centos64.gz'
ARCHIVE_SHA256 = 'e35759b3096b210d397f5cc9cc877bf032a63dfd101f549fadec73bc2014c6af'
BINARY_SHA256 = 'a51904b2d9342347e370a8bce1c4a67c4a863a245f68dd06cbd658637fd2f7f0'


def install(prefix):
    if os.name != 'posix':
        raise ValueError('This installer targets Linux x86-64 only')
    target = prefix.resolve(strict=True)/'bin/paup'
    if target.exists():
        if hashlib.sha256(target.read_bytes()).hexdigest() != BINARY_SHA256:
            raise ValueError('Existing PAUP differs, refusing overwrite')
        return target
    with urllib.request.urlopen(URL, timeout=120) as response:
        archive = response.read()
    if hashlib.sha256(archive).hexdigest() != ARCHIVE_SHA256:
        raise ValueError('Official download changed, review release before installing')
    binary = gzip.decompress(archive)
    if hashlib.sha256(binary).hexdigest() != BINARY_SHA256:
        raise ValueError('Binary checksum differs')
    target.parent.mkdir(exist_ok=True)
    fd, name = tempfile.mkstemp(prefix='.paup-', dir=target.parent)
    tmp = Path(name)
    try:
        with os.fdopen(fd, 'wb') as stream:
            stream.write(binary)
        tmp.chmod(0o755)
        # Hard link gives atomic creation and refuses a concurrent overwrite.
        os.link(tmp, target)
    finally:
        tmp.unlink(missing_ok=True)
    return target


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prefix', type=Path, required=True)
    args = parser.parse_args()
    print(install(args.prefix))
