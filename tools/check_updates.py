#!/usr/bin/env python3
"""Compare the versions pinned in cmake/Dependencies.cmake with the newest stable
release upstream. For a newer one, print the lines to write in that file.

Exits 1 when an update is available, 0 when everything is current, 2 when a version
could not be checked. It changes nothing: after an update, run the golden tests.
"""
import hashlib
import pathlib
import re
import subprocess
import sys
import urllib.request

DEPS = pathlib.Path(__file__).resolve().parent.parent / 'cmake' / 'Dependencies.cmake'

# name: (git repository, pattern of a stable release tag, release tarball)
UPSTREAM = {
    'TCLAP': ('https://git.code.sf.net/p/tclap/code', r'v?(\d+\.\d+\.\d+)',
              'https://downloads.sourceforge.net/project/tclap/tclap-{}.tar.gz'),
}


def as_tuple(version):
    return tuple(int(x) for x in version.split('.'))


def latest(repo, pattern):
    out = subprocess.run(['git', 'ls-remote', '--tags', '--refs', repo],
                         capture_output=True, text=True, check=True, timeout=60).stdout
    tags = (re.fullmatch(pattern, line.split('refs/tags/')[1]) for line in out.splitlines())
    return max((m.group(1) for m in tags if m), key=as_tuple)


def main():
    status = 0
    pins = dict(re.findall(r'set\(CHACONLIB_(\w+)_VERSION (\S+)\)', DEPS.read_text()))
    for name, pinned in pins.items():
        try:
            repo, pattern, url = UPSTREAM[name]
            new = latest(repo, pattern)
            if as_tuple(new) <= as_tuple(pinned):
                print(f'{name} {pinned}: current')
                continue
            with urllib.request.urlopen(url.format(new), timeout=60) as r:
                sha = hashlib.sha256(r.read()).hexdigest()
        except (KeyError, ValueError, OSError, subprocess.SubprocessError) as e:
            print(f'{name} {pinned}: not checked ({e!r})', file=sys.stderr)
            status = 2
            continue
        print(f'{name} {pinned}: {new} is available\n'
              f'  set(CHACONLIB_{name}_VERSION {new})\n  set(CHACONLIB_{name}_SHA256 {sha})')
        status = status or 1
    return status


if __name__ == '__main__':
    sys.exit(main())
