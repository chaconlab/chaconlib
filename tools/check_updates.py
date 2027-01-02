#!/usr/bin/env python3
"""Compare the versions of third_party/ (pinned in tools/vendor.py) with the newest
stable release upstream. For a newer one, print the vendor.py command that moves to it.

Exits 1 when an update is available, 0 when everything is current, 2 when a version
could not be checked. It changes nothing: after an update, run the golden tests.
"""
import hashlib
import pathlib
import re
import subprocess
import sys
import urllib.request

sys.dont_write_bytecode = True  # no tools/__pycache__ in the tree
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from vendor import VENDORED  # noqa: E402

# name: (git repository, pattern of a stable release tag); the tarball URL is in vendor.py
UPSTREAM = {
    'tclap': ('https://git.code.sf.net/p/tclap/code', r'v?(\d+\.\d+\.\d+)'),
    'gemmi': ('https://github.com/project-gemmi/gemmi.git', r'v(\d+\.\d+\.\d+)'),
    'xdrfile': None,  # no repository; 1.1.4 (2014) is the last release GROMACS published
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
    for name, spec in VENDORED.items():
        pinned = spec['version']
        if name in UPSTREAM and UPSTREAM[name] is None:
            print(f'{name} {pinned}: last release, nothing to check')
            continue
        try:
            repo, pattern = UPSTREAM[name]
            new = latest(repo, pattern)
            if as_tuple(new) <= as_tuple(pinned):
                print(f'{name} {pinned}: current')
                continue
            with urllib.request.urlopen(spec['url'].format(v=new), timeout=60) as r:
                sha = hashlib.sha256(r.read()).hexdigest()
        except (KeyError, ValueError, OSError, subprocess.SubprocessError) as e:
            print(f'{name} {pinned}: not checked ({e!r})', file=sys.stderr)
            status = 2
            continue
        print(f'{name} {pinned}: {new} is available\n'
              f'  python3 tools/vendor.py {name} {new} {sha}')
        status = status or 1
    return status


if __name__ == '__main__':
    sys.exit(main())
