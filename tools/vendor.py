#!/usr/bin/env python3
"""Copy a third-party release into third_party/<name>/: download the release tarball, check
its SHA256, and extract only the paths listed below. The directory is replaced as a whole, so
a re-run reproduces it byte for byte and an update is a normal diff.

    python3 tools/vendor.py tclap            # re-create third_party/tclap at the pinned version
    python3 tools/vendor.py gemmi            # same for gemmi
    python3 tools/vendor.py xdrfile          # same for xdrfile
    python3 tools/vendor.py gemmi 0.7.6 <sha256>   # move gemmi to another release

After moving to another release, write its version and hash in VENDORED below (the script
prints them), then build and run the golden tests of the programs that use it.
tools/check_updates.py reports newer upstream releases.
"""
import hashlib
import io
import pathlib
import shutil
import sys
import tarfile
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
THIRD_PARTY = ROOT / 'third_party'

# name: version, sha256 of the release tarball, tarball URL ({v} = version), paths kept
# (relative to the top directory of the tarball; a directory keeps everything under it) and
# file names dropped from them (upstream build files: chaconlib builds only with CMake).
VENDORED = {
    'tclap': {
        # 1.6 needs C++20 (std::format); chacon::cli asks for it (CMakeLists.txt).
        'version': '1.6.0',
        'sha256': '2ed4bb7655cb4feb7a0432311f1194875bf2d61d6624bf3e513fa101cb0bcb10',
        'url': 'https://downloads.sourceforge.net/project/tclap/v{v}/tclap-{v}.tar.gz',
        'keep': ['include/tclap', 'COPYING', 'AUTHORS', 'README', 'NEWS'],
        'drop': ['Makefile.am', 'Makefile.in', 'CMakeLists.txt'],
    },
    'gemmi': {
        'version': '0.7.5',
        'sha256': '9e2a8a51e62c69bf43f62aadf527ca4312860de8a36c12a8747d3e8ae556f0b3',
        'url': 'https://github.com/project-gemmi/gemmi/archive/refs/tags/v{v}.tar.gz',
        # include/ and src/ are the C++ library (gemmi::gemmi_cpp upstream). Of its own
        # third_party/, the library uses only sajson.h (json.cpp), stb_sprintf.h (sprintf.cpp)
        # and zlib (gz.cpp, when the system has no zlib); the rest serves its tools and tests.
        'keep': ['include', 'src', 'third_party/sajson.h', 'third_party/stb_sprintf.h',
                 'third_party/zlib', 'LICENSE.txt', 'README.md'],
    },
    'xdrfile': {
        'version': '1.1.4',
        'sha256': 'e3c587c5ff24441a092fe2f3bc1dc03667bf126558f437161e779bfbcce48022',
        'url': 'https://ftp.gromacs.org/pub/contrib/xdrfile-{v}.tar.gz',
        # The XDR layer with the coordinate compression; the .xtc frames are in src/libxtc.
        'keep': ['include/xdrfile.h', 'src/xdrfile.c', 'COPYING', 'AUTHORS', 'README'],
    },
}


def fetch(url, sha256):
    with urllib.request.urlopen(url, timeout=120) as r:
        data = r.read()
    got = hashlib.sha256(data).hexdigest()
    if got != sha256:
        sys.exit(f'{url}: sha256 {got}, expected {sha256}')
    return data


def extract(data, keep, dest, drop=()):
    with tarfile.open(fileobj=io.BytesIO(data), mode='r:gz') as tar:
        members = [m for m in tar.getmembers() if m.isfile()]
        top = members[0].name.split('/')[0]
        kept = 0
        for m in members:
            rel = m.name[len(top) + 1:]
            if not any(rel == k or rel.startswith(k + '/') for k in keep):
                continue
            if pathlib.PurePosixPath(rel).name in drop:
                continue
            if rel.startswith('/') or '..' in pathlib.PurePosixPath(rel).parts:
                sys.exit(f'refusing unsafe path in tarball: {m.name}')
            out = dest / rel
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(tar.extractfile(m).read())
            out.chmod(0o644)
            kept += 1
    missing = [k for k in keep if not (dest / k).exists()]
    if missing:
        sys.exit(f'not in the tarball: {missing}')
    return kept


def main():
    if len(sys.argv) not in (2, 4) or sys.argv[1] not in VENDORED:
        sys.exit(__doc__)
    name = sys.argv[1]
    spec = dict(VENDORED[name])
    if len(sys.argv) == 4:
        spec['version'], spec['sha256'] = sys.argv[2], sys.argv[3]
    url = spec['url'].format(v=spec['version'])
    data = fetch(url, spec['sha256'])

    dest = THIRD_PARTY / name
    tmp = THIRD_PARTY / f'.{name}.new'
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    kept = extract(data, spec['keep'], tmp, spec.get('drop', ()))
    shutil.rmtree(dest, ignore_errors=True)
    tmp.rename(dest)
    print(f'third_party/{name}: {name} {spec["version"]}, {kept} files from {url}')
    if spec['version'] != VENDORED[name]['version']:
        print(f"  now write in VENDORED['{name}']: 'version': '{spec['version']}', "
              f"'sha256': '{spec['sha256']}'")


if __name__ == '__main__':
    main()
