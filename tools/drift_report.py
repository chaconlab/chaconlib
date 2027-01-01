#!/usr/bin/env python3
"""Report shared source files whose copies have diverged across the chaconlab repos.

Run from the directory that contains the repositories (here: chaconlab/). Prints one
line per file that exists in two or more repos, then a total. A file is DRIFT when any
two copies of it differ, not just the most recent: several repos keep the same base
name twice (for example two timer.h), and comparing one picked copy per repo
would depend on directory walk order. Exits 1 when there is at least one diverged
file, 0 when there is none, so it can run in CI. With --all the identical files are
printed too (they are by default); --drift-only restricts the output to DRIFT lines.
"""
import argparse
import collections
import hashlib
import os
import sys

# Every git repository next to this one, except the frozen sbg tree, the
# repositories this project does not touch, and the ones already merged elsewhere.
SKIP = {'sbg', 'PiFold2', 'KORP-PL', 'IMORPH', 'ilmode', 'excluded'}
REPOS = sorted(d for d in os.listdir('.') if os.path.isdir(os.path.join(d, '.git')) and d not in SKIP)
EXT = ('.cpp', '.h', '.c', '.hpp', '.cc')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--drift-only', action='store_true',
                    help='print only the diverged files')
    args = ap.parse_args()

    # by[basename][repo] -> sorted list of sha256 over EVERY copy in that repo,
    # so a repo that keeps the same name twice cannot hide behind walk order
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for repo in REPOS:
        if not os.path.isdir(repo):
            print('warning: no such directory %s/ (run from chaconlab/)' % repo, file=sys.stderr)
            continue
        for dp, dn, fn in os.walk(repo):
            if '.git' in dp.split(os.sep):
                continue
            for f in fn:
                if not f.endswith(EXT):
                    continue
                with open(os.path.join(dp, f), 'rb') as fh:
                    by[f][repo].append(hashlib.sha256(fh.read()).hexdigest())

    shared = {f: v for f, v in by.items() if len(v) > 1}
    div = {f for f, v in shared.items() if len({h for hs in v.values() for h in hs}) > 1}

    for f in sorted(shared):
        if f not in div and args.drift_only:
            continue
        v = shared[f]
        copies = sum(len(hs) for hs in v.values())
        tag = 'DRIFT' if f in div else 'same '
        print('%s %-28s %2d copies  %s' % (tag, f, copies, ', '.join(sorted(v))))

    print()
    print('%d shared names, %d with at least two copies' % (len(shared), len(div)))
    if div:
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
