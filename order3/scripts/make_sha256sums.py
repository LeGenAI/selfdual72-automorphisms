#!/usr/bin/env python3
"""Write SHA256SUMS of this folder.

usage (from any directory):  python3 -I scripts/make_sha256sums.py

The list has the files of data/, scripts/, src/ and tools/ and the top-level files named in TOP, one line
"sha256  path" per file, sorted by path.  verify_outputs.py checks every listed file and reports files of the four
subfolders that are not listed.  Run this script after a change to a listed file.
"""
import hashlib
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUBDIRS = ('data', 'scripts', 'src', 'tools')
TOP = ('LARGE_DATA.md', 'Makefile', 'README.md', 'large_data.sha256', 'quick_checks.py', 'run_quick_checks.sh',
       'verify_outputs.py')


def listed_paths():
    out = [t for t in TOP if os.path.isfile(os.path.join(HERE, t))]
    for sub in SUBDIRS:
        for root, dirs, files in os.walk(os.path.join(HERE, sub)):
            dirs[:] = [d for d in dirs if d != '__pycache__']
            for f in files:
                if f != '.DS_Store' and not f.endswith('.pyc'):
                    out.append(os.path.relpath(os.path.join(root, f), HERE))
    return sorted(out)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main():
    paths = listed_paths()
    with open(os.path.join(HERE, 'SHA256SUMS'), 'w') as f:
        for p in paths:
            f.write(f'{sha256_file(os.path.join(HERE, p))}  {p}\n')
    print(f'SHA256SUMS: {len(paths)} files')


if __name__ == '__main__':
    main()
