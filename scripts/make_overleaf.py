#!/usr/bin/env python
r"""Build the Overleaf bundle of the revised manuscript.

Usage::

    python scripts/make_overleaf.py           # writes manuscript/revised (to-submit)/krecord-kl-paper-overleaf.zip
    python scripts/make_overleaf.py --check   # exit 1 if the bundle differs from the current files

The bundle holds the paper ``revised.tex`` and its supplementary material ``supplement.tex``, exactly
the files they read (``numbers.tex``, the figures named in their ``\includegraphics`` commands and
the label files ``revised-xref.aux`` and ``supplement-xref.aux`` named in their ``\externaldocument``
commands, written by ``scripts/manuscript_xref.py``), and a ``README.txt`` (the text of
``OVERLEAF.md``). Upload it on Overleaf with New Project, Upload Project; each document compiles
on its own with the default pdfLaTeX (choose it under Menu, Main document).
Entries are sorted and carry a fixed time stamp, so two runs give byte-identical files.
"""
from __future__ import annotations

import argparse
import re
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "manuscript" / "revised (to-submit)"
OUT = SRC / "krecord-kl-paper-overleaf.zip"
README = SRC / "OVERLEAF.md"
DOCS = ("revised.tex", "supplement.tex")
STAMP = (2026, 12, 8, 0, 0, 0)


def members():
    """{name in the zip: bytes} for the files of the paper and its supplement, and the README."""
    out = {}
    for doc in DOCS:
        tex = (SRC / doc).read_text(encoding="utf-8")
        names = [doc]
        names += re.findall(r"\\input\{([^}]+)\}", tex)
        names += re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
        names += [n + ".aux" for n in re.findall(r"^\\externaldocument\{([^}]+)\}", tex, re.M)]
        for n in names:
            p = SRC / n
            if not p.is_file():
                raise FileNotFoundError(f"{doc} needs {n}, which is not in {SRC}")
            out[n] = p.read_bytes()
    out["README.txt"] = README.read_bytes()
    return out


def write(path=OUT):
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for name, data in sorted(members().items()):
            info = zipfile.ZipInfo(name, date_time=STAMP)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, data)
    return path


def check(path=OUT):
    """List of differences between the bundle and the current files (empty when current)."""
    want = members()
    if not path.is_file():
        return [f"{path.name} is missing"]
    with zipfile.ZipFile(path) as z:
        have = {n: z.read(n) for n in z.namelist()}
    diffs = [f"missing from the bundle: {n}" for n in sorted(set(want) - set(have))]
    diffs += [f"not a file of the paper: {n}" for n in sorted(set(have) - set(want))]
    diffs += [f"out of date: {n}" for n in sorted(set(want) & set(have)) if want[n] != have[n]]
    return diffs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="compare the bundle with the current files")
    args = ap.parse_args(argv)
    if args.check:
        diffs = check()
        print("\n".join(diffs) if diffs else f"OK: {OUT.name} matches the current files")
        return 1 if diffs else 0
    print(f"wrote {write()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
