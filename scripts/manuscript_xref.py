#!/usr/bin/env python
"""Write the cross-reference files of the revised paper and its supplementary material.

Usage::

    python scripts/manuscript_xref.py [--check]

``revised.tex`` refers to sections, results, tables and figures of ``supplement.tex`` and the
other way round, through the package ``xr``. Each document reads the labels of the other from a
small file, ``revised-xref.aux`` or ``supplement-xref.aux``, which holds the ``\newlabel`` lines of
that document's own ``.aux`` file. The two files are committed and go into the Overleaf bundle,
so either document compiles on its own. Build order (see ``manuscript/revised (to-submit)/BUILD.md``):
compile both documents twice, run this script, compile both twice again, and run it with
``--check``, which fails if a label file differs from what the current ``.aux`` files give.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

MS = Path(__file__).resolve().parents[1] / "manuscript" / "revised (to-submit)"
DOCS = ("revised", "supplement")


def labels(doc):
    aux = MS / f"{doc}.aux"
    if not aux.exists():
        raise SystemExit(f"{aux} is missing: compile {doc}.tex first")
    lines = [ln for ln in aux.read_text(encoding="utf-8").splitlines() if ln.startswith("\\newlabel{")]
    return "% Labels of " + doc + ".tex, written by scripts/manuscript_xref.py. Do not edit.\n" + "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="compare the label files with the .aux files; write nothing")
    a = ap.parse_args(argv)
    stale = []
    for doc in DOCS:
        want = labels(doc)
        path = MS / f"{doc}-xref.aux"
        if a.check:
            if not path.exists() or path.read_text(encoding="utf-8") != want:
                stale.append(path.name)
        else:
            path.write_bytes(want.encode("utf-8"))
    if a.check:
        print("OK: label files are current" if not stale else f"STALE: {stale}")
        return 1 if stale else 0
    print("wrote", ", ".join(f"{d}-xref.aux" for d in DOCS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
