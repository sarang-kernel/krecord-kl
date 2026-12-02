#!/usr/bin/env python
"""Check that the numbers in a manuscript are the generated numbers.

Usage::

    python scripts/check_manuscript_numbers.py [--target corrected|revised]

``corrected`` (the default) checks ``manuscript/corrected/corrected.tex`` against
``scripts/manuscript_numbers.py``; ``revised`` checks ``manuscript/revised/revised.tex``
against ``scripts/revision_numbers.py``.

Checks, each of which must pass (exit status 1 otherwise):

1. The generator, run into a temporary directory, reproduces ``numbers.tex`` and
   ``numbers_full.csv`` of the target byte for byte.
2. Every ``\val{key}`` used in the manuscript is defined in ``numbers.tex``, and every
   defined key is used.
3. The body of the manuscript (between ``\begin{document}`` and the bibliography,
   comments removed) contains no hard-coded decimal number: every printed value
   goes through ``\val``.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGETS = {
    "corrected": (ROOT / "manuscript" / "corrected", "corrected.tex", "manuscript_numbers.py"),
    "revised": (ROOT / "manuscript" / "revised", "revised.tex", "revision_numbers.py"),
}
MS, TEX, GENERATOR = TARGETS["corrected"]
GENERATED = ("numbers.tex", "numbers_full.csv")


def check_reproducible():
    problems = []
    with tempfile.TemporaryDirectory() as tmp:
        proc = subprocess.run([sys.executable, str(ROOT / "scripts" / GENERATOR), "--out-dir", tmp],
                              capture_output=True, text=True)
        if proc.returncode != 0:
            return [f"{GENERATOR} failed:\n{proc.stdout}\n{proc.stderr}"]
        for name in GENERATED:
            new = (Path(tmp) / name).read_bytes()
            old_path = MS / name
            if not old_path.exists():
                problems.append(f"{old_path} is missing")
            elif old_path.read_bytes() != new:
                old_lines = old_path.read_text(encoding="utf-8").splitlines()
                new_lines = new.decode("utf-8").splitlines()
                diff = [f"  - {a}\n  + {b}" for a, b in zip(old_lines, new_lines) if a != b][:10]
                problems.append(f"{name} would change on regeneration:\n" + "\n".join(diff))
    return problems


def strip_comments(text):
    return "\n".join(re.sub(r"(?<!\\)%.*$", "", line) for line in text.splitlines())


def check_keys_and_literals():
    problems = []
    tex = (MS / TEX).read_text(encoding="utf-8")
    defined = re.findall(r"\\setval\{([^}]+)\}", (MS / "numbers.tex").read_text(encoding="utf-8"))
    used = re.findall(r"\\val\{([^}]+)\}", tex)
    missing = sorted(set(used) - set(defined))
    unused = sorted(set(defined) - set(used))
    if missing:
        problems.append(f"keys used but not defined: {missing}")
    if unused:
        problems.append(f"keys defined but not used: {unused}")
    body = strip_comments(tex)
    body = body.split(r"\begin{document}", 1)[1].split(r"\begin{thebibliography}", 1)[0]
    body = re.sub(r"\\val\{[^}]+\}", "", body)
    body = re.sub(r"\\(label|ref|eqref|citet|citep|cite)(\[[^\]]*\])*\{[^}]*\}", "", body)  # keys such as ex:5.1 and locators such as [Section~6.2.4]
    body = re.sub(r"\\vspace\{[^}]*\}", "", body)
    body = re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", "", body)
    literals = re.findall(r"(?<![\w.])\d*\.\d+", body)
    if literals:
        problems.append(f"hard-coded decimal numbers in the manuscript body: {literals}")
    return problems, len(set(used)), len(defined)


def main(argv=None):
    global MS, TEX, GENERATOR
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--target", choices=sorted(TARGETS), default="corrected")
    MS, TEX, GENERATOR = TARGETS[ap.parse_args(argv).target]
    problems = check_reproducible()
    p2, n_used, n_defined = check_keys_and_literals()
    problems += p2
    if problems:
        print("FAIL")
        for p in problems:
            print("-", p)
        return 1
    print(f"OK ({TEX}): numbers.tex and numbers_full.csv reproduce byte for byte; "
          f"{n_used} keys used, {n_defined} defined; no hard-coded decimals in the body")
    return 0


if __name__ == "__main__":
    sys.exit(main())
