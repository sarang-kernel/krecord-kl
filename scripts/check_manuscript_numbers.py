#!/usr/bin/env python
"""Check that the numbers in the corrected manuscript are the library's numbers.

Usage::

    python scripts/check_manuscript_numbers.py

Checks, each of which must pass (exit status 1 otherwise):

1. ``scripts/manuscript_numbers.py``, run into a temporary directory, reproduces
   ``manuscript/corrected/numbers.tex`` and ``numbers_full.csv`` byte for byte.
2. Every ``\val{key}`` used in ``manuscript/corrected/corrected.tex`` is defined in
   ``numbers.tex``, and every defined key is used.
3. The body of ``corrected.tex`` (between ``\begin{document}`` and the bibliography,
   comments removed) contains no hard-coded decimal number: every printed value
   goes through ``\val``.
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MS = ROOT / "manuscript" / "corrected"
GENERATED = ("numbers.tex", "numbers_full.csv")


def check_reproducible():
    problems = []
    with tempfile.TemporaryDirectory() as tmp:
        proc = subprocess.run([sys.executable, str(ROOT / "scripts" / "manuscript_numbers.py"), "--out-dir", tmp],
                              capture_output=True, text=True)
        if proc.returncode != 0:
            return [f"manuscript_numbers.py failed:\n{proc.stdout}\n{proc.stderr}"]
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
    tex = (MS / "corrected.tex").read_text(encoding="utf-8")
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
    body = re.sub(r"\\(label|ref|eqref|citet|citep|cite)\{[^}]*\}", "", body)  # keys such as ex:5.1
    body = re.sub(r"\\vspace\{[^}]*\}", "", body)
    literals = re.findall(r"(?<![\w.])\d*\.\d+", body)
    if literals:
        problems.append(f"hard-coded decimal numbers in the manuscript body: {literals}")
    return problems, len(set(used)), len(defined)


def main():
    problems = check_reproducible()
    p2, n_used, n_defined = check_keys_and_literals()
    problems += p2
    if problems:
        print("FAIL")
        for p in problems:
            print("-", p)
        return 1
    print(f"OK: numbers.tex and numbers_full.csv reproduce byte for byte; "
          f"{n_used} keys used, {n_defined} defined; no hard-coded decimals in the body")
    return 0


if __name__ == "__main__":
    sys.exit(main())
