#!/usr/bin/env python
"""Check that the numbers in a manuscript are the generated numbers.

Usage::

    python scripts/check_manuscript_numbers.py [--target corrected|revised]

``corrected`` (the default) checks ``manuscript/corrected (record-only)/corrected.tex`` against
``scripts/manuscript_numbers.py``; ``revised`` checks ``manuscript/revised (to-submit)/revised.tex`` and its
supplementary material ``manuscript/revised (to-submit)/supplement.tex``, which share one ``numbers.tex``,
against ``scripts/revision_numbers.py``.

Checks, each of which must pass (exit status 1 otherwise):

1. The generator, run into a temporary directory, reproduces ``numbers.tex`` and
   ``numbers_full.csv`` of the target byte for byte.
2. Every ``\val{key}`` used in the manuscript is defined in ``numbers.tex``, and every
   defined key is used (in at least one file of the target).
3. The body of each file (between ``\begin{document}`` and the bibliography,
   comments removed) contains no hard-coded decimal number: every printed value
   goes through ``\val``.
4. Every integer literal of the body that is not generated is listed, with the reason
   it is not a computed number, in ``integer_literals.csv`` of the target: every
   integer outside mathematics and every integer of 10 or more inside it. Integers
   below 10 inside mathematics (orders, indices, exponents, small constants of a
   formula) are not listed. Each occurrence must match exactly one row (the literal
   and the text just before it), and every row must match exactly as many occurrences
   as its ``count`` column says (1 if empty; the occurrences of all files of the target
   are counted together, so a sentence that appears in both the paper and the supplement
   has count 2),
   so a new number in the text fails the check until it is generated or classified.
   The number words three to twelve outside mathematics are listed the same way (review
   finding O26); "one" and "two" are not read, being ordinary words of the text.
   ``--list-integers`` prints the occurrences with their context.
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
    "corrected": (ROOT / "manuscript" / "corrected (record-only)", ("corrected.tex",), "manuscript_numbers.py"),
    "revised": (ROOT / "manuscript" / "revised (to-submit)", ("revised.tex", "supplement.tex"), "revision_numbers.py"),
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
    defined = re.findall(r"\\setval\{([^}]+)\}", (MS / "numbers.tex").read_text(encoding="utf-8"))
    used = []
    for name in TEX:
        tex = (MS / name).read_text(encoding="utf-8")
        used += re.findall(r"\\val\{([^}]+)\}", tex)
        literals = _decimals(tex)
        if literals:
            problems.append(f"hard-coded decimal numbers in the body of {name}: {literals}")
    missing = sorted(set(used) - set(defined))
    unused = sorted(set(defined) - set(used))
    if missing:
        problems.append(f"keys used but not defined: {missing}")
    if unused:
        problems.append(f"keys defined but not used: {unused}")
    return problems, len(set(used)), len(defined)


def _decimals(tex):
    body = strip_comments(tex)
    body = body.split(r"\begin{document}", 1)[1].split(r"\begin{thebibliography}", 1)[0]
    body = re.sub(r"\\val\{[^}]+\}", "", body)
    body = re.sub(r"\\(label|ref|eqref|citet|citep|cite)(\[[^\]]*\])*\{[^}]*\}", "", body)  # keys such as ex:5.1 and locators such as [Section~6.2.4]
    body = re.sub(r"\\vspace\{[^}]*\}", "", body)
    body = re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", "", body)
    return re.findall(r"(?<![\w.])\d*\.\d+", body)


def _body(tex):
    body = strip_comments(tex)
    body = body.split(r"\begin{document}", 1)[1].split(r"\begin{thebibliography}", 1)[0]
    body = re.sub(r"\\val\{[^}]+\}", "VAL", body)      # a placeholder, so that $\val{x}$ stays inline mathematics
    body = re.sub(r"\\(label|ref|eqref|citet|citep|cite)(\[[^\]]*\])*\{[^}]*\}", "", body)
    body = re.sub(r"\\(vspace|hspace)\{[^}]*\}", "", body)
    body = re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", "", body)
    body = re.sub(r"\\(cmidrule|cline)(\([^)]*\))?\{[^}]*\}", "", body)            # table rules such as {3-5}
    body = re.sub(r"(\\[A-Za-z]+)(\d)", r"\1 \2", body)                         # \ln100 -> \ln 100
    body = re.sub(r"\\setcounter\{[^}]*\}\{[^}]*\}", "", body)
    body = re.sub(r"\\(multicolumn|multirow)\{[^}]*\}", "", body)                # spans such as {3}
    body = re.sub(r"\\begin\{(tabular|tabularx|array)\}(\{[^}]*\})+", "", body)    # column specifications
    return re.sub(r"\s+", " ", body)


def _math_spans(body):
    spans = [m.span() for m in re.finditer(r"\\\[.*?\\\]", body)]
    spans += [m.span() for m in re.finditer(r"\\begin\{(equation|align|gather|multline)\*?\}.*?\\end\{\1\*?\}", body)]
    spans += [m.span() for m in re.finditer(r"(?<!\\)\$\$.*?\$\$", body)]
    rest = re.sub(r"(?<!\\)\$\$.*?\$\$", lambda m: " " * len(m.group()), body)
    spans += [m.span() for m in re.finditer(r"(?<!\\)\$[^$]*\$", rest)]
    return spans


def integer_occurrences(tex):
    """(literal, context) of every integer the rule of check 4 covers; context is the 40 characters
    before the literal."""
    body = _body(tex)
    spans = _math_spans(body)
    out = []
    for m in re.finditer(r"(?<![\w.\\])\d+(?!\w|\.\d)", body):      # an integer before a full stop counts too
        in_math = any(a <= m.start() < b for a, b in spans)
        if in_math and int(m.group()) < 10 and len(m.group()) == 1:
            continue
        out.append((m.group(), body[max(0, m.start() - 40):m.start()]))
    # counts written as words (review finding O26): three to twelve, outside mathematics; "one" and "two"
    # are not read, since they serve as ordinary words throughout ("one sequence", "the two terms")
    for m in re.finditer(r"\b(three|four|five|six|seven|eight|nine|ten|eleven|twelve)\b", body, re.I):
        if not any(a <= m.start() < b for a, b in spans):
            out.append((m.group().lower(), body[max(0, m.start() - 40):m.start()]))
    return out


def check_integers():
    path = MS / "integer_literals.csv"
    occ = [o for name in TEX for o in integer_occurrences((MS / name).read_text(encoding="utf-8"))]
    if not path.exists():
        return [f"{path.name} is missing ({len(occ)} integer literals to classify; run --list-integers)"], len(occ)
    import csv
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    problems, hits = [], [0] * len(rows)
    for lit, ctx in occ:
        match = [i for i, r in enumerate(rows) if r["literal"] == lit and ctx.endswith(r["context"])]
        if len(match) != 1:
            problems.append(f"integer {lit!r} after '...{ctx[-30:]}' matches {len(match)} rows of {path.name}")
        for i in match:
            hits[i] += 1
    for r, h in zip(rows, hits):
        want = int(r.get("count") or 1)
        if h != want:
            problems.append(f"row of {path.name} for {r['literal']!r} after {r['context']!r} matches {h} occurrences, "
                            f"not the {want} it lists")
        if not r.get("reason", "").strip():
            problems.append(f"row of {path.name} has no reason: {r['literal']!r} after {r['context']!r}")
    return problems, len(occ)


def main(argv=None):
    global MS, TEX, GENERATOR
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--target", choices=sorted(TARGETS), default="corrected")
    ap.add_argument("--list-integers", action="store_true", help="print the integer literals check 4 covers")
    args = ap.parse_args(argv)
    MS, TEX, GENERATOR = TARGETS[args.target]
    if args.list_integers:
        for name in TEX:
            for lit, ctx in integer_occurrences((MS / name).read_text(encoding="utf-8")):
                print(f"{name}\t{lit}\t{ctx}")
        return 0
    problems = check_reproducible()
    p2, n_used, n_defined = check_keys_and_literals()
    problems += p2
    p3, n_int = check_integers()
    problems += p3
    if problems:
        print("FAIL")
        for p in problems:
            print("-", p)
        return 1
    print(f"OK ({', '.join(TEX)}): numbers.tex and numbers_full.csv reproduce byte for byte; "
          f"{n_used} keys used, {n_defined} defined; no hard-coded decimals in the body; "
          f"{n_int} integer literals and number words, each classified in integer_literals.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
