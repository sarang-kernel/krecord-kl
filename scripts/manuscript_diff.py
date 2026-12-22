#!/usr/bin/env python
r"""Build the marked-up diff of the corrected manuscript against the original source.

Usage::

    python scripts/manuscript_diff.py --perl PERL --latexdiff LATEXDIFF_SO [--out-dir manuscript/corrected (record-only)]

Runs ``latexdiff`` (tested with the standalone script ``latexdiff-so`` 1.4.0, which
bundles Algorithm::Diff) on ``reference/paper_source.tex`` and
``manuscript/corrected (record-only)/corrected.tex``, and writes ``diff.tex``.  Compile it in the
same directory as ``corrected.tex`` (it reads ``numbers.tex`` and ``fig_bounds.pdf``)
with pdflatex, three runs.

Three post-processing steps make the diff compile with natbib (author-year), and a fourth
keeps marked-up text inside the margins:

1. ``\DeclareUnicodeCharacter{FFFD}{\fbox{?}}`` is added before ``\begin{document}``.
   The original source contains damaged characters (U+FFFD at its lines 543, 551 and
   559), which are fatal under pdflatex; in the diff they show as a boxed "?" in the
   deleted text.
2. In the bibliography, the deleted keyless ``\bibitem{}`` commands of the original
   (and ``\bibitem{Mosbor}``) are removed.  latexdiff leaves them active inside the
   deletion markup, where natbib rejects them in author-year mode; their text remains
   as deleted text.
3. A line that latexdiff starts with ``%DIFDELCMD <`` but continues with added text
   (the first bibliography entry) is split, so the added entry is not commented out.
4. ``\\sloppy`` with an emergency stretch of 3em is set before ``\\begin{document}``, so that
   underlined and struck-out text, which cannot stretch, breaks between words instead of
   running into the margin.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MARKER = ("\\DeclareUnicodeCharacter{FFFD}{\\fbox{?}}% damaged character of the original source\n"
          "\\sloppy\\setlength{\\emergencystretch}{3em}% let marked-up text break between words\n")
NOTE = ("% Post-processed: one added \\bibitem moved off a %DIFDELCMD comment line; deleted keyless "
        "\\bibitem{} commands of the original removed from the bibliography (natbib author-year).\n")


def postprocess(text):
    text = text.replace("\r\n", "\n")
    i = text.index("\\begin{document}")
    text = text[:i] + MARKER + NOTE + text[i:]
    a = text.index("\\begin{thebibliography}{99}")
    b = text.index("\\end{thebibliography}")
    bib = re.sub(r"(?<!%DIFDELCMD < )\\bibitem\{[^}]*\}", "", text[a:b])
    text = text[:a] + bib + text[b:]
    lines = []
    for line in text.split("\n"):
        if line.startswith("%DIFDELCMD < \\bibitem{} ") and ("\\DIFdelend" in line or "\\DIFaddbegin" in line):
            lines.append("%DIFDELCMD < \\bibitem{}")
            lines.append(line[len("%DIFDELCMD < \\bibitem{} "):])
        else:
            lines.append(line)
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--perl", required=True)
    ap.add_argument("--latexdiff", required=True)
    ap.add_argument("--out-dir", default=str(ROOT / "manuscript" / "corrected (record-only)"))
    args = ap.parse_args(argv)
    # repository-relative paths: latexdiff copies its arguments into the header of diff.tex
    old = "reference/paper_source.tex"
    new = "manuscript/corrected (record-only)/corrected.tex"
    proc = subprocess.run([args.perl, args.latexdiff, "--encoding=utf8", "--math-markup=coarse",
                           "--type=UNDERLINE", old, new], capture_output=True, cwd=ROOT)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr.decode("utf-8", "replace"))
        return proc.returncode
    text = postprocess(proc.stdout.decode("utf-8", "replace"))
    out = Path(args.out_dir) / "diff.tex"
    out.write_bytes(text.encode("utf-8"))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
