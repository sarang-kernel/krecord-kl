"""Tests of the documentation builders (scripts/build_docs_html.py, scripts/build_docs_latex.py).

The pure helpers are tested directly; the pandoc conversion runs only where pandoc is found
(PANDOC or PATH). LuaLaTeX is not needed."""
import json
import os
import shutil
import subprocess
import sys

import pytest

pytest.importorskip("markdown")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import build_docs_html as B  # noqa: E402
import build_docs_latex as L  # noqa: E402

PANDOC = os.environ.get("PANDOC") or shutil.which("pandoc")


def test_underscores_escaped_outside_code_math_and_links():
    s = "F̄_{n,k} and `a_b` and $x_1$ and [t](a_b.md) and c_d"
    out = L.literal_underscores(s)
    assert out == "F̄\\_{n,k} and `a_b` and $x_1$ and [t](a_b.md) and c\\_d"
    fenced = "```\nx_y\n```\nz_w"
    assert L.literal_underscores(fenced) == "```\nx_y\n```\nz\\_w"


def test_placeholders_shown_but_real_tags_kept():
    s = "data/cards/<id>.md, <pkg>/data/<name>.*, a<br>b, <sup>2</sup>, `x <id>`"
    out = B._literal_placeholders(s)
    assert out == "data/cards/&lt;id&gt;.md, &lt;pkg&gt;/data/&lt;name&gt;.*, a<br>b, <sup>2</sup>, `x <id>`"


def test_column_widths_sum_to_one_and_respect_word_floors():
    # the floors fit (sum 0.70 at 300 characters): every column gets at least its longest word
    w = L.column_widths([26] + [6] * 26, [13] + [6] * 26, 300.0)
    assert abs(sum(w) - 1) < 1e-3
    assert w[0] >= (13 + 1.5) / 300.0 - 1e-4          # the text column is not starved
    assert all(x >= (6 + 1.5) / 300.0 - 1e-4 for x in w[1:])
    # the floors overflow (sum 1.05 at 200 characters): they are scaled to fit, in proportion
    w = L.column_widths([26] + [6] * 26, [13] + [6] * 26, 200.0)
    assert abs(sum(w) - 1) < 1e-3 and abs(w[0] / w[1] - 14.5 / 7.5) < 1e-2
    w2 = L.column_widths([10, 80], [8, 12], 90.0)
    assert w2[1] > w2[0] and abs(sum(w2) - 1) < 1e-3


def test_table_layout_tiers():
    assert L.table_layout(3)[0] == r"\small" and not L.table_layout(3)[3]
    assert L.table_layout(10)[3]                       # ten or more columns: landscape
    assert L.table_layout(27)[0] == r"\tiny"
    # words that do not fit at the first tier push the table to a smaller size
    assert L.table_layout(8, [30] * 8)[1] < L.table_layout(8)[1]


def test_wrap_code_and_inline_code():
    long = "x" * 250
    lines = L.wrap_code(long, width=96).split("\n")
    assert all(len(l) <= 96 for l in lines) and all(l.startswith("↪ ") for l in lines[1:])
    assert "".join(l.removeprefix("↪ ") for l in lines) == long
    tex = L.code_inline("a_b/c{d}%$")
    assert tex.startswith(r"\texttt{") and r"\_" in tex and r"\{" in tex and r"\%" in tex and r"\$" in tex
    assert r"\allowbreak{}" in tex


def test_every_tracked_document_is_in_a_book():
    try:
        parts, reports = L.plan()
    except (OSError, subprocess.SubprocessError):
        pytest.skip("git not available")
    placed = [p for _, ps in parts for p in ps] + list(reports)
    assert len(placed) == len(set(placed))
    assert set(L.tracked_markdown()) <= set(placed)


@pytest.mark.skipif(not PANDOC, reason="pandoc not found")
def test_conversion_links_headings_tables(tmp_path):
    text = ("# Title\n\nSee [the part](#a-part) and [theory](theory.md), and [code](../src/x_y.py).\n\n"
            "## A part\n\n| a | b |\n|---|---|\n| 1 | x_y |\n\n```\nprint(1)\n```\n")
    body, doc = L.convert("docs/one.md", text, known={"docs/one.md", "docs/theory.md"},
                          tex_dir=str(tmp_path), base_abs=str(tmp_path), book=True, pandoc=PANDOC)
    assert r"\chapter{Title}" in body and r"\label{doc-docs-one}" in body
    assert r"\hyperref[doc-docs-one--a-part]" in body
    assert r"\hyperref[doc-docs-theory]" in body
    assert r"\texttt{src/" in body and r"\href" not in body   # a repository file shows its path, no dead link
    assert r"\begin{longtable}" in body and r"\begin{Verbatim}" in body
    # the section link resolves; the link to theory.md resolves only once that document is converted too
    assert L.check_links([doc]) == [("docs/one.md", "doc-docs-theory", "theory")]
