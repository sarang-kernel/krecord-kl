"""Tests of the documentation builders (scripts/build_docs_html.py, scripts/build_docs_latex.py) and of the Overleaf bundle.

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


def test_tag_named_placeholder_without_closing_tag_is_shown():
    assert B._literal_placeholders("For each order <b> of the treaty") == "For each order &lt;b&gt; of the treaty"
    assert B._literal_placeholders("a <b>bold</b> word") == "a <b>bold</b> word"


def test_code_blocks_are_left_alone_by_both_escapes():
    text = ("Para x_y <id>\n\n    run <case> --out a_b\n\n~~~\nq_r <id>\n~~~\n\n- item\n\n    item_text <id>\n")
    lines = text.split("\n")
    assert B.code_mask(lines) == [False, False, True, False, True, True, True, False, False, False,
                                  False, False]
    out = L.literal_underscores(B._literal_placeholders(text)).split("\n")
    assert out[0] == "Para x\\_y &lt;id&gt;"
    assert out[2] == "    run <case> --out a_b" and out[5] == "q_r <id>"
    assert out[10] == "    item\\_text &lt;id&gt;"       # list continuation, not code


def test_display_math_over_several_lines_is_protected_but_prose_dollars_are_not():
    text = "a_b\n$$\nD_{n,m}\n$$\nc_d mentions $$ in prose\ne_f"
    out = L.literal_underscores(text).split("\n")
    assert out == ["a\\_b", "$$", "D_{n,m}", "$$", "c\\_d mentions $$ in prose", "e\\_f"]


def test_table_pipes_escaped_in_code_and_row_counts_checked():
    row = "| `f` | `KL(p|S)` | text |"
    out = L.table_pipes("| a | b | c |\n|---|---|---|\n" + row, "x.md")
    assert out.split("\n")[2] == "| `f` | `KL(p\\|S)` | text |"
    with pytest.raises(ValueError, match="4 cells, its header 2"):
        L.table_pipes("| a | b |\n|---|---|\n| E|X| | 2 |", "x.md")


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
    # the smallest tier is \scriptsize (no table text below 6 pt); wider tables are split
    assert L.table_layout(L.MAX_COLUMNS)[0] == r"\scriptsize" and L.table_layout(L.MAX_COLUMNS)[1] >= 6
    assert all(pt >= 6 for _, _, pt, _, _ in L.TABLE_TIERS)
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
def test_headings_out_of_step_stop_the_build(tmp_path):
    # a heading for pandoc only, then one for Python-Markdown only, at the same level
    text = ("# T\n\n| a |\n|---|\n| 1 |\n## After a table row\n\n##Unspaced\n\ntext\n")
    with pytest.raises(ValueError, match="out of step|more headings"):
        L.convert("docs/probe.md", text, known=set(), tex_dir=str(tmp_path), base_abs=str(tmp_path),
                  book=True, pandoc=PANDOC)


def test_heading_id_must_match_heading_text():
    doc = L.Doc("docs/p.md", set(), ".", ".", "doc-docs-p", True)
    doc.multi_h1 = False
    ast = {"blocks": [{"t": "Header", "c": [2, ["", [], []], [{"t": "Str", "c": "Alpha"}]]}]}
    with pytest.raises(ValueError, match="out of step"):
        L.transform(ast, doc, [(2, "doc-docs-p--beta")])
    ok = L.transform({"blocks": [{"t": "Header", "c": [2, ["", [], []], [{"t": "Str", "c": "Alpha"}]]}]},
                     doc, [(2, "doc-docs-p--alpha_1")])           # a repeated heading's suffix is allowed
    header = [b for b in ok["blocks"] if b["t"] == "Header"]   # a needspace block comes first
    assert len(header) == 1 and header[0]["c"][1][0] == "doc-docs-p--alpha_1"


@pytest.mark.skipif(not PANDOC, reason="pandoc not found")
def test_dashes_and_curly_quotes_are_written_as_characters(tmp_path):
    # pandoc's writer would give --, --- and quote pairs, which print as typed with TeX ligatures off
    text = "# T\n\n## Basis (R1\u2013R10)\n\nC1\u2013C24 \u2014 a \u201cq\u201d it\u2019s, and `--quick`.\n"
    body, _ = L.convert("docs/t.md", text, known={"docs/t.md"}, tex_dir=str(tmp_path),
                        base_abs=str(tmp_path), book=True, pandoc=PANDOC)
    prose = body[body.index("C1"):body.index("\\texttt")]
    assert all(c in prose for c in "\u2013\u2014\u201c\u201d\u2019")
    assert "--" not in prose and "``" not in prose and "''" not in prose
    assert "texorpdfstring" not in body and "(R1\u2013R10)" in body     # the bookmark keeps the dash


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


def test_math_tokens_set_plain_tex_notation_as_math():
    # used for the review report (--math-tokens): D_{n,m}(s) prints as mathematics, not as typed
    assert L.math_token("D_{n,m}(s).") == r"\(D_{n,m}(s)\)."
    assert L.math_token("H_tot;") == r"\(H_{\mathrm{tot}}\);"
    assert L.math_token("F\u0304_{n,k}(t)") == r"\(\bar{F}_{n,k}(t)\)"
    assert L.math_token("\u1e20_{n,k}") == r"\(\bar{G}_{n,k}\)"
    assert L.math_token("exp(\u2212x^c)") == "\\(\\exp (\u2212x^c)\\)"
    for word in ("plain", "measure_21", "results/apps/x_y", "file_a.csv", "a_{b", "50%_{x}"):
        assert L.math_token(word) is None


@pytest.mark.skipif(not PANDOC, reason="pandoc not found")
def test_headings_and_table_leads_keep_space(tmp_path):
    # a heading or a paragraph that leads into a table is not left alone at the foot of a page
    text = "# Title\n\n## Part\n\nThe values:\n\n| a | b |\n|---|---|\n| 1 | 2 |\n"
    body, doc = L.convert("one.md", text, known=set(), tex_dir=str(tmp_path), base_abs=str(tmp_path),
                          book=False, pandoc=PANDOC)
    assert body.count(r"\needspace{12\baselineskip}") == 2
    assert body.index(r"\needspace{8\baselineskip}") < body.index("The values:") < body.index(r"\begin{longtable}")
    # but not directly after a table, where needspace upsets longtable's page breaking
    after = "# T\n\n| a | b |\n|---|---|\n| 1 | 2 |\n\n## After\n\nText.\n"
    body, doc = L.convert("two.md", after, known=set(), tex_dir=str(tmp_path), base_abs=str(tmp_path),
                          book=False, pandoc=PANDOC)
    assert body.count(r"\needspace") == 1 and body.index(r"\needspace") < body.index(r"\begin{longtable}")


@pytest.mark.slow
@pytest.mark.skipif(not PANDOC, reason="pandoc not found")
def test_committed_latex_editions_are_current():
    # review finding O30: an edit of a Markdown document must be followed by a rebuild of latex/
    summary = L.build_all(PANDOC, pdf=False, check=True)
    assert summary["stale"] == []
    assert all(not s["broken_links"] and not s["warnings"] for k, s in summary.items() if k != "stale")


def test_overleaf_bundle_is_current():
    if not os.path.isdir(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "manuscript", "revised (to-submit)")):
        pytest.skip("manuscript/ is kept outside the public repository until the paper is published (D100)")
    # manuscript/revised (to-submit)/krecord-kl-paper-overleaf.zip holds exactly the files revised.tex reads, as they are now
    import importlib.util
    spec = importlib.util.spec_from_file_location("make_overleaf", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "make_overleaf.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.check() == []


def test_cross_reference_files_cover_both_documents():
    # revised.tex and supplement.tex refer to each other through the package xr; the committed label
    # file of each (scripts/manuscript_xref.py) holds exactly the labels of that document, and every
    # label a document refers to without defining it is in the label file of the other
    import re
    ms = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "manuscript", "revised (to-submit)")
    if not os.path.isdir(ms):
        pytest.skip("manuscript/ is kept outside the public repository until the paper is published (D100)")

    def read(name):
        with open(os.path.join(ms, name), encoding="utf-8") as fh:
            return fh.read()

    docs = {}
    for doc in ("revised", "supplement"):
        tex = read(doc + ".tex")
        defined = set(re.findall(r"\\label\{([^}]+)\}", tex))
        used = set(re.findall(r"\\(?:ref|eqref)\{([^}]+)\}", tex))
        in_file = set(re.findall(r"\\newlabel\{([^}]+)\}", read(doc + "-xref.aux")))
        assert in_file == defined, doc
        assert "\\externaldocument{" + ("supplement" if doc == "revised" else "revised") + "-xref}" in tex
        docs[doc] = (defined, used)
    for doc, other in (("revised", "supplement"), ("supplement", "revised")):
        defined, used = docs[doc]
        assert used - defined, doc  # each document refers to the other
        assert used - defined <= docs[other][0], sorted(used - defined - docs[other][0])
