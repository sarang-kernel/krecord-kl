"""Build the LaTeX editions of the documentation.

    python scripts/build_docs_latex.py [--pandoc PATH] [--lualatex PATH] [--no-pdf]
    python scripts/build_docs_latex.py --check     # are the committed LaTeX files current?
    python scripts/build_docs_latex.py --one FILE.md [--out FILE.tex] [--pdf] [--math-tokens]

Every Markdown document of the repository gets a LaTeX file of its own under
latex/documents/, at the document's repository path with .md replaced by .tex. Two books
input those files and are compiled with LuaLaTeX:

- latex/documentation.tex: README.md and the documents of docs/index.md in that order (the
  contents of the HTML edition), then every other Markdown document except the case-study
  reports, in parts by kind (data, cross-checks, manuscript builds, design records, change log);
- latex/case-studies.tex: the four case-study reports (the contents of the HTML case-study
  edition).

The build stops if a tracked Markdown document is in neither book. With --one, a single
Markdown file anywhere (for example the referee report next to the repository) becomes a
self-contained LaTeX document.

Conversion. pandoc reads each document as CommonMark with pipe tables, $...$ math, header
attributes and raw HTML; the extensions Python-Markdown lacks (smart quotes, sub- and
superscripts, strikeout, footnotes, fancy and definition lists) are off, so the text reads as
in the HTML edition. Before pandoc runs, underscores outside code, link targets and math are
escaped, as in build_docs_html.py. The pandoc document is then rewritten here:

- each heading gets the id the HTML edition gives it, so links to sections resolve;
- links to documents of the same book become cross-references, links to other repository
  files show the file's path, and links to missing sections are reported;
- images point at the repository file;
- wide tables get column widths from their contents;
- code blocks are wrapped at CODE_WIDTH characters (a continuation line starts with ↪); a line
  reading \\end{Verbatim} inside a code block is printed with a space after \\end (the limit of
  fancyvrb);
- tables wider than MAX_COLUMNS columns are set in parts that repeat the first column;
- inline code may break after / _ . - , = and :;
- in a document with several top-level headings, the first is the chapter title and every
  later heading moves down one level;
- a heading keeps the start of its text on its page (needspace), and so does a paragraph that
  leads into a table, except directly after a table (needspace there upsets longtable);
- with --math-tokens (used for the referee report), words written in plain-text TeX notation,
  such as D_{n,m}(s) or H_tot, are set as inline mathematics.

Needs pandoc 3, the Python package `markdown` (pip install "krecord-kl[docs]"), LuaLaTeX with
fontspec, unicode-math, needspace and pdflscape, and the DejaVu fonts (Serif, Sans, Sans Mono). Characters
these fonts lack are taken from Latin Modern Math. With PyMuPDF installed, the build also checks
that no straight quotation mark was typeset as a curly one. The build exits with status 1 on a
broken link, anything left out of a document, a character missing from the fonts, an undefined
reference or an added curly quote.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import os
import posixpath
import re
import shutil
import subprocess
import unicodedata
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_docs_html as B  # noqa: E402
import build_reports_html as R  # noqa: E402

ROOT = B.ROOT
LATEX_DIR = os.path.join(ROOT, "latex")
DOCS_SUBDIR = "documents"

READER = ("commonmark_x-alerts-definition_lists-emoji-fancy_lists-fenced_divs-footnotes"
          "-implicit_header_references-smart-strikeout-subscript-superscript-task_lists"
          "-yaml_metadata_block-raw_attribute-bracketed_spans+implicit_figures")
CODE_WIDTH = 96            # characters per code line before wrapping (\small DejaVu Sans Mono)
TEXT_PT = {False: 459.0, True: 706.0}   # line width in pt, portrait and landscape (A4, 24 mm margins)
CHAR_EM = 0.64             # advance of DejaVu Serif digits (0.636 em); lower case is 0.57 em
# (largest column count, size command, size in pt, column gap in pt, landscape)
TABLE_TIERS = ((6, r"\small", 9.0, 6.0, False), (9, r"\footnotesize", 8.0, 4.0, False),
               (12, r"\footnotesize", 8.0, 3.0, True), (10 ** 6, r"\scriptsize", 7.0, 2.5, True))
MAX_COLUMNS = 16           # a wider table is set in parts that repeat its first column (no type below 6 pt)

REPORTS = [f"results/apps/{c}/report.md" for c in R.CASES]
PARTS = (  # documents outside docs/index.md, by kind
    ("Data", lambda p: p.startswith("data/")),
    ("Cross-checks", lambda p: p.startswith("crosscheck/")),
    ("Manuscript builds", lambda p: p.startswith("manuscript/")),
    ("Design records", lambda p: p.startswith("docs/designs/")),
    ("Change log", lambda p: p == "CHANGELOG.md"),
)

PREAMBLE = r"""% Preamble of the LaTeX editions; written by scripts/build_docs_latex.py.
\usepackage[a4paper,margin=24mm,headheight=14pt]{geometry}
\usepackage{amsmath}
\usepackage{needspace}
\usepackage{fontspec}
\usepackage{unicode-math}
\directlua{luaotfload.add_fallback("krklfallback", {"Latin Modern Math:mode=node;"})}
% TeX ligatures off on every font: a straight " or -- of the Markdown is printed as written
\setmainfont{DejaVu Serif}[Scale=0.92,Ligatures=TeXOff,RawFeature={fallback=krklfallback}]
\setsansfont{DejaVu Sans}[Scale=0.92,Ligatures=TeXOff,RawFeature={fallback=krklfallback}]
\setmonofont{DejaVu Sans Mono}[Scale=0.85,Ligatures=TeXOff,RawFeature={fallback=krklfallback}]
\setmathfont{Latin Modern Math}
\usepackage{xcolor}
\usepackage{graphicx}
\usepackage{longtable,booktabs,array,calc}
\usepackage{fancyvrb}
\usepackage{pdflscape}
\usepackage[skip=5pt plus 1pt]{parskip}
\setlength{\emergencystretch}{3em}
\tolerance=1000
\usepackage{enumitem}
\setlist{itemsep=1pt,topsep=3pt}
\usepackage{caption}
\captionsetup{font=small,labelformat=empty,skip=4pt}
\usepackage{fancyhdr}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\small\nouppercase{\leftmark}}
\fancyhead[R]{\small\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\fancypagestyle{plain}{\fancyhf{}\fancyfoot[C]{\small\thepage}\renewcommand{\headrulewidth}{0pt}}
\makeatletter\@ifundefined{chapter}{}{\renewcommand{\chaptermark}[1]{\markboth{#1}{}}}\makeatother
\setcounter{secnumdepth}{-1}
\setcounter{tocdepth}{0}
\usepackage[hidelinks,unicode,bookmarksdepth=3]{hyperref}
\usepackage{bookmark}
\urlstyle{same}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\makeatletter
\newsavebox\pandoc@box
\newcommand*\pandocbounded[1]{%
  \sbox\pandoc@box{#1}%
  \Gscale@div\@tempa{\textheight}{\dimexpr\ht\pandoc@box+\dp\pandoc@box\relax}%
  \Gscale@div\@tempb{\linewidth}{\wd\pandoc@box}%
  \ifdim\@tempb\p@<\@tempa\p@\let\@tempa\@tempb\fi
  \ifdim\@tempa\p@<\p@\scalebox{\@tempa}{\usebox\pandoc@box}%
  \else\usebox{\pandoc@box}\fi}
\def\fps@figure{htbp}
\newcounter{none}% for unnumbered tables (pandoc)
\def\fnum@table{\tablename~\thetable}
\makeatother
\providecommand{\passthrough}[1]{#1}
\makeatletter
\DeclareRobustCommand{\_}{\ifmmode\nfss@text{\textunderscore}\else\textunderscore\allowbreak\fi}
\makeatother
\newcommand{\docpath}[1]{\par\vspace{-6pt}{\small\color{gray}\texttt{#1}}\par\medskip}
\newcommand{\codeline}{\textcolor{gray}{↪}}
"""

SCHEME = re.compile(r"^[a-z][a-z0-9+.-]*:", re.I)


# ----------------------------------------------------------------------------- text pass

_PROTECT = re.compile(r"(`+[^`]*`+|\]\([^)]*\)|<[a-z][a-z0-9+.-]*:[^>\s]*>|\$\$.*?\$\$"
                      r"|(?<![\\$])\$(?=\S)[^$\n]*?(?<=\S)\$(?!\d))")


def literal_underscores(text):
    """Escape underscores outside code (fenced or indented), code spans, link targets and
    $...$ math.

    The documents never use underscores for emphasis; they appear in notation such as
    F̄_{n,k}. Unlike build_docs_html._literal_underscores, math is left alone, since LaTeX
    typesets it."""
    lines = text.split("\n")
    out, display = [], False
    for line, code in zip(lines, B.code_mask(lines)):
        if code:
            out.append(line)
            continue
        edge = line.count("$$") % 2 == 1 and (line.lstrip().startswith("$$") or line.rstrip().endswith("$$"))
        if display or edge:                    # inside, or at an end of, display math over several lines
            if edge:
                display = not display
            out.append(line)
            continue
        parts = _PROTECT.split(line)
        for i in range(0, len(parts), 2):
            parts[i] = re.sub(r"(?<!\\)_", r"\\_", parts[i])
        out.append("".join(parts))
    return "\n".join(out)


_CODE_SPAN = re.compile(r"(`+)(.+?)\1")


def _row_cells(line):
    """Number of cells of a pipe-table row; pipes inside code spans must be escaped."""
    s = _CODE_SPAN.sub(lambda m: "x" * len(m.group(0)), line.strip())
    s = re.sub(r"\\\|", "x", s)
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    return s.count("|") + 1


def table_pipes(text, path):
    """Escape '|' inside code spans of pipe-table rows, and check every row's cell count.

    GitHub-style tables split a row at every unescaped pipe, code spans included; Python-
    Markdown keeps a pipe inside a code span. Escaping it gives the cells the HTML edition
    shows. A row whose cell count differs from its header's stops the build, since pandoc
    would silently drop or pad cells."""
    lines = text.split("\n")
    mask = B.code_mask(lines)
    out, header_cells = [], None
    sep = re.compile(r"^\s*\|?\s*:?-{2,}:?\s*(\|\s*:?-{2,}:?\s*)*\|?\s*$")
    for i, line in enumerate(lines):
        is_row = not mask[i] and line.lstrip().startswith("|")
        if is_row:
            line = _CODE_SPAN.sub(lambda m: m.group(1) + re.sub(r"(?<!\\)\|", r"\\|", m.group(2)) + m.group(1),
                                  line)
            if i + 1 < len(lines) and sep.match(lines[i + 1]) and header_cells is None:
                header_cells = _row_cells(line)
            elif header_cells is not None and not sep.match(line) and _row_cells(line) != header_cells:
                raise ValueError(f"{path}, line {i + 1}: table row has {_row_cells(line)} cells, "
                                 f"its header {header_cells}")
        else:
            header_cells = None
        out.append(line)
    return "\n".join(out)


def _slug(value):
    from markdown.extensions.toc import slugify_unicode
    return slugify_unicode(value, "-")


def html_heading_ids(text, did):
    """(level, id) of every heading, in order, as the HTML edition assigns them."""
    import markdown
    from markdown.extensions.toc import slugify_unicode

    def slug(value, sep):
        return did + "--" + slugify_unicode(value, sep)

    md = markdown.Markdown(extensions=["tables", "fenced_code", "sane_lists", "toc"],
                           extension_configs={"toc": {"slugify": slug}})
    md.convert(B._literal_underscores(B._literal_placeholders(text)))
    return [(t["level"], t["id"]) for t in B._flatten(md.toc_tokens)]


# ----------------------------------------------------------------------------- AST helpers

def plain(x):
    """Plain text of a pandoc AST fragment."""
    if isinstance(x, list):
        return "".join(plain(e) for e in x)
    if isinstance(x, dict):
        t, c = x.get("t"), x.get("c")
        if t == "Str":
            return c
        if t in ("Space", "SoftBreak", "LineBreak"):
            return " "
        if t in ("Code", "Math"):
            return c[1]
        if t in ("RawInline", "RawBlock"):
            return ""
        return plain(c) if c is not None else ""
    return ""


def tex_escape(s):
    rep = {"\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "$": r"\$", "&": r"\&",
           "#": r"\#", "^": r"\textasciicircum{}", "_": r"\_", "%": r"\%",
           "~": r"\textasciitilde{}"}
    return "".join(rep.get(ch, ch) for ch in s)


def breakable(s):
    """LaTeX for s with break opportunities after / _ . - , = : ( and inside long runs."""
    out = []
    run = 0
    for i, ch in enumerate(s):
        out.append(tex_escape(ch))
        run = run + 1 if ch.isalnum() else 0
        in_number = ch in ".," and 0 < i < len(s) - 1 and s[i - 1].isdigit() and s[i + 1].isdigit()
        if (ch in "/_.-,=:(" and not in_number) or run >= 16:
            out.append(r"\allowbreak{}")
            run = 0
    return "".join(out)


MATH_WORD = re.compile(r"[_^](\{|[^\s{])")
MATH_FUNCTIONS = re.compile(r"(?<![A-Za-z\\])(exp|ln|log|max|min|sup|inf)(?![A-Za-z0-9])")
IDENTIFIER = re.compile(r"[A-Za-z0-9]{2,}_[A-Za-z0-9]{2,}|\.[A-Za-z]{2,4}$|/[A-Za-z]{3,}/")


def math_token(s):
    """Inline math for a word written in plain-text TeX notation, such as D_{n,m}(s), H_tot or
    u^{a-1}; trailing punctuation stays in the text.  None for a word without a sub- or
    superscript, with unbraced braces or a character that is special in TeX, or that looks like
    an identifier or a file name (used with --math-tokens)."""
    body = s.rstrip(".,;:")
    tail = s[len(body):]
    if (not MATH_WORD.search(body) or body.count("{") != body.count("}") or IDENTIFIER.search(body)
            or any(c in body for c in "\\$%#&~")):
        return None
    body = unicodedata.normalize("NFD", body)                       # a precomposed letter with macron
    body = re.sub(r"(\w)\u0304", r"\\bar{\1}", body)          # F + combining macron
    body = unicodedata.normalize("NFC", body)
    body = re.sub(r"_([A-Za-z]{2,})", r"_{\1}", body)              # H_tot: the whole word is the subscript
    body = re.sub(r"_\{([A-Za-z]{2,})\}", r"_{\\mathrm{\1}}", body)  # upright word subscripts
    body = MATH_FUNCTIONS.sub(r"\\\1 ", body)                    # ln, exp: upright operators
    body = re.sub(r"(?<![A-Za-z\\])Var(?![A-Za-z])", r"\\operatorname{Var}", body)
    return r"\(" + body + r"\)" + tex_escape(tail)


def code_inline(s):
    """\\texttt with break opportunities (see breakable)."""
    return r"\texttt{" + breakable(s) + "}"


AUTHOR = "Sarang Vehale"   # on the title page of both books
LONG_TOKEN = 24   # a word of ordinary text longer than this may break (hashes, DOIs, paths)
TYPOGRAPHIC_CHARS = "\u2013\u2014\u201c\u201d\u2018\u2019"   # en and em dash, curly quotes


def wrap_code(text, width=CODE_WIDTH):
    lines = []
    for line in text.expandtabs(4).split("\n"):
        while len(line) > width:
            lines.append(line[:width])
            line = "↪ " + line[width:]
        lines.append(line)
    return "\n".join(lines).replace(r"\end{Verbatim}", r"\end {Verbatim}")


def table_layout(n, toks=None):
    """(size command, size, column gap, landscape, characters per line) for a table of n columns.

    The tier is chosen by the column count; with toks (longest unbreakable word per column),
    smaller tiers are tried while the words alone do not fit on the line."""
    tiers = [t for t in TABLE_TIERS if n <= t[0]]
    for top, cmd, pt, gap, land in tiers:
        chars = (TEXT_PT[land] - 2 * n * gap) / (CHAR_EM * pt * 0.92)
        if toks is None or sum(t + 1.5 for t in toks) <= chars or (top, cmd) == tiers[-1][:2]:
            return cmd, pt, gap, land, chars


def column_widths(lens, toks, n_chars):
    """Relative column widths: w_i = max(floor_i, lam * share_i) with sum 1.

    share_i grows with the longest cell of column i (damped), floor_i is the width of its
    longest unbreakable word, and lam is found by bisection. When the floors alone exceed the
    line, they are scaled to fit (the caller first tries a smaller type size)."""
    share = [max(l, 3) ** 0.7 for l in lens]
    floor = [min(0.5, (t + 1.5) / n_chars) for t in toks]
    if sum(floor) >= 1.0:
        s = sum(floor)
        return [round(f / s, 4) for f in floor]

    def total(lam):
        return sum(max(f, lam * sh) for f, sh in zip(floor, share))

    lo, hi = 0.0, 1.0 / sum(share)
    for _ in range(60):
        mid = (lo + hi) / 2
        if total(mid) < 1.0:
            lo = mid
        else:
            hi = mid
    w = [max(f, hi * sh) for f, sh in zip(floor, share)]
    s = sum(w)
    return [round(x / s, 4) for x in w]


class Doc:
    def __init__(self, path, known, tex_dir, base_abs, did, book):
        self.path, self.known, self.tex_dir, self.base_abs = path, known, tex_dir, base_abs
        self.base = posixpath.dirname(path) if book else ""
        self.did, self.book = did, book
        self.warnings, self.links, self.ids = [], [], set()
        self.h1_seen = False
        self.in_header = False
        self.math_tokens = False


def _rawi(s):
    return {"t": "RawInline", "c": ["latex", s]}


def _rawb(s):
    return {"t": "RawBlock", "c": ["latex", s]}


def transform(ast, doc, ids):
    """Rewrite the pandoc AST of one document (see the module docstring)."""
    heads = iter(ids)

    def header(e):
        level, attr, inl = e["c"]
        try:
            lv, hid = next(heads)
        except StopIteration:
            raise ValueError(f"{doc.path}: heading {plain(inl)!r} is not a heading for Python-Markdown "
                             "(a heading needs a blank line before it after a table or list)")
        if lv != level:
            raise ValueError(f"{doc.path}: heading level mismatch at {plain(inl)!r}: {level} vs {lv}")
        want = doc.did + "--" + _slug(plain(inl))
        if hid != want and not re.fullmatch(re.escape(want) + r"_\d+", hid):
            raise ValueError(f"{doc.path}: heading {plain(inl)!r} got id {hid!r}; the headings of "
                             "pandoc and Python-Markdown are out of step")
        doc.ids.add(hid)
        doc.in_header = True
        if level == 1 and not doc.h1_seen:
            doc.h1_seen = True
        elif doc.h1_seen and doc.multi_h1:
            level = min(level + 1, 6)
        return [ {"t": "Header", "c": [level, [hid, attr[1], attr[2]], inl]}]

    def link(e):
        attr, content, (url, title) = e["c"]
        if url.startswith("#"):
            frag = url[1:]
            tid = frag if frag.startswith("doc-") else f"{doc.did}--{frag}"
            doc.links.append((tid, plain(content)))
            return [{"t": "Link", "c": [attr, content, ["#" + tid, title]]}]
        if SCHEME.match(url):
            return None
        target, _, frag = url.partition("#")
        tgt = posixpath.normpath(posixpath.join(doc.base, target)) if doc.book else target
        if doc.book and tgt in doc.known:
            tid = B.doc_id(tgt) + ("--" + frag if frag else "")
            doc.links.append((tid, plain(content)))
            return [{"t": "Link", "c": [attr, content, ["#" + tid, title]]}]
        label = plain(content).strip()
        if label in (tgt, target, posixpath.basename(tgt)):
            return content
        return content + [{"t": "Str", "c": " ("}, _rawi(code_inline(tgt)), {"t": "Str", "c": ")"}]

    def image(e):
        attr, content, (url, title) = e["c"]
        if SCHEME.match(url):
            doc.warnings.append(f"remote image left out: {url}")
            return content
        p = os.path.normpath(os.path.join(doc.base_abs, *url.split("/")))
        if not os.path.exists(p):
            raise FileNotFoundError(f"{doc.path}: image {url} not found")
        rel = os.path.relpath(p, doc.tex_dir).replace(os.sep, "/")
        return [{"t": "Image", "c": [attr, content, [rel, title]]}]

    def split_table(e):
        """Parts of at most MAX_COLUMNS columns, each repeating the first column (pipe tables have no spans)."""
        attr, caption, colspecs, head, bodies, foot = e["c"]
        n = len(colspecs)
        step = MAX_COLUMNS - 1
        groups = [[0] + list(range(i, min(i + step, n))) for i in range(1, n, step)]

        def cut(row, cols):
            return [row[0], [row[1][j] for j in cols]]

        out = []
        for g_i, cols in enumerate(groups, 1):
            part = {"t": "Table", "c": [attr, caption, [colspecs[j] for j in cols],
                                        [head[0], [cut(r, cols) for r in head[1]]],
                                        [[b[0], b[1], [cut(r, cols) for r in b[2]], [cut(r, cols) for r in b[3]]]
                                         for b in bodies],
                                        [foot[0], [cut(r, cols) for r in foot[1]]]]}
            note = (f"Part {g_i} of {len(groups)}: columns 1 and {cols[1] + 1}\u2013{cols[-1] + 1} of {n} "
                    "(the first column is repeated in each part).")
            body = table(part)
            # the note goes inside the landscape page of the part, before the table
            body[0] = _rawb(body[0]["c"][1] + "\n\\noindent{\\footnotesize\\itshape " + tex_escape(note) + "}\\par")
            out += body
        return out

    def table(e):
        attr, caption, colspecs, head, bodies, foot = e["c"]
        if len(colspecs) > MAX_COLUMNS:
            return split_table(e)
        rows = list(head[1])
        for b in bodies:
            rows += b[2] + b[3]
        rows += foot[1]
        n = len(colspecs)
        lens, toks = [0] * n, [0] * n
        for row in rows:
            col = 0
            for cell in row[1]:
                txt = plain(cell[4])
                if col < n:
                    lens[col] = max(lens[col], len(txt))
                    toks[col] = max([toks[col]] + [len(w) for w in re.split(r"[\s_/]+", txt)])
                col += cell[3]
        size, _, gap, land, chars = table_layout(n, toks)
        if sum(lens) + 2 * n > chars:
            widths = column_widths(lens, toks, chars)
            colspecs = [[cs[0], {"t": "ColWidth", "c": w}] for cs, w in zip(colspecs, widths)]
        new = {"t": "Table", "c": [attr, caption, colspecs, head, bodies, foot]}
        pre = "{" + size + "\\setlength{\\tabcolsep}{" + f"{gap:g}" + "pt}"
        if land:
            return [_rawb("\\begin{landscape}" + pre), new, _rawb("}\\end{landscape}")]
        return [_rawb(pre), new, _rawb("}")]

    def code_block(e):
        attr, text = e["c"]
        return [_rawb("\\begin{Verbatim}[fontsize=\\small,frame=leftline,framerule=0.4pt,"
                      "rulecolor=\\color{lightgray},xleftmargin=4pt]\n" + wrap_code(text)
                      + "\n\\end{Verbatim}")]

    def raw_inline(e):
        fmt, s = e["c"]
        if fmt == "html":
            if re.fullmatch(r"<br\s*/?>", s.strip(), re.I):
                return [_rawi(r"\newline{}")]
            m = re.fullmatch(r"<(/?)([A-Za-z][\w-]*)>", s.strip())
            if m and m.group(2).lower() not in B.HTML_TAGS:  # a placeholder such as <pkg>
                return [{"t": "Str", "c": s}]
            doc.warnings.append(f"raw HTML left out: {s.strip()[:40]}")
            return []
        return None

    def raw_block(e):
        fmt, s = e["c"]
        if fmt == "html":
            doc.warnings.append(f"raw HTML block left out: {s.strip()[:40]}")
            return []
        return None

    def long_str(e):
        s = e["c"]
        if doc.math_tokens and not doc.in_header:
            tex = math_token(s)
            if tex is not None:
                return [_rawi(tex)]
        if len(s) > LONG_TOKEN and not doc.in_header:
            return [_rawi(breakable(s))]
        return None

    actions = {"Header": header, "Link": link, "Image": image, "Table": table, "Str": long_str,
               "CodeBlock": code_block,
               # in a heading pandoc's own Code is kept, so that the PDF bookmark gets its text (O28)
               "Code": lambda e: None if doc.in_header else [_rawi(code_inline(e["c"][1]))],
               "RawInline": raw_inline, "RawBlock": raw_block}

    def html_spans(x):
        """<sup>..</sup> and <sub>..</sub> written as raw HTML become Superscript and Subscript."""
        if not any(isinstance(e, dict) and e.get("t") == "RawInline" and e["c"][0] == "html"
                   and e["c"][1].strip().lower() in ("<sup>", "<sub>") for e in x):
            return x
        out, i = [], 0
        while i < len(x):
            e = x[i]
            tag = e["c"][1].strip().lower() if isinstance(e, dict) and e.get("t") == "RawInline" else ""
            if tag in ("<sup>", "<sub>"):
                close = "</" + tag[1:]
                j = next((k for k in range(i + 1, len(x)) if isinstance(x[k], dict) and x[k].get("t") == "RawInline"
                          and x[k]["c"][1].strip().lower() == close), None)
                if j is not None:
                    out.append({"t": "Superscript" if tag == "<sup>" else "Subscript", "c": x[i + 1:j]})
                    i = j + 1
                    continue
            out.append(e)
            i += 1
        return out

    def keep_together(x):
        """A heading keeps the start of its text on its page (a top-level heading also keeps the
        heading that may follow it), and so does a paragraph that leads into a table. Not directly
        after a table: needspace there breaks longtable's page breaking (rows over the page head)."""
        out = []
        for i, e in enumerate(x):
            after_table = i > 0 and isinstance(x[i - 1], dict) and x[i - 1].get("t") == "Table"
            if isinstance(e, dict) and not after_table:
                if e.get("t") == "Header":
                    out.append(_rawb(r"\needspace{" + ("12" if e["c"][0] <= 2 else "7") + r"\baselineskip}"))
                elif (e.get("t") == "Para" and i + 1 < len(x) and isinstance(x[i + 1], dict)
                      and x[i + 1].get("t") == "Table"):
                    out.append(_rawb(r"\needspace{8\baselineskip}"))
            out.append(e)
        return out

    def walk(x):
        if isinstance(x, list):
            x = keep_together(html_spans(x))
            out = []
            for e in x:
                if isinstance(e, dict) and e.get("t") in actions:
                    r = actions[e["t"]](e)
                    for y in ([e] if r is None else r):
                        out.append(_walk_children(y))
                        if isinstance(y, dict) and y.get("t") == "Header":
                            doc.in_header = False
                else:
                    out.append(walk(e))
            return out
        if isinstance(x, dict):
            return {k: walk(v) for k, v in x.items()}
        return x

    leaves = ("Str", "Code", "CodeBlock", "Math", "RawInline", "RawBlock")

    def _walk_children(y):
        if isinstance(y, dict) and "c" in y and y.get("t") not in leaves:
            return {"t": y["t"], "c": walk(y["c"])}
        return y

    ast["blocks"] = walk(ast["blocks"])
    try:
        next(heads)
        raise ValueError(f"{doc.path}: Python-Markdown found more headings than pandoc")
    except StopIteration:
        pass
    return ast


# ----------------------------------------------------------------------------- conversion

def find_tool(name, given=None, env=None):
    exe = given or (os.environ.get(env) if env else None) or shutil.which(name)
    if not exe:
        raise FileNotFoundError(f"{name} not found: pass --{name} or set {env}")
    return exe


def convert(path, text, *, known, tex_dir, base_abs, book, pandoc, meta_line=None, math_tokens=False):
    """LaTeX body of one document and its Doc record."""
    did = B.doc_id(path)
    doc = Doc(path, known, tex_dir, base_abs, did, book)
    doc.math_tokens = math_tokens
    ids = html_heading_ids(text, did)
    doc.multi_h1 = sum(1 for lv, _ in ids if lv == 1) > 1
    src = literal_underscores(B._literal_placeholders(table_pipes(text, path)))
    p = subprocess.run([pandoc, "-f", READER, "-t", "json"], input=src, capture_output=True,
                       text=True, encoding="utf-8", check=True)
    ast = transform(json.loads(p.stdout), doc, ids)
    top = "chapter" if book else "section"
    # without smart, the writer keeps dashes and curly quotes as characters instead of --, --- and
    # quote pairs, which would print as typed with TeX ligatures off (M37); an ASCII -- stays two hyphens
    args = [pandoc, "-f", "json", "-t", "latex-smart", f"--top-level-division={top}", "--wrap=preserve"]
    if not book:
        args.append("--shift-heading-level-by=-1")
    p = subprocess.run(args, input=json.dumps(ast), capture_output=True, text=True,
                       encoding="utf-8", check=True)
    body = p.stdout
    if book:
        note = tex_escape(path) + (r" \textperiodcentered{} " + tex_escape(meta_line) if meta_line else "")
        body, n = re.subn(r"(\\chapter\{.*?\}\\label\{[^}]*\}\}?)",
                          lambda m: m.group(1) + "\n\\label{" + did + "}\\docpath{" + note + "}",
                          body, count=1, flags=re.S)
        if n != 1:
            raise ValueError(f"{path}: no top-level heading")
    return body, doc


def tracked_markdown():
    try:
        out = subprocess.run(["git", "ls-files", "*.md"], cwd=ROOT, capture_output=True, text=True,
                             timeout=30, check=True).stdout.split()
        return sorted(out)
    except (OSError, subprocess.SubprocessError):
        found = []
        for d, ds, fs in os.walk(ROOT):
            ds[:] = [x for x in ds if not x.startswith(".") and x not in ("latex", "docs_html", "build")]
            found += [posixpath.join(os.path.relpath(d, ROOT).replace(os.sep, "/"), f).lstrip("./")
                      for f in fs if f.endswith(".md")]
        return sorted(found)


def plan():
    """[(part title or None, [paths])] of the documentation book, and the case-study list."""
    first = B.doc_order()
    rest = [p for p in tracked_markdown() if p not in first and p not in REPORTS]
    parts = [("Documentation", first)]
    placed = set(first)
    for title, pred in PARTS:
        ps = [p for p in rest if pred(p)]
        if ps:
            parts.append((title, ps))
            placed.update(ps)
    left = [p for p in rest if p not in placed]
    if left:
        raise ValueError(f"Markdown documents in neither book: {left}")
    return parts, REPORTS


def _book(title, subtitle, parts, head, stamp, builder):
    lines = [r"\documentclass[10pt,a4paper,oneside,openany]{book}", r"\input{preamble}",
             r"\hypersetup{pdftitle={" + title + "}}", r"\begin{document}", r"\frontmatter",
             r"\hypersetup{pageanchor=false}\begin{titlepage}\raggedright\vspace*{40mm}",
             r"{\LARGE\bfseries " + title + r"\par}\medskip",
             r"{\large " + subtitle + r"\par}\bigskip",
             r"{\large " + AUTHOR + r"\par}\vspace{20mm}",
             r"{\small LaTeX edition built from commit \texttt{" + tex_escape(head) + "} on " + stamp
             + r" by \texttt{" + builder + r"}. Links to repository files (source code, results, tests) "
             r"are shown with their path; open them in the repository.\par}",
             r"\end{titlepage}\hypersetup{pageanchor=true}", r"\tableofcontents", r"\mainmatter"]
    for part, paths in parts:
        if part:
            lines.append(r"\part{" + part + "}")
        lines += [r"\input{" + DOCS_SUBDIR + "/" + p[:-3] + "}" for p in paths]
    lines.append(r"\end{document}")
    return "\n".join(lines) + "\n"


def write(path, text):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def compile_pdf(tex, lualatex, runs=3):
    """Compile with LuaLaTeX in the file's folder (aux files in build/); return the log summary."""
    d, name = os.path.split(os.path.abspath(tex))
    build = os.path.join(d, "build")
    os.makedirs(build, exist_ok=True)
    stem = os.path.splitext(name)[0]
    for i in range(runs):
        p = subprocess.run([lualatex, "-interaction=nonstopmode", "-halt-on-error",
                            f"-output-directory={build}", name], cwd=d, capture_output=True,
                           text=True, encoding="utf-8", errors="replace")
        log = open(os.path.join(build, stem + ".log"), encoding="utf-8", errors="replace").read()
        if p.returncode != 0:
            err = [l for l in log.splitlines() if l.startswith("!")][:5]
            raise RuntimeError(f"{name}: LuaLaTeX failed: {err}")
        if "Rerun to get" not in log and "Label(s) may have changed" not in log and i >= 1:
            break
    shutil.copy(os.path.join(build, stem + ".pdf"), os.path.join(d, stem + ".pdf"))
    pages = re.findall(r"Output written on .*?\((\d+) pages?", log)
    return {
        "pages": int(pages[-1]) if pages else None,
        "missing_chars": sorted(set(re.findall(r"Missing character: There is no (.) ", log))),
        "undefined_refs": len(re.findall(r"Reference `[^']*' on page \d+ undefined|Hyper reference `[^']*' on page", log)),
        "overfull": _overfull(log),
    }


def _overfull(log):
    w = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", log)]
    return {"count": len(w), "over_5pt": sum(x > 5 for x in w), "max_pt": max(w, default=0.0)}


def curly_quotes_added(pdf, sources):
    """Curly double quotes in the PDF's text beyond those of the sources (0 if PyMuPDF is missing).

    A straight quote of the Markdown must stay straight; a surplus means TeX ligatures were on."""
    try:
        import pymupdf as fitz
    except ImportError:
        try:
            import fitz
        except ImportError:
            return 0
    with fitz.open(pdf) as d:
        text = "".join(page.get_text() for page in d)
    count = lambda t: t.count("\u201c") + t.count("\u201d")  # noqa: E731
    return max(0, count(text) - sum(count(s) for s in sources))


def typography_lost(pdf, sources):
    """{character: shortfall} for the dashes and curly quotes the PDF's text has fewer of than the sources.

    With TeX ligatures off, a dash or curly quote that pandoc wrote as --, --- or a quote pair prints as
    hyphens or backticks and is missing from the text ({} if PyMuPDF is missing)."""
    try:
        import pymupdf as fitz
    except ImportError:
        try:
            import fitz
        except ImportError:
            return {}
    with fitz.open(pdf) as d:
        text = "".join(page.get_text() for page in d)
    lost = {c: sum(s.count(c) for s in sources) - text.count(c) for c in TYPOGRAPHIC_CHARS}
    return {c: n for c, n in lost.items() if n > 0}


def check_links(docs):
    ids = set()
    for d in docs:
        ids |= d.ids
        ids.add(d.did)
    return [(d.path, tid, text) for d in docs for tid, text in d.links if tid not in ids]


def _same(path, text, ignore=None):
    try:
        with open(path, encoding="utf-8") as f:
            old = f.read()
    except OSError:
        return False
    if ignore:
        old, text = (re.sub(ignore, "", t) for t in (old, text))
    return old == text


def build_all(pandoc, lualatex=None, pdf=True, check=False):
    """Write (or, with check, compare) the LaTeX files and compile the books; return a summary per book.

    With check, nothing is written: each generated file is compared with the committed one, and the
    summary lists the files that differ (the build stamp of the two book files is ignored)."""
    parts, reports = plan()
    head, stamp = B._git_head(), _dt.date.today().isoformat()
    books = {
        "documentation": ("krecord-kl documentation", "The repository's documents", parts,
                          [p for _, ps in parts for p in ps]),
        "case-studies": ("krecord-kl case studies", "The four case-study reports",
                         [(None, reports)], reports),
    }
    summary, stale = {}, []

    def emit(path, text, ignore=None):
        if check:
            if not _same(path, text, ignore):
                stale.append(os.path.relpath(path, ROOT).replace(os.sep, "/"))
        else:
            write(path, text)

    emit(os.path.join(LATEX_DIR, "preamble.tex"), PREAMBLE)
    for name, (title, subtitle, bparts, paths) in books.items():
        known, docs, texts = set(paths), [], []
        for p in paths:
            with open(os.path.join(ROOT, *p.split("/")), encoding="utf-8") as f:
                meta, text = R._front_matter(f.read())
            texts.append(text)
            line = "; ".join(f"{k} = {v}" for k, v in meta.items()) or None
            body, doc = convert(p, text, known=known, tex_dir=LATEX_DIR,
                                base_abs=os.path.join(ROOT, *posixpath.dirname(p).split("/")),
                                book=True, pandoc=pandoc, meta_line=line)
            emit(os.path.join(LATEX_DIR, DOCS_SUBDIR, *(p[:-3] + ".tex").split("/")),
                 f"% {p}: written by scripts/build_docs_latex.py from the Markdown; do not edit.\n" + body)
            docs.append(doc)
        emit(os.path.join(LATEX_DIR, name + ".tex"),
             _book(title, subtitle, bparts, head, stamp, "scripts/build\\_docs\\_latex.py"),
             ignore=r"LaTeX edition built from commit .*? by")
        info = {"documents": len(paths), "broken_links": check_links(docs),
                "warnings": [(d.path, w) for d in docs for w in d.warnings]}
        if pdf and not check:
            info.update(compile_pdf(os.path.join(LATEX_DIR, name + ".tex"), lualatex))
            info["curly_quotes_added"] = curly_quotes_added(os.path.join(LATEX_DIR, name + ".pdf"), texts)
            info["typography_lost"] = typography_lost(os.path.join(LATEX_DIR, name + ".pdf"), texts)
        summary[name] = info
    if check:
        summary["stale"] = stale
    return summary


def build_one(src, out, pandoc, lualatex=None, pdf=False, title=None, math_tokens=False):
    with open(src, encoding="utf-8") as f:
        meta, text = R._front_matter(f.read())
    tex_dir = os.path.dirname(os.path.abspath(out))
    name = os.path.basename(src)
    body, doc = convert(name, text, known=set(), tex_dir=tex_dir,
                        base_abs=os.path.dirname(os.path.abspath(src)), book=False, pandoc=pandoc,
                        math_tokens=math_tokens)
    m = re.match(r"\s*#\s+(.+)", text)
    title = title or (m.group(1).strip() if m else name)
    tex = "\n".join([r"\documentclass[10pt,a4paper]{article}", PREAMBLE,
                     r"\fancyhead[L]{\small " + tex_escape(title) + "}",
                     r"\hypersetup{pdftitle={" + tex_escape(title) + "}}", r"\begin{document}",
                     r"{\Large\bfseries " + tex_escape(title) + r"\par}\bigskip", body,
                     r"\end{document}"]) + "\n"
    write(out, tex)
    info = {"broken_links": check_links([doc]), "warnings": doc.warnings}
    if pdf:
        info.update(compile_pdf(out, lualatex))
        info["curly_quotes_added"] = curly_quotes_added(os.path.splitext(out)[0] + ".pdf", [text])
        info["typography_lost"] = typography_lost(os.path.splitext(out)[0] + ".pdf", [text])
    return info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pandoc", default=None, help="pandoc executable (default: $PANDOC or PATH)")
    ap.add_argument("--lualatex", default=None, help="lualatex executable (default: $LUALATEX or PATH)")
    ap.add_argument("--no-pdf", action="store_true", help="write the .tex files only")
    ap.add_argument("--one", default=None, help="convert this one Markdown file")
    ap.add_argument("--out", default=None, help="with --one: the .tex file to write")
    ap.add_argument("--pdf", action="store_true", help="with --one: also compile it")
    ap.add_argument("--math-tokens", action="store_true",
                    help="with --one: set words such as D_{n,m}(s) as inline math (used for the review report)")
    ap.add_argument("--check", action="store_true",
                    help="compare the generated LaTeX with the committed files; write nothing, compile nothing")
    args = ap.parse_args(argv)
    pandoc = find_tool("pandoc", args.pandoc, "PANDOC")
    want_pdf = args.pdf if args.one else not (args.no_pdf or args.check)
    lualatex = find_tool("lualatex", args.lualatex, "LUALATEX") if want_pdf else None
    if args.one:
        out = args.out or os.path.splitext(args.one)[0] + ".tex"
        info = build_one(args.one, out, pandoc, lualatex, want_pdf, math_tokens=args.math_tokens)
        print(json.dumps({out: info}, indent=1, ensure_ascii=False, default=str))
        bad = (info["broken_links"] or info["warnings"] or info.get("missing_chars") or info.get("undefined_refs")
               or info.get("curly_quotes_added") or info.get("typography_lost"))
    else:
        summary = build_all(pandoc, lualatex, want_pdf, check=args.check)
        print(json.dumps(summary, indent=1, ensure_ascii=False, default=str))
        stale = summary.pop("stale", [])
        bad = bool(stale) or any(s["broken_links"] or s["warnings"] or s.get("missing_chars") or s.get("undefined_refs")
                  or s.get("curly_quotes_added") or s.get("typography_lost") for s in summary.values())
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
