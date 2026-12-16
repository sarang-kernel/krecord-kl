"""Build a single self-contained HTML edition of the documentation.

    python scripts/build_docs_html.py [--out docs_html/krecord-kl-documentation.html]

The edition contains README.md and GUIDE.md followed by every document listed in docs/index.md, in
that order. Links between documents become links inside the file, and figures are
embedded as data URIs, so the file can be read offline and forwarded on its own.
Needs the optional dependency `markdown` (pip install "krecord-kl[docs]").
"""
from __future__ import annotations

import argparse
import base64
import datetime as _dt
import html
import os
import posixpath
import re
import subprocess
import sys

import markdown
from markdown.extensions.toc import slugify_unicode

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CSS = """
:root { --fg:#1b1f24; --muted:#59636e; --rule:#d0d7de; --bg-code:#f6f8fa; --accent:#0b5cad; }
* { box-sizing: border-box; }
body { margin:0; font-family: "Segoe UI", system-ui, -apple-system, Helvetica, Arial, sans-serif;
       color:var(--fg); line-height:1.5; font-size:15px; }
nav { position:fixed; top:0; left:0; bottom:0; width:300px; overflow-y:auto; padding:18px 16px;
      border-right:1px solid var(--rule); background:#fbfcfd; font-size:13px; }
nav h2 { font-size:14px; margin:0 0 8px 0; }
nav a { color:var(--fg); text-decoration:none; }
nav a:hover { color:var(--accent); text-decoration:underline; }
nav ol { padding-left:18px; margin:4px 0; }
nav ol ol { font-size:12px; color:var(--muted); }
nav li { margin:2px 0; }
main { margin-left:300px; padding:24px 48px 80px 48px; max-width:1180px; }
section.doc { border-top:3px solid var(--rule); padding-top:12px; margin-top:40px; }
section.doc:first-of-type { border-top:none; margin-top:0; }
.docpath { font-family: Consolas, "Courier New", monospace; font-size:12px; color:var(--muted); }
h1 { font-size:26px; margin:6px 0 14px 0; }
h2 { font-size:20px; margin-top:28px; border-bottom:1px solid var(--rule); padding-bottom:4px; }
h3 { font-size:17px; margin-top:22px; }
h4 { font-size:15px; }
code { font-family: Consolas, "Courier New", monospace; font-size:0.92em; background:var(--bg-code);
       padding:1px 4px; border-radius:3px; }
pre { background:var(--bg-code); padding:10px 12px; overflow-x:auto; border-radius:4px; line-height:1.4; }
pre code { padding:0; background:none; }
table { border-collapse:collapse; margin:12px 0; font-size:13.5px; display:block; overflow-x:auto; }
th, td { border:1px solid var(--rule); padding:4px 8px; vertical-align:top; }
th { background:#f3f5f7; text-align:left; }
img { max-width:100%; height:auto; border:1px solid var(--rule); padding:4px; background:#fff; }
figure { margin:14px 0; }
figcaption { font-size:13px; color:var(--muted); margin-top:4px; }
a { color:var(--accent); }
.repo-path { font-family: Consolas, "Courier New", monospace; font-size:0.92em; }
header.edition { font-size:12.5px; color:var(--muted); border-bottom:1px solid var(--rule);
                 padding-bottom:8px; margin-bottom:18px; }
@media print { nav { display:none; } main { margin-left:0; max-width:none; padding:0 12mm; }
               section.doc { page-break-before:always; } section.doc:first-of-type { page-break-before:auto; } }
"""


def doc_order():
    """README.md and GUIDE.md, then the documents in the order of the table in docs/index.md."""
    order = ["README.md", "GUIDE.md", "docs/index.md"]
    with open(os.path.join(ROOT, "docs", "index.md"), encoding="utf-8") as f:
        for target in re.findall(r"\]\(([^)#]+\.md)\)", f.read()):
            p = posixpath.normpath(posixpath.join("docs", target))
            if p not in order:
                order.append(p)
    return order


def doc_id(path):
    return "doc-" + re.sub(r"[^a-z0-9]+", "-", path.lower().replace(".md", "")).strip("-")


def _git_head():
    """Short commit id of the sources, with "-dirty" when the working tree has changes."""
    try:
        out = subprocess.run(["git", "describe", "--always", "--dirty", "--abbrev=7"], cwd=ROOT,
                             capture_output=True, text=True, timeout=20)
        return out.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def _data_uri(path):
    ext = os.path.splitext(path)[1].lower().lstrip(".")
    mime = {"png": "image/png", "jpg": "image/jpeg", "jpeg": "image/jpeg", "svg": "image/svg+xml"}.get(ext)
    with open(path, "rb") as f:
        return f"data:{mime};base64," + base64.b64encode(f.read()).decode("ascii")


def render(path, known, text=None):
    """Render one document; return (html, headings) with ids prefixed by the document id. With `text`,
    that text is rendered in place of the file's (links and images still resolve from `path`)."""
    did = doc_id(path)

    def slug(value, sep):
        return did + "--" + slugify_unicode(value, sep)

    md = markdown.Markdown(extensions=["tables", "fenced_code", "sane_lists", "toc"],
                           extension_configs={"toc": {"slugify": slug, "toc_depth": "2-3"}})
    if text is None:
        with open(os.path.join(ROOT, path), encoding="utf-8") as f:
            text = f.read()
    body = md.convert(_literal_underscores(_literal_placeholders(text)))
    # GitHub-style tables allow an escaped pipe inside a cell, including inside code
    body = re.sub(r"<(td|th)([^>]*)>(.*?)</\1>", lambda m: f"<{m.group(1)}{m.group(2)}>{m.group(3).replace(chr(92) + '|', '|')}</{m.group(1)}>",
                  body, flags=re.S)
    base = posixpath.dirname(path)

    def fix_anchor(m):
        href, text = html.unescape(m.group(1)), m.group(2)
        if href.startswith("#"):
            return f'<a href="#{did}--{href[1:]}">{text}</a>'
        if re.match(r"^[a-z][a-z0-9+.-]*:", href):
            return m.group(0)
        target, _, frag = href.partition("#")
        tgt = posixpath.normpath(posixpath.join(base, target))
        if tgt in known:
            return f'<a href="#{(doc_id(tgt) + "--" + frag) if frag else doc_id(tgt)}">{text}</a>'
        # a repository file that is not part of this edition: show its path, not a dead link
        return f'<span class="repo-path" title="repository file: {html.escape(tgt)}">{text}</span>'

    body = re.sub(r'<a href="([^"]*)">(.*?)</a>', fix_anchor, body, flags=re.S)

    def figure(m):
        alt, src = html.unescape(m.group(1)), html.unescape(m.group(2))
        p = os.path.join(ROOT, *posixpath.normpath(posixpath.join(base, src)).split("/"))
        if not os.path.exists(p):
            raise FileNotFoundError(f"{path}: image {src} not found")
        return (f'<figure><img src="{_data_uri(p)}" alt="{html.escape(alt)}">'
                f'<figcaption>{html.escape(alt)}</figcaption></figure>')

    # Python-Markdown renders a standalone image as <p><img alt=".." src=".." /></p>
    body = re.sub(r'<p><img alt="([^"]*)" src="([^"]*)" ?/?></p>', figure, body)
    left = re.findall(r'<img [^>]*src="(?!data:)([^"]*)"', body)
    if left:
        raise ValueError(f"{path}: images not embedded (an image must be a paragraph of its own): {left}")
    heads = [(t["id"], t["name"], t["level"]) for t in _flatten(md.toc_tokens)]
    return body, heads


HTML_TAGS = frozenset("""a abbr b blockquote br code dd del details div dl dt em h1 h2 h3 h4 h5 h6 hr i img
    ins kbd li ol p pre q s samp small span strong sub summary sup table tbody td th thead tr u ul""".split())


VOID_TAGS = frozenset({"br", "hr", "img"})
_LIST_ITEM = re.compile(r"^ {0,3}(?:[-*+]|\d+[.)])\s")


def code_mask(lines):
    """True for each line inside a fenced (``` or ~~~) or indented code block.

    An indented block is a run of lines indented by four or more spaces (or a tab) that
    follows a blank line and is not the continuation of a list item."""
    mask, fence, in_list, prev_blank = [], None, False, True
    for line in lines:
        s = line.lstrip()
        if fence:
            mask.append(True)
            if s.startswith(fence):
                fence = None
            continue
        if s.startswith("```") or s.startswith("~~~"):
            fence = s[:3]
            mask.append(True)
            prev_blank = False
            continue
        blank = not line.strip()
        indented = line.startswith("    ") or line.startswith("\t")
        if blank:
            mask.append(False)
        elif indented and not in_list and (prev_blank or (mask and mask[-1])):
            mask.append(True)
        else:
            mask.append(False)
            if _LIST_ITEM.match(line):
                in_list = True
            elif not indented:
                in_list = False
        prev_blank = blank
    return mask


def _placeholder(m, rest):
    close, name, attrs = m.group(1), m.group(2), m.group(3) or ""
    low = name.lower()
    if low not in HTML_TAGS:
        return f"&lt;{close}{name}{attrs}&gt;"          # also <file name>, which is no HTML
    if not close and low not in VOID_TAGS and f"</{low}>" not in rest.lower():
        return f"&lt;{name}&gt;"          # a tag name with no closing tag, as in "order <b>"
    return m.group(0)


def _literal_placeholders(text):
    """Show placeholders such as <pkg> or <name> literally, outside code.

    The documents write file-name patterns like data/cards/<id>.md. A Markdown renderer
    passes <id> through as an HTML tag, which a browser hides; only real tag names with
    their closing tag (or void tags such as <br>) stay."""
    lines = text.split("\n")
    mask = code_mask(lines)
    out = []
    for line, code in zip(lines, mask):
        if code:
            out.append(line)
            continue
        parts = re.split(r"(`+[^`]*`+)", line)
        for i in range(0, len(parts), 2):
            parts[i] = re.sub(r"<(/?)([A-Za-z][\w-]*)((?:\s[^<>]*)?)>",
                              lambda m, p=parts[i]: _placeholder(m, p[m.end():]), parts[i])
        out.append("".join(parts))
    return "\n".join(out)


def _literal_underscores(text):
    """Escape underscores outside code and link targets.

    The documents never use underscores for emphasis. They appear in notation such as
    F̄_{n,k}, where Python-Markdown would open an emphasis after the combining accent."""
    lines = text.split("\n")
    out = []
    for line, code in zip(lines, code_mask(lines)):
        if code:
            out.append(line)
            continue
        parts = re.split(r"(`+[^`]*`+|\]\([^)]*\))", line)
        for i in range(0, len(parts), 2):
            parts[i] = re.sub(r"(?<!\\)_", r"\\_", parts[i])
        out.append("".join(parts))
    return "\n".join(out)


def _flatten(tokens):
    for t in tokens:
        yield t
        yield from _flatten(t.get("children", []))


def build(out, commit=None):
    order = doc_order()
    missing = [p for p in order if not os.path.exists(os.path.join(ROOT, p))]
    if missing:
        raise FileNotFoundError(f"documents listed but missing: {missing}")
    known = set(order)
    sections, nav = [], []
    for p in order:
        body, heads = render(p, known)
        title = next((h[1] for h in heads if h[2] == 1), p)
        sub = "".join(f'<li><a href="#{i}">{html.escape(n)}</a></li>' for i, n, lv in heads if lv == 2)
        nav.append(f'<li><a href="#{doc_id(p)}">{html.escape(title)}</a>'
                   + (f"<ol>{sub}</ol>" if sub else "") + "</li>")
        sections.append(f'<section class="doc" id="{doc_id(p)}"><div class="docpath">{html.escape(p)}</div>'
                        f"{body}</section>")
    head = commit or _git_head()
    stamp = _dt.date.today().isoformat()
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>krecord-kl documentation</title>
<style>{CSS}</style></head>
<body>
<nav><h2>krecord-kl documentation</h2><ol>{''.join(nav)}</ol></nav>
<main>
<header class="edition">By Sarang Vehale. Single-file edition of the repository documentation, built from commit {html.escape(head)}
on {stamp} by <span class="repo-path">scripts/build_docs_html.py</span>. Links to repository files
(source code, results, tests) are shown with their path; open them in the repository.</header>
{''.join(sections)}
</main></body></html>
"""
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(page)
    return out, len(order)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "docs_html", "krecord-kl-documentation.html"))
    ap.add_argument("--commit", default=None, help="commit id to print in the header (default: git rev-parse)")
    args = ap.parse_args(argv)
    out, n = build(args.out, args.commit)
    print(f"{out}: {n} documents")
    return 0


if __name__ == "__main__":
    sys.exit(main())
