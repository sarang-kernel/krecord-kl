#!/usr/bin/env python
"""Build the documentation website of krecord-kl: a static, multi-page site in the style of a wiki.

    python scripts/build_site.py [--out site] [--commit COMMIT]

The site holds every document of the repository except the manuscripts and the material about
the original draft of the paper (see EXCLUDE): the theory, numerics and methodology, the API
reference with an outline of every module, the four case studies, the data cards, the
cross-checks, the design records, decisions and reviews, the change log, every result table
(as a page and as the raw file), every figure, every source file with line numbers, and an
inventory of the tests. Links between documents become links between pages; a link to a
repository file opens that file's page; a link to a file that is not on the site shows its path.

The output is plain HTML, CSS and JavaScript (search runs in the browser from search-index.js),
so it can be served by GitHub Pages from a branch or opened from disk.
Needs the optional dependencies `markdown` and `pygments`.
"""
from __future__ import annotations

import argparse
import ast
import csv
import datetime as _dt
import html
import io
import json
import os
import posixpath
import re
import shutil
import subprocess
import sys

import markdown
from markdown.extensions.toc import slugify_unicode
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import TextLexer, get_lexer_by_name, get_lexer_for_filename
from pygments.util import ClassNotFound

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import build_docs_html as B  # noqa: E402

SITE_NAME = "krecord-kl documentation"

# Not on the site: the manuscripts and their builds, the LaTeX and PDF editions (which contain
# them), the original source of the paper, the guide to its corrections and the list of the
# draft's errors, and the scripts that build the manuscripts.
EXCLUDE_PREFIXES = ("manuscript/", "latex/", "reference/")
EXCLUDE_FILES = {"GUIDE.md", "docs/corrections.md", "scripts/make_overleaf.py", "scripts/manuscript_diff.py",
                 "scripts/manuscript_figure.py", "scripts/manuscript_numbers.py", "scripts/revision_figures.py",
                 "scripts/revision_numbers.py", "scripts/check_manuscript_numbers.py",
                 "scripts/manuscript_xref.py"}

NAV = [
    ("Start", ["README.md", "docs/index.md"]),
    ("Mathematics", ["docs/theory.md", "docs/numerics.md", "docs/methodology.md", "docs/diagrams.md"]),
    ("Library", ["docs/api.md", "docs/api_apps.md", "@modules"]),
    ("Applications", ["docs/apps.md", "results/apps/reliability/report.md", "results/apps/climate/report.md",
                      "results/apps/insurance/report.md", "results/apps/design/report.md"]),
    ("Data", ["data/README.md", "data/cards/*"]),
    ("Verification", ["docs/verification.md", "docs/reproducibility.md", "crosscheck/r/REPORT.md",
                      "crosscheck/julia/README.md", "crosscheck/julia/REPORT.md", "crosscheck/lean/REPORT.md",
                      "crosscheck/maple/README.md", "crosscheck/*", "@tests"]),
    ("Design records", ["docs/designs/*", "docs/decisions.md", "docs/reviews.md"]),
    ("Project", ["CHANGELOG.md", "@results", "@figures", "@source", "LICENSE"]),
]
SPECIAL = {"@modules": ("Module outline", "modules.html"), "@tests": ("Test inventory", "tests.html"),
           "@results": ("Result files", "results-index.html"), "@figures": ("Figure gallery", "figures.html"),
           "@source": ("Source code", "source.html")}
CODE_EXT = {".py", ".R", ".r", ".jl", ".lean", ".sh", ".mpl", ".toml", ".cff", ".json", ".txt", ".log", ".tex", ".bib", ""}
MAX_ROWS = 1000

CSS = """
:root { --arch:#1793d0; --link:#0b6fa4; --text:#222; --muted:#555; --rule:#a2a9b1; --box:#f8f9fa; --code:#ebf1f5; --codeb:#bcd; }
* { box-sizing:border-box; }
html { background:#f6f9fc; }
body { margin:0; color:var(--text); font-family:"DejaVu Sans","Segoe UI",Arial,sans-serif; font-size:14px; line-height:1.55; }
a { color:var(--link); text-decoration:none; } a:hover { text-decoration:underline; }
#archnavbar { background:#333; border-bottom:5px solid var(--arch); height:54px; display:flex; align-items:center; padding:0 18px; }
#archnavbar .logo { color:#fff; font-size:19px; font-weight:bold; letter-spacing:.3px; margin-right:28px; white-space:nowrap; }
#archnavbar .logo span { color:var(--arch); }
#archnavbar ul { list-style:none; margin:0; padding:0; display:flex; flex-wrap:wrap; gap:2px 16px; flex:1; }
#archnavbar ul a { color:#ddd; font-size:13px; font-weight:bold; } #archnavbar ul a:hover { color:#fff; }
#search { position:relative; } #search input { width:260px; padding:5px 8px; border:1px solid #999; border-radius:2px; font-size:13px; }
#search-results { display:none; position:absolute; right:0; top:32px; width:520px; max-height:70vh; overflow:auto; background:#fff;
  border:1px solid var(--rule); box-shadow:0 4px 14px rgba(0,0,0,.18); z-index:20; font-size:13px; }
#search-results a { display:block; padding:7px 10px; border-bottom:1px solid #eee; color:var(--text); }
#search-results a:hover, #search-results a.sel { background:#eaf3ff; text-decoration:none; }
#search-results b { color:var(--link); } #search-results small { color:var(--muted); display:block; }
#wrap { display:flex; align-items:flex-start; }
#sidebar { width:13.5em; flex:none; padding:14px 10px 30px 16px; font-size:12.5px; position:sticky; top:0; max-height:100vh; overflow-y:auto; }
#sidebar h3 { font-size:12px; color:#54595d; font-weight:normal; margin:14px 0 4px; padding-bottom:2px; border-bottom:1px solid #c8ccd1; }
#sidebar ul { list-style:none; margin:0; padding:0 0 0 2px; } #sidebar li { margin:2px 0; line-height:1.3; }
#sidebar li.cur > a { font-weight:bold; color:var(--text); }
#content { flex:1; min-width:0; background:#fff; border:1px solid #a7d7f9; border-right:0; margin:14px 0 0 0; padding:16px 28px 30px; }
h1.firstHeading { font-size:1.9em; font-weight:normal; margin:0 0 2px; border-bottom:1px solid var(--rule); padding-bottom:4px; }
#siteSub { color:var(--muted); font-size:12.5px; margin-bottom:14px; }
#bodyContent h1 { font-size:1.6em; font-weight:normal; border-bottom:1px solid var(--rule); margin:1.2em 0 .5em; }
#bodyContent h2 { font-size:1.45em; font-weight:normal; border-bottom:1px solid var(--rule); margin:1.3em 0 .5em; padding-bottom:2px; }
#bodyContent h3 { font-size:1.18em; margin:1.2em 0 .4em; } #bodyContent h4 { font-size:1.05em; margin:1em 0 .3em; }
.toc { display:inline-block; background:var(--box); border:1px solid var(--rule); padding:7px 14px 7px 10px; margin:4px 0 12px; font-size:13px; min-width:18em; max-width:100%; }
.toc .toctitle { text-align:center; font-weight:bold; margin-bottom:4px; } .toc ol { margin:0; padding-left:1.6em; } .toc li { margin:1px 0; }
.toc .tocnumber { color:var(--text); padding-right:4px; }
.related { float:right; clear:right; width:17em; margin:0 0 12px 18px; background:var(--box); border:1px solid var(--rule); padding:6px 10px; font-size:12.5px; }
.related b { display:block; margin-bottom:3px; } .related ul { margin:0; padding-left:1.2em; }
.archwiki-note, blockquote { background:#dff5ff; border:1px solid #9dd8f7; margin:10px 0; padding:6px 12px; }
.archwiki-tip { background:#e4ffaf; border:1px solid #9fdc49; margin:10px 0; padding:6px 12px; }
.archwiki-warning { background:#ffdd8a; border:1px solid #f0b400; margin:10px 0; padding:6px 12px; }
code { background:var(--code); border:1px solid var(--codeb); padding:0 3px; font-family:"DejaVu Sans Mono",Consolas,monospace; font-size:12.5px; word-break:break-word; }
pre { background:var(--code); border:1px solid var(--codeb); padding:8px 10px; overflow-x:auto; font-size:12.5px; line-height:1.4; }
pre code { background:none; border:0; padding:0; }
table { border-collapse:collapse; margin:10px 0; background:var(--box); font-size:13px; }
th, td { border:1px solid var(--rule); padding:4px 8px; vertical-align:top; } th { background:#eaecf0; text-align:left; }
td.num { text-align:right; font-family:"DejaVu Sans Mono",Consolas,monospace; font-size:12px; white-space:nowrap; }
.tablewrap { overflow-x:auto; max-width:100%; }
figure { margin:14px 0; display:inline-block; border:1px solid #c8ccd1; background:#f8f9fa; padding:6px; max-width:100%; }
figure img { max-width:100%; height:auto; display:block; } figcaption { font-size:12.5px; color:var(--muted); padding-top:4px; }
.gallery { display:flex; flex-wrap:wrap; gap:12px; } .gallery figure { width:31%; min-width:260px; }
.repo-path { font-family:"DejaVu Sans Mono",Consolas,monospace; font-size:12.5px; color:#6b4a00; border-bottom:1px dotted #b08a3a; cursor:help; }
.meta { color:var(--muted); font-size:12.5px; } .crumbs { font-size:12.5px; color:var(--muted); margin-bottom:6px; }
.highlighttable { border:1px solid var(--codeb); background:var(--code); width:100%; } .highlighttable td { border:0; padding:0; }
.highlighttable .linenos { background:#dde7ee; color:#678; text-align:right; padding:0 6px; user-select:none; }
.highlighttable pre { border:0; margin:0; background:none; }
.highlighttable .linenos a { color:#678; }
.outline dt { font-family:"DejaVu Sans Mono",Consolas,monospace; font-size:12.5px; margin-top:10px; background:var(--code); border-left:3px solid var(--arch); padding:3px 8px; }
.outline dd { margin:4px 0 6px 16px; white-space:pre-wrap; font-size:13px; }
#footer { font-size:11.5px; color:var(--muted); padding:16px 28px 30px; margin-left:13.5em; }
@media (max-width: 900px) { #sidebar { display:none; } #footer { margin-left:0; } .related { float:none; width:auto; margin-left:0; } #search input { width:150px; } }
"""

MAIN_NOTE = """<div class="archwiki-note"><b>About this site.</b> This wiki documents the Python package krecord-kl, its
applications toolkit, the four case studies run with it, the data they use and the checks of its numbers. Every page is
generated from the repository by <code>scripts/build_site.py</code>; the search box at the top searches all pages, tables and
source files. The manuscripts of the paper and the material about its original draft are not part of the site.</div>
<table><thead><tr><th>To read about</th><th>Start at</th></tr></thead><tbody>
<tr><td>The mathematics: the reduction to the gamma scale, monotonicity, bounds, inversion, ECOMOR treaties</td><td><a href="docs/theory.html">Theory</a>, <a href="docs/numerics.html">Numerics</a>, <a href="docs/methodology.html">Methodology</a></td></tr>
<tr><td>Using the library: functions, parents, measures, inference, command line</td><td><a href="docs/api.html">API reference</a>, <a href="docs/api_apps.html">Toolkit API</a>, <a href="modules.html">Module outline</a></td></tr>
<tr><td>The four case studies: glass fibres, annual maxima, insurance claims, record designs</td><td><a href="docs/apps.html">Applications toolkit</a> and the four reports in the sidebar</td></tr>
<tr><td>The data: sources, licences, processing and checks</td><td><a href="data/README.html">Data</a> and the data cards</td></tr>
<tr><td>How the numbers were checked: R with MPFR, Julia with Arb, Lean 4, the test suite</td><td><a href="docs/verification.html">Verification</a>, <a href="tests.html">Test inventory</a>, <a href="docs/reproducibility.html">Reproducibility</a></td></tr>
<tr><td>Every result table, figure and source file</td><td><a href="results-index.html">Result files</a>, <a href="figures.html">Figure gallery</a>, <a href="source.html">Source code</a></td></tr>
<tr><td>Why the code is as it is: designs, reviews and decisions</td><td><a href="docs/decisions.html">Decisions</a>, <a href="docs/reviews.html">Reviews</a>, the design records in the sidebar</td></tr>
</tbody></table>
"""

SEARCH_JS = """
(function(){
  var box=document.getElementById('q'), out=document.getElementById('search-results'), root=document.body.getAttribute('data-root');
  if(!box) return;
  function esc(s){return s.replace(/[&<>]/g,function(c){return {'&':'&amp;','<':'&lt;','>':'&gt;'}[c];});}
  function run(){
    var q=box.value.toLowerCase().trim(); if(q.length<2){out.style.display='none'; return;}
    var words=q.split(/\\s+/), hits=[];
    for(var i=0;i<SEARCH.length;i++){
      var d=SEARCH[i], t=d.t.toLowerCase(), x=d.x, score=0, ok=true;
      for(var j=0;j<words.length;j++){ var w=words[j];
        if(t.indexOf(w)>=0) score+=10; else if(d.h.toLowerCase().indexOf(w)>=0) score+=4; else if(x.indexOf(w)>=0) score+=1; else {ok=false;break;} }
      if(ok) hits.push([score,d]);
    }
    hits.sort(function(a,b){return b[0]-a[0];});
    var html=''; for(var k=0;k<Math.min(hits.length,40);k++){ var d=hits[k][1], p=d.x.indexOf(words[0]), snip='';
      if(p>=0){ snip=d.x.substring(Math.max(0,p-60),p+120); }
      html+='<a href="'+root+d.u+'"><b>'+esc(d.t)+'</b><small>'+esc(d.p)+'</small>'+(snip?'<small>…'+esc(snip)+'…</small>':'')+'</a>'; }
    if(!hits.length) html='<a><small>No page contains all of these words.</small></a>';
    out.innerHTML=html; out.style.display='block';
  }
  box.addEventListener('input',run);
  box.addEventListener('keydown',function(e){ if(e.key==='Escape'){out.style.display='none';} if(e.key==='Enter'){var a=out.querySelector('a[href]'); if(a) location.href=a.href;} });
  document.addEventListener('click',function(e){ if(!document.getElementById('search').contains(e.target)) out.style.display='none'; });
})();
"""


def git(*args):
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return ""


def included(path):
    return not (path.startswith(EXCLUDE_PREFIXES) or path in EXCLUDE_FILES)


def page_url(path):
    """Site URL (relative to the site root) of the page that shows a repository file."""
    if path == "README.md":
        return "index.html"
    if path.endswith(".md"):
        return path[:-3] + ".html"
    if path.lower().endswith((".png", ".jpg", ".jpeg", ".svg", ".gif", ".pdf")):
        return path
    return path + ".html"


def rel(from_url, to_url):
    """Relative link from one site page to another."""
    return posixpath.relpath(to_url, posixpath.dirname(from_url) or ".")


def title_of(path, text=None):
    if path.endswith(".md"):
        text = text if text is not None else open(os.path.join(ROOT, path), encoding="utf-8").read()
        m = re.search(r"^#\s+(.+)$", text, re.M)
        if m:
            return re.sub(r"[`*]", "", m.group(1)).strip()
    return path


class Site:
    def __init__(self, out, commit):
        self.out, self.commit = out, commit
        self.files = sorted(f for f in git("ls-files").splitlines() if included(f))
        self.fileset = set(self.files)
        self.dirs = sorted({posixpath.dirname(f) for f in self.files if posixpath.dirname(f)} |
                           {posixpath.dirname(posixpath.dirname(f)) for f in self.files if posixpath.dirname(f)} - {""})
        self.mds = [f for f in self.files if f.endswith(".md")]
        self.nav = self._nav()
        self.search = []
        self.written = set()

    # ------------------------------------------------------------------ navigation
    def _nav(self):
        groups, placed = [], set()
        for name, items in NAV:
            entries = []
            for it in items:
                if it in SPECIAL:
                    entries.append((SPECIAL[it][0], SPECIAL[it][1], it))
                    continue
                paths = sorted(f for f in self.mds if posixpath.dirname(f) == it[:-2] and f not in placed) if it.endswith("/*") else [it]
                for p in paths:
                    if p not in self.fileset:
                        continue
                    placed.add(p)
                    entries.append((title_of(p) if p.endswith(".md") else p, page_url(p), p))
            groups.append((name, entries))
        missing = [f for f in self.mds if f not in placed]
        if missing:
            raise SystemExit(f"documents not in the site navigation: {missing}")
        return groups

    def group_of(self, key):
        for name, entries in self.nav:
            for e in entries:
                if e[2] == key:
                    return name, entries
        return None, []

    # ------------------------------------------------------------------ page frame
    def frame(self, url, title, body, key=None, subtitle=None, toc=None, crumbs=None, related=True):
        root = rel(url, "index.html")[: -len("index.html")]
        top = [("Main page", "index.html"), ("Theory", "docs/theory.html"), ("Library", "docs/api.html"),
               ("Applications", "docs/apps.html"), ("Data", "data/README.html"), ("Verification", "docs/verification.html"),
               ("Results", "results-index.html"), ("Source", "source.html")]
        nav_top = "".join(f'<li><a href="{rel(url, u)}">{html.escape(t)}</a></li>' for t, u in top)
        side = []
        for gname, entries in self.nav:
            items = "".join(f'<li{" class=cur" if e[2] == key else ""}><a href="{rel(url, e[1])}">{html.escape(e[0])}</a></li>'
                            for e in entries)
            side.append(f"<h3>{html.escape(gname)}</h3><ul>{items}</ul>")
        rel_box = ""
        if related and key is not None:
            g, entries = self.group_of(key)
            others = [e for e in entries if e[2] != key]
            if others:
                rel_box = ('<div class="related"><b>Related articles</b><ul>' +
                           "".join(f'<li><a href="{rel(url, e[1])}">{html.escape(e[0])}</a></li>' for e in others) + "</ul></div>")
        crumb = ""
        if crumbs:
            crumb = '<div class="crumbs">' + " / ".join(
                (f'<a href="{rel(url, u)}">{html.escape(t)}</a>' if u else html.escape(t)) for t, u in crumbs) + "</div>"
        toc_html = self.toc_box(toc) if toc else ""
        sub = f'<div id="siteSub">{subtitle}</div>' if subtitle else '<div id="siteSub">From the krecord-kl documentation</div>'
        page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title)} - {SITE_NAME}</title><link rel="stylesheet" href="{root}assets/site.css"><link rel="stylesheet" href="{root}assets/code.css"></head>
<body data-root="{root}">
<div id="archnavbar"><a class="logo" href="{root}index.html">krecord<span>-kl</span> docs</a><ul>{nav_top}</ul>
<div id="search"><input id="q" type="search" placeholder="Search the documentation" autocomplete="off" aria-label="Search"><div id="search-results"></div></div></div>
<div id="wrap"><div id="sidebar">{"".join(side)}</div>
<div id="content">{crumb}<h1 class="firstHeading">{html.escape(title)}</h1>{sub}<div id="bodyContent">{rel_box}{toc_html}{body}</div></div></div>
<div id="footer">Built from commit {html.escape(self.commit)} on {_dt.date.today().isoformat()} by <code>scripts/build_site.py</code>. Software under the MIT licence; the data keep the licences given on their data cards. The manuscripts are not part of this site.</div>
<script src="{root}search-index.js"></script><script src="{root}assets/search.js"></script></body></html>
"""
        self.write(url, page)

    @staticmethod
    def toc_box(tokens):
        def items(toks, prefix):
            out = []
            for i, t in enumerate(toks, 1):
                num = f"{prefix}{i}"
                sub = items(t.get("children", []), num + ".") if t.get("children") else ""
                out.append(f'<li><a href="#{t["id"]}"><span class="tocnumber">{num}</span> {t["name"]}</a>{sub}</li>')
            return "<ol>" + "".join(out) + "</ol>"
        if not tokens:
            return ""
        return f'<div class="toc"><div class="toctitle">Contents</div>{items(tokens, "")}</div>'

    def write(self, url, text, binary=False):
        p = os.path.join(self.out, *url.split("/"))
        os.makedirs(os.path.dirname(p), exist_ok=True)
        if binary:
            shutil.copyfile(text, p)
        else:
            with open(p, "w", encoding="utf-8", newline="\n") as f:
                f.write(text)
        self.written.add(url)

    def add_search(self, title, url, path, headings, text):
        plain = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", text))).strip().lower()
        self.search.append({"t": title, "u": url, "p": path, "h": " ".join(headings), "x": plain[:60000]})

    # ------------------------------------------------------------------ links
    def link_for(self, url, base, href, label):
        if href.startswith("#") or re.match(r"^[a-z][a-z0-9+.-]*:", href):
            return None
        target, _, frag = href.partition("#")
        tgt = posixpath.normpath(posixpath.join(base, target)) if target else ""
        tgt = tgt.rstrip("/")
        if tgt in self.fileset:
            dest = page_url(tgt)
        elif tgt in self.dirs:
            dest = tgt + "/index.html"
        else:
            return f'<span class="repo-path" title="repository file, not on this site: {html.escape(tgt)}">{label}</span>'
        frag = ("#" + frag) if frag and tgt.endswith(".md") else ""
        return f'<a href="{rel(url, dest)}{frag}">{label}</a>'

    # ------------------------------------------------------------------ Markdown pages
    def md_page(self, path):
        url = page_url(path)
        text = open(os.path.join(ROOT, path), encoding="utf-8").read()
        md = markdown.Markdown(extensions=["tables", "fenced_code", "sane_lists", "toc"],
                               extension_configs={"toc": {"slugify": lambda v, s: slugify_unicode(v, s), "toc_depth": "2-4"}})
        body = md.convert(B._literal_underscores(B._literal_placeholders(text)))
        body = re.sub(r"<(td|th)([^>]*)>(.*?)</\1>",
                      lambda m: f"<{m.group(1)}{m.group(2)}>{m.group(3).replace(chr(92) + '|', '|')}</{m.group(1)}>", body, flags=re.S)
        base = posixpath.dirname(path)
        body = re.sub(r'<a href="([^"]*)">(.*?)</a>',
                      lambda m: self.link_for(url, base, html.unescape(m.group(1)), m.group(2)) or m.group(0), body, flags=re.S)

        def image(m):
            alt, src = html.unescape(m.group(1)), html.unescape(m.group(2))
            tgt = posixpath.normpath(posixpath.join(base, src))
            if not os.path.exists(os.path.join(ROOT, *tgt.split("/"))):
                raise SystemExit(f"{path}: image {src} not found")
            self.write(tgt, os.path.join(ROOT, *tgt.split("/")), binary=True)
            return f'<figure><img src="{rel(url, tgt)}" alt="{html.escape(alt)}" loading="lazy"><figcaption>{html.escape(alt)}</figcaption></figure>'

        body = re.sub(r'<p><img alt="([^"]*)" src="([^"]*)" ?/?></p>', image, body)
        body = re.sub(r'<img alt="([^"]*)" src="([^"]*)" ?/?>', image, body)
        body = re.sub(r"(<table>.*?</table>)", r'<div class="tablewrap">\1</div>', body, flags=re.S)
        # the page title is the document's first heading; drop it from the body and the contents box
        body = re.sub(r"^\s*<h1[^>]*>.*?</h1>", "", body, count=1, flags=re.S)
        toks = md.toc_tokens
        if len(toks) == 1 and toks[0]["level"] == 1:
            toks = toks[0].get("children", [])
        if path == "README.md":
            body = MAIN_NOTE + body
        title = title_of(path, text)
        heads = re.findall(r"<h[2-4][^>]*>(.*?)</h[2-4]>", body)
        self.add_search(title, url, path, [re.sub(r"<[^>]+>", "", h) for h in heads], body)
        self.frame(url, title, body, key=path, subtitle=f'From the krecord-kl documentation &middot; <span class="repo-path">{html.escape(path)}</span>',
                   toc=toks if len(heads) >= 3 else None, crumbs=self.crumbs(path))

    def crumbs(self, path):
        parts = path.split("/")[:-1]
        out = [("Main page", "index.html")]
        for i in range(len(parts)):
            d = "/".join(parts[: i + 1])
            out.append((parts[i] + "/", d + "/index.html" if d in self.dirs else None))
        return out

    # ------------------------------------------------------------------ file pages
    def code_page(self, path):
        url = page_url(path)
        src = open(os.path.join(ROOT, path), encoding="utf-8", errors="replace").read()
        try:
            lexer = get_lexer_by_name("lean4") if path.endswith(".lean") else get_lexer_for_filename(path, src)
        except ClassNotFound:
            lexer = TextLexer()
        fmt = HtmlFormatter(linenos="table", anchorlinenos=True, lineanchors="L", wrapcode=True)
        n = src.count("\n") + (0 if src.endswith("\n") else 1)
        extra = ""
        if path.endswith(".py"):
            extra = self.outline(path, src, url)
        body = (f'<p class="meta">{n} lines &middot; <a href="{posixpath.basename(path)}">raw file</a>'
                f'{" &middot; outline below the listing" if extra else ""}</p><div class="tablewrap">{highlight(src, lexer, fmt)}</div>{extra}')
        self.write(path, os.path.join(ROOT, *path.split("/")), binary=True)
        self.add_search(path, url, path, [], src[:20000])
        self.frame(url, path, body, subtitle="Source file", crumbs=self.crumbs(path), related=False)

    def outline(self, path, src, url):
        try:
            tree = ast.parse(src)
        except SyntaxError:
            return ""
        items = []
        mod_doc = ast.get_docstring(tree)

        def sig(node):
            try:
                return ast.unparse(node.args)
            except Exception:  # noqa: BLE001
                return "..."

        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                items.append((f"def {node.name}({sig(node)})", ast.get_docstring(node) or "", node.lineno))
            elif isinstance(node, ast.ClassDef):
                items.append((f"class {node.name}", ast.get_docstring(node) or "", node.lineno))
                for sub in node.body:
                    if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)) and (not sub.name.startswith("_") or sub.name == "__init__"):
                        items.append((f"    {node.name}.{sub.name}({sig(sub)})", ast.get_docstring(sub) or "", sub.lineno))
        if not items and not mod_doc:
            return ""
        dl = "".join(f'<dt><a href="#L-{ln}">{html.escape(s)}</a> <span class="meta">line {ln}</span></dt><dd>{html.escape(d)}</dd>'
                     for s, d, ln in items)
        doc = f"<pre>{html.escape(mod_doc)}</pre>" if mod_doc else ""
        return f'<h2 id="outline">Outline</h2>{doc}<dl class="outline">{dl}</dl>'

    def csv_page(self, path):
        url = page_url(path)
        p = os.path.join(ROOT, *path.split("/"))
        with open(p, encoding="utf-8", errors="replace", newline="") as f:
            rows = list(csv.reader(f))
        self.write(path, p, binary=True)
        if not rows:
            body = "<p>The file is empty.</p>"
        else:
            head, data = rows[0], rows[1:]
            num = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$|^(nan|inf|-inf)$", re.I)
            th = "".join(f"<th>{html.escape(h)}</th>" for h in head)
            trs = "".join("<tr>" + "".join(f'<td{" class=num" if num.match(c.strip()) else ""}>{html.escape(c)}</td>' for c in r) + "</tr>"
                          for r in data[:MAX_ROWS])
            note = (f"All {len(data)} rows" if len(data) <= MAX_ROWS else f"The first {MAX_ROWS} of {len(data)} rows") + \
                   f", {len(head)} columns &middot; <a href=\"{posixpath.basename(path)}\">raw CSV</a>"
            body = f'<p class="meta">{note}</p><div class="tablewrap"><table><thead><tr>{th}</tr></thead><tbody>{trs}</tbody></table></div>'
            self.add_search(path, url, path, head, " ".join(head) + " " + " ".join(" ".join(r) for r in data[:50]))
        self.frame(url, path, body, subtitle="Result table" if path.startswith("results/") else "Data table", crumbs=self.crumbs(path), related=False)

    def other_page(self, path):
        """A binary file: copied as it is; an HTML page describes it."""
        self.write(path, os.path.join(ROOT, *path.split("/")), binary=True)
        if page_url(path) == path:
            return
        size = os.path.getsize(os.path.join(ROOT, *path.split("/")))
        body = f'<p>Binary file of {size:,} bytes: <a href="{posixpath.basename(path)}">download</a>.</p>'
        self.frame(page_url(path), path, body, subtitle="File", crumbs=self.crumbs(path), related=False)

    def dir_pages(self):
        for d in self.dirs:
            url = d + "/index.html"
            subdirs = sorted(x for x in self.dirs if posixpath.dirname(x) == d)
            files = [f for f in self.files if posixpath.dirname(f) == d]
            rows = [f'<tr><td><a href="{rel(url, s + "/index.html")}">{html.escape(posixpath.basename(s))}/</a></td><td>folder</td><td></td></tr>' for s in subdirs]
            for f in files:
                size = os.path.getsize(os.path.join(ROOT, *f.split("/")))
                kind = {".md": "document", ".csv": "table", ".png": "figure", ".py": "Python"}.get(posixpath.splitext(f)[1], posixpath.splitext(f)[1][1:] or "file")
                label = title_of(f) if f.endswith(".md") else posixpath.basename(f)
                rows.append(f'<tr><td><a href="{rel(url, page_url(f))}">{html.escape(posixpath.basename(f))}</a>'
                            f'{" &mdash; " + html.escape(label) if f.endswith(".md") else ""}</td><td>{kind}</td><td class=num>{size:,}</td></tr>')
            body = f'<table><thead><tr><th>Name</th><th>Kind</th><th>Bytes</th></tr></thead><tbody>{"".join(rows)}</tbody></table>'
            self.frame(url, d + "/", body, subtitle="Folder of the repository", crumbs=self.crumbs(d + "/x"), related=False)

    # ------------------------------------------------------------------ special pages
    def special_pages(self):
        # module outline: every module of src/ with its docstring and its public functions and classes
        mods = [f for f in self.files if f.startswith("src/") and f.endswith(".py")]
        parts = []
        for f in mods:
            src = open(os.path.join(ROOT, f), encoding="utf-8").read()
            tree = ast.parse(src)
            doc = (ast.get_docstring(tree) or "").split("\n\n")[0]
            names = [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and not n.name.startswith("_")]
            parts.append(f'<tr><td><a href="{rel("modules.html", page_url(f))}">{html.escape(f[4:])}</a></td><td>{html.escape(doc)}</td>'
                         f'<td>{", ".join(f"<code>{html.escape(n)}</code>" for n in names)}</td></tr>')
        body = ("<p>Every module of the package, with the first paragraph of its docstring and its public functions and classes. "
                "Each module's page has the full listing with line numbers and an outline with every signature and docstring.</p>"
                f'<div class="tablewrap"><table><thead><tr><th>Module</th><th>Purpose</th><th>Public names</th></tr></thead><tbody>{"".join(parts)}</tbody></table></div>')
        self.add_search("Module outline", "modules.html", "", [], body)
        self.frame("modules.html", "Module outline", body, key="@modules")

        # test inventory
        tests = [f for f in self.files if f.startswith("tests/") and f.endswith(".py")]
        blocks, total = [], 0
        for f in tests:
            src = open(os.path.join(ROOT, f), encoding="utf-8").read()
            tree = ast.parse(src)
            rows = []
            for n in ast.walk(tree):
                if isinstance(n, ast.FunctionDef) and n.name.startswith("test_"):
                    marks = [ast.unparse(d) for d in n.decorator_list if "mark" in ast.unparse(d)]
                    doc = ast.get_docstring(n) or ""
                    if not doc and n.body and isinstance(n.body[0], ast.Expr):
                        doc = ""
                    cm = re.search(r"^\s*#\s*(.+)$", src.splitlines()[n.lineno] if n.lineno < len(src.splitlines()) else "")
                    rows.append(f'<tr><td><a href="{rel("tests.html", page_url(f))}#L-{n.lineno}"><code>{n.name}</code></a></td>'
                                f'<td>{html.escape(", ".join(m.replace("pytest.mark.", "") for m in marks))}</td><td>{html.escape(doc or (cm.group(1) if cm else ""))}</td></tr>')
            total += len(rows)
            if rows:
                blocks.append(f'<h2 id="{slugify_unicode(f, "-")}">{html.escape(f)}</h2><p class="meta">{len(rows)} test functions</p>'
                              f'<div class="tablewrap"><table><thead><tr><th>Test</th><th>Marks</th><th>Description</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div>')
        intro = (f"<p>The test suite has {total} test functions in {len(blocks)} files (parametrized tests count once here; "
                 "pytest collects more). Tests marked <code>slow</code>, <code>data</code> or <code>network</code> are left out of the "
                 "default run; <code>pytest -q -m 'slow or data or network or not slow'</code> runs everything. "
                 '<a href="docs/verification.html">Verification</a> describes what the tests establish.</p>')
        toks = [{"id": slugify_unicode(f, "-"), "name": html.escape(f), "children": []} for f in tests]
        self.add_search("Test inventory", "tests.html", "", tests, intro + "".join(blocks))
        self.frame("tests.html", "Test inventory", intro + "".join(blocks), key="@tests", toc=toks)

        # result files
        res = [f for f in self.files if f.startswith(("results/", "crosscheck/", "data/", "tests/data/")) and not f.endswith(".md")]
        bydir = {}
        for f in res:
            bydir.setdefault(posixpath.dirname(f), []).append(f)
        blocks = []
        for d in sorted(bydir):
            lis = "".join(f'<li><a href="{rel("results-index.html", page_url(f))}">{html.escape(posixpath.basename(f))}</a></li>' for f in bydir[d])
            blocks.append(f'<h2 id="{slugify_unicode(d, "-")}"><a href="{d}/index.html">{html.escape(d)}/</a></h2><ul>{lis}</ul>')
        body = ("<p>Every result, data and cross-check file of the repository. Tables open as pages (with a link to the raw file), "
                "figures as images and logs as text.</p>" + "".join(blocks))
        self.frame("results-index.html", "Result files", body, key="@results",
                   toc=[{"id": slugify_unicode(d, "-"), "name": html.escape(d), "children": []} for d in sorted(bydir)])

        # figures
        figs = [f for f in self.files if f.lower().endswith(".png")]
        for f in figs:
            self.write(f, os.path.join(ROOT, *f.split("/")), binary=True)
        cards = "".join(f'<figure><a href="{f}"><img src="{f}" alt="{html.escape(f)}" loading="lazy"></a><figcaption>{html.escape(f)}</figcaption></figure>' for f in figs)
        self.frame("figures.html", "Figure gallery", f'<p>All {len(figs)} figures of the repository outside the manuscripts. Click a figure for full size.</p><div class="gallery">{cards}</div>', key="@figures")

        # source code
        groups = {}
        for f in self.files:
            if posixpath.splitext(f)[1] in {".py", ".R", ".r", ".jl", ".lean", ".sh", ".mpl"}:
                groups.setdefault(f.split("/")[0], []).append(f)
        blocks = []
        for g in sorted(groups):
            rows = "".join(f'<tr><td><a href="{rel("source.html", page_url(f))}">{html.escape(f)}</a></td><td class=num>'
                           f'{open(os.path.join(ROOT, f), encoding="utf-8", errors="replace").read().count(chr(10))}</td></tr>' for f in groups[g])
            blocks.append(f'<h2 id="{g}">{html.escape(g)}/</h2><table><thead><tr><th>File</th><th>Lines</th></tr></thead><tbody>{rows}</tbody></table>')
        self.frame("source.html", "Source code", "<p>Every program file on the site, with line counts. Each page shows the file with line numbers; "
                   "Python files also get an outline of their functions and classes.</p>" + "".join(blocks), key="@source",
                   toc=[{"id": g, "name": g + "/", "children": []} for g in sorted(groups)])

    # ------------------------------------------------------------------ build
    def build(self):
        if os.path.isdir(self.out):
            shutil.rmtree(self.out)
        os.makedirs(self.out)
        self.write("assets/site.css", CSS)
        self.write("assets/code.css", HtmlFormatter(style="default").get_style_defs(".highlight"))
        self.write("assets/search.js", SEARCH_JS)
        self.write(".nojekyll", "")
        for f in self.files:
            ext = posixpath.splitext(f)[1]
            if f.endswith(".md"):
                self.md_page(f)
            elif ext == ".csv":
                self.csv_page(f)
            elif ext in CODE_EXT or f in ("LICENSE",) or f.startswith(".git"):
                self.code_page(f)
            else:
                self.other_page(f)
        self.special_pages()
        self.dir_pages()
        self.write("search-index.js", "var SEARCH=" + json.dumps(self.search, ensure_ascii=False, separators=(",", ":")) + ";\n")
        leaked = [u for u in self.written if not included(u.replace(".html", "")) and u.startswith(EXCLUDE_PREFIXES)]
        if leaked:
            raise SystemExit(f"excluded files written: {leaked[:5]}")
        return {"pages": sum(1 for u in self.written if u.endswith(".html")), "files": len(self.written), "documents": len(self.mds)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "site"))
    ap.add_argument("--commit", default=None, help="commit id for the footer (default: git rev-parse)")
    a = ap.parse_args(argv)
    commit = a.commit or git("rev-parse", "--short", "HEAD").strip() or "unknown"
    info = Site(os.path.abspath(a.out), commit).build()
    print(json.dumps(info))
    return 0


if __name__ == "__main__":
    sys.exit(main())
