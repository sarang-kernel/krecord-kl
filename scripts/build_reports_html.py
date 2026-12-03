"""Build a single self-contained HTML edition of the four case-study reports.

    python scripts/build_reports_html.py [--out docs_html/krecord-kl-case-studies.html]

Optional item O1 of the applications design. The edition contains the reports of
results/apps/{reliability,climate,insurance,design}/report.md in that order, with every
figure embedded as a data URI; links to the tables and figures' CSV files are shown with
their repository path. It reuses the renderer of scripts/build_docs_html.py. The YAML
front matter of each report (case id, kinds, synthetic flag) is printed as a line under
its title. Needs the optional dependency `markdown`.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import html
import os
import re
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_docs_html as B  # noqa: E402

ROOT = B.ROOT
CASES = ("reliability", "climate", "insurance", "design")


def _front_matter(text):
    m = re.match(r"^---\n(.*?)\n---\n", text, flags=re.S)
    if not m:
        return {}, text
    meta = dict(line.split(":", 1) for line in m.group(1).splitlines() if ":" in line)
    return {k.strip(): v.strip() for k, v in meta.items()}, text[m.end():]


def build(out, commit=None):
    order = [f"results/apps/{c}/report.md" for c in CASES]
    missing = [p for p in order if not os.path.exists(os.path.join(ROOT, p))]
    if missing:
        raise FileNotFoundError(f"reports missing (run the case studies): {missing}")
    known = set(order)
    sections, nav = [], []
    for p in order:
        with open(os.path.join(ROOT, p), encoding="utf-8") as f:
            meta, text = _front_matter(f.read())
        # render() reads from the repository; give it the report without its front matter, in the same
        # folder so that relative figure paths resolve
        folder = os.path.join(ROOT, os.path.dirname(p))
        with tempfile.NamedTemporaryFile("w", suffix=".md", dir=folder, delete=False, encoding="utf-8") as tmp:
            tmp.write(text)
        try:
            rel = os.path.relpath(tmp.name, ROOT).replace(os.sep, "/")
            body, heads = B.render(rel, known | {rel})
        finally:
            os.unlink(tmp.name)
        did_tmp, did = B.doc_id(rel), B.doc_id(p)
        body = body.replace(did_tmp, did)
        heads = [(i.replace(did_tmp, did), n, lv) for i, n, lv in heads]
        title = next((h[1] for h in heads if h[2] == 1), p)
        sub = "".join(f'<li><a href="#{i}">{html.escape(n)}</a></li>' for i, n, lv in heads if lv == 2)
        nav.append(f'<li><a href="#{did}">{html.escape(title)}</a>' + (f"<ol>{sub}</ol>" if sub else "") + "</li>")
        line = "; ".join(f"{k} = {v}" for k, v in meta.items())
        sections.append(f'<section class="doc" id="{did}"><div class="docpath">{html.escape(p)}'
                        + (f" &middot; {html.escape(line)}" if line else "") + f"</div>{body}</section>")
    head = commit or B._git_head()
    stamp = _dt.date.today().isoformat()
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>krecord-kl case studies</title>
<style>{B.CSS}</style></head>
<body>
<nav><h2>krecord-kl case studies</h2><ol>{''.join(nav)}</ol></nav>
<main>
<header class="edition">Single-file edition of the four case-study reports, built from commit {html.escape(head)}
on {stamp} by <span class="repo-path">scripts/build_reports_html.py</span>. The tables and the data behind each
figure are CSV files in the repository; their paths are shown where the reports name them.</header>
{''.join(sections)}
</main></body></html>
"""
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(page)
    return out, len(order)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "docs_html", "krecord-kl-case-studies.html"))
    ap.add_argument("--commit", default=None, help="commit id to print in the header (default: git rev-parse)")
    args = ap.parse_args(argv)
    out, n = build(args.out, args.commit)
    print(f"{out}: {n} reports")
    return 0


if __name__ == "__main__":
    sys.exit(main())
