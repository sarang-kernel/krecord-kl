"""Markdown reports with the fixed section order, a key: value header block, table and figure
indexes, and provenance."""
from __future__ import annotations

import csv
import math
from pathlib import Path

from .._io import write_rows
from ..transforms import FIXED_SENTENCE

SECTIONS = ("Decision", "Domain results", "Gates", "Coordinate", "What the measure adds", "What it cannot do",
            "Provenance")
TEMPLATES = ("F", "D", "data-free", "none")
SOURCES = ("data", "data-free")


def _round(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return str(v)
    if v == "" or math.isnan(x):
        return ""
    if x == 0 or math.isinf(x):
        return str(x) if math.isinf(x) else "0"
    if float(x).is_integer() and abs(x) < 1e12:
        return str(int(x))
    return f"{x:.4g}"


def _md_table(csv_path, max_rows=60):
    with open(csv_path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        return ""
    head, body = rows[0], rows[1:]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in body[:max_rows]:
        out.append("| " + " | ".join(_round(v).replace("|", "/") for v in r) + " |")
    if len(body) > max_rows:
        out.append(f"\n*{len(body) - max_rows} further rows in the CSV.*")
    return "\n".join(out)


class Report:
    def __init__(self, case_id, title, kinds, synthetic):
        self.case_id, self.title, self.kinds, self.synthetic = case_id, title, list(kinds), bool(synthetic)
        self.blocks = {s: [] for s in SECTIONS}
        self.extra = {}
        self.tables, self.figures = [], []
        self.missing_rows = []
        self.prov_rows = []
        self.out = None
        self.guard = None

    def set_guard(self, guard):
        """Raw-data guard applied to the report's text before it is written (review finding O13)."""
        self.guard = guard
        return self

    def _add(self, heading, text):
        if heading in self.blocks:
            self.blocks[heading].append(text)
        else:
            self.extra.setdefault(heading, []).append(text)

    def bind(self, out_dir):
        """Directory the report, its tables and its figures live in; paths are stored relative to it."""
        self.out = Path(out_dir)
        return self

    def limits_section(self, decision, adds, cannot):
        self._add("Decision", decision)
        self._add("What the measure adds", adds)
        self._add("What it cannot do", cannot)

    def gates_section(self, gates, intro=""):
        lines = [intro] if intro else []
        for series, g in gates.items():
            lines.append(f"Verdict ({series}): {g.verdict}")
            lines += [f"- {ln}" for ln in g.lines]
            lines += [f"- note: {n}" for n in getattr(g, "notes", ())]
            lines.append("")
        self._add("Gates", "\n".join(lines))

    def section(self, heading, text):
        self._add(heading, text)

    def _rel(self, path):
        p = Path(path)
        return p.resolve().relative_to(self.out.resolve()).as_posix() if self.out else p.as_posix()

    def table(self, path, caption, *, template, source, measure, section="Domain results"):
        if template not in TEMPLATES or source not in SOURCES or measure not in ("yes", "no"):
            raise ValueError("template, source or measure flag not recognised")
        rel = self._rel(path)
        self.tables.append({"name": rel, "caption": caption, "template": template, "measure": measure,
                            "source": source})
        label = {"F": "Template F: threshold fixed in advance", "D": "Template D: threshold chosen from the data",
                 "data-free": "data-free", "none": ""}[template]
        head = f"**Table `{rel}`.** {caption}" + (f" ({label})" if label else "")
        self._add(section, head + "\n\n" + _md_table(path))

    def figure(self, path, caption, section="Domain results"):
        rel = self._rel(path)
        self.figures.append({"name": rel, "csv": rel[:-4] + ".csv", "caption": caption})
        self._add(section, f"![{caption}]({rel})\n\n*Figure `{rel}`.* {caption}")

    def missing(self, dataset_id, reason, required):
        self.missing_rows.append({"dataset_id": dataset_id, "required": required, "reason": reason})

    def provenance(self, rows):
        self.prov_rows += [{"key": k, "value": v} for k, v in rows]

    def write(self, path=None):
        out = Path(path) if path is not None else self.out
        if out is None:
            raise ValueError("no output directory")
        if self.guard is not None:
            for heading, blocks in list(self.blocks.items()) + list(self.extra.items()):
                for i, b in enumerate(blocks):
                    self.guard.check_text(f"report text '{heading}' block {i + 1}", b)
            for kind, items in (("table", self.tables), ("figure", self.figures)):
                for it in items:
                    self.guard.check_text(f"{kind} caption {it.get('name')}", it.get("caption"))
        self.out = out
        out.mkdir(parents=True, exist_ok=True)
        write_rows(out / "tables" / "index.csv", ["name", "caption", "template", "measure", "source"], self.tables)
        write_rows(out / "figures" / "index.csv", ["name", "csv", "caption"], self.figures)
        write_rows(out / "provenance.csv", ["key", "value"], self.prov_rows)
        L = ["---", f"case_id: {self.case_id}", f"kinds: {','.join(self.kinds)}",
             f"synthetic: {'true' if self.synthetic else 'false'}", "---", "", f"# {self.title}", ""]
        if self.synthetic:
            L += ["## SYNTHETIC DATA: not a result", "",
                  "This report was produced from synthetic data for testing. No number in it describes a real data set.", ""]
        adds = list(self.blocks["What the measure adds"])
        adds.append("\n".join(f"> {FIXED_SENTENCE[k]}" for k in self.kinds))
        blocks = dict(self.blocks)
        blocks["What the measure adds"] = adds
        prov = ["The environment, data hashes, seeds and fixed choices are in `provenance.csv`; warnings and "
                "timings are in `run_log.txt`."]
        if self.missing_rows:
            prov.append("\n".join(f"- missing data set `{m['dataset_id']}` ({'required' if m['required'] else 'optional'}): "
                                  f"{m['reason']}" for m in self.missing_rows))
        blocks["Provenance"] = list(self.blocks["Provenance"]) + prov
        for s in SECTIONS[:-1]:
            L += [f"## {s}", ""] + [b.rstrip() + "\n" for b in blocks[s]] + [""]
        for h, bl in self.extra.items():
            L += [f"## {h}", ""] + [b.rstrip() + "\n" for b in bl] + [""]
        L += ["## Provenance", ""] + [b.rstrip() + "\n" for b in blocks["Provenance"]]
        text = "\n".join(L).rstrip() + "\n"
        p = out / "report.md"
        p.write_bytes(text.encode("utf-8"))
        return p
