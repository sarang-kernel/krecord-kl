"""Axiom audit for the KRecordKL Lean project.

1. Collect every `theorem` declared in KRecordKL/*.lean (name and namespace).
2. Write Audit.lean, which imports the library and runs `#print axioms` on each.
3. Run `lake env lean Audit.lean` and parse the output.
4. Fail (exit code 1) if any theorem depends on `sorryAx` or on an axiom outside
   the three standard ones (propext, Classical.choice, Quot.sound).

5. Scan the sources for the keywords `sorry`, `admit` and `axiom` (outside comments).
6. Write Statements.lean (`#check @name` for every theorem) and save the elaborated
   statements to statements_output.txt.

Outputs: Audit.lean, audit_output.txt (raw), audit_axioms.csv (theorem, axioms, status),
Statements.lean, statements_output.txt.
Usage (from crosscheck/lean): python audit.py [path-to-lake]
"""
import csv
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent
STANDARD = {"propext", "Classical.choice", "Quot.sound"}


def collect():
    names = []
    for f in sorted((ROOT / "KRecordKL").glob("*.lean")):
        ns = None
        for line in f.read_text(encoding="utf-8").splitlines():
            m = re.match(r"^namespace\s+(\S+)", line)
            if m:
                ns = m.group(1)
            m = re.match(r"^theorem\s+(\S+)", line)
            if m:
                full = f"{ns}.{m.group(1)}" if ns else m.group(1)
                names.append((f.name, full))
    return names


def main():
    lake = sys.argv[1] if len(sys.argv) > 1 else "lake"
    names = collect()
    lines = ["import KRecordKL", ""]
    lines += [f"#print axioms {n}" for _, n in names]
    (ROOT / "Audit.lean").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    proc = subprocess.run([lake, "env", "lean", "Audit.lean"], cwd=ROOT,
                          capture_output=True, text=True, encoding="utf-8")
    out = proc.stdout + proc.stderr
    (ROOT / "audit_output.txt").write_text(out, encoding="utf-8", newline="\n")
    found = {}
    for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        found[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    for m in re.finditer(r"'([^']+)' does not depend on any axioms", out):
        found[m.group(1)] = []
    rows, bad = [], 0
    for fname, n in names:
        ax = found.get(n)
        if ax is None:
            status = "MISSING"
        elif "sorryAx" in ax:
            status = "SORRY"
        elif set(ax) - STANDARD:
            status = "NONSTANDARD"
        else:
            status = "ok"
        bad += status != "ok"
        rows.append((fname, n, " ".join(ax or []), status))
    with open(ROOT / "audit_axioms.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(["file", "theorem", "axioms", "status"])
        wr.writerows(rows)
    # keyword scan (line comments and block comments removed first)
    hits = []
    for f in sorted((ROOT / "KRecordKL").glob("*.lean")) + [ROOT / "KRecordKL.lean"]:
        text = f.read_text(encoding="utf-8")
        text = re.sub(r"/-.*?-/", "", text, flags=re.S)
        text = re.sub(r"--.*", "", text)
        for kw in ("sorry", "admit", "axiom"):
            if re.search(rf"\b{kw}\b", text):
                hits.append((f.name, kw))
    # elaborated statements
    st = ["import KRecordKL", "", "set_option pp.funBinderTypes true", ""]
    st += [f"#check @{n}" for _, n in names]
    (ROOT / "Statements.lean").write_text("\n".join(st) + "\n", encoding="utf-8", newline="\n")
    p2 = subprocess.run([lake, "env", "lean", "Statements.lean"], cwd=ROOT,
                        capture_output=True, text=True, encoding="utf-8")
    (ROOT / "statements_output.txt").write_text(p2.stdout + p2.stderr, encoding="utf-8", newline="\n")
    print(f"lean exit code {proc.returncode}; theorems {len(names)}; not ok {bad}; "
          f"keyword hits {hits}; statements exit code {p2.returncode}")
    bad += len(hits) + (p2.returncode != 0)
    for r in rows:
        if r[3] != "ok":
            print("  ", r)
    return 0 if (bad == 0 and proc.returncode == 0) else 1


if __name__ == "__main__":
    sys.exit(main())
