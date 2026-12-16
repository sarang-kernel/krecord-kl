"""Fixed-format writer, manifest, data cards and per-case provenance rows."""
from __future__ import annotations

import csv
import hashlib
import io
import math
import platform
import subprocess
import sys
from pathlib import Path

from .._io import fmt, sha256_file, write_rows
from .registry import DATASETS, ManifestRow


def manifest_path(cache):
    return Path(cache).parent / "manifest.csv"


def cards_dir(cache):
    return Path(cache).parent / "cards"


def read_manifest(cache):
    p = manifest_path(cache)
    if not p.is_file():
        return []
    with open(p, newline="", encoding="utf-8") as fh:
        out = []
        for r in csv.DictReader(fh):
            r["authority"] = r["authority"] == "true"
            r["bytes"] = int(r["bytes"] or 0)
            r["rows"] = int(r["rows"] or 0)
            out.append(ManifestRow(**r))
        return out


def write_manifest(cache, rows):
    cols = ManifestRow.columns_order()
    rows = sorted(rows, key=lambda r: (r.dataset_id, r.role, r.file))
    write_rows(manifest_path(cache), cols, [{c: getattr(r, c) for c in cols} for r in rows])


def write_card(cache, spec, rows, extra):
    """data/cards/<id>.md: title, source, access, licence, variables, size, issues, transform, use."""
    raw = [r for r in rows if r.role == "raw"]
    proc = [r for r in rows if r.role == "processed"]
    lines = [f"# {spec.title}", "", f"- **Identifier:** `{spec.id}` ({'required' if spec.required else 'optional'})",
             f"- **Source and citation:** {spec.citation}",
             f"- **Access:** {spec.access}; host `{spec.host}`" + (f"; URL `{raw[0].source_url}`" if raw else ""),
             f"- **Licence and terms:** {raw[0].licence_field if raw else spec.terms} "
             f"(read from {raw[0].licence_source if raw else 'design-time knowledge'})",
             "- **Variables:** " + ", ".join(f"`{k}` ({v})" for k, v in spec.variables.items()),
             f"- **Size:** {proc[0].rows if proc else 'unknown'} rows; columns {proc[0].columns if proc else ''}",
             "- **Known issues:** " + "; ".join(spec.known_issues),
             f"- **Transform:** {proc[0].transform if proc else ''}",
             f"- **Version or end date:** {raw[0].version_or_end if raw else ''}",
             f"- **Retrieved (UTC):** {raw[0].retrieved_utc if raw else ''}"]
    for k, v in extra.items():
        lines += ["", f"## {k}", "", v.strip()]
    p = cards_dir(cache) / f"{spec.id}.md"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return p


def _git_commit():
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10,
                           cwd=Path(__file__).resolve().parent)
        return r.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def _git_code_state():
    """'clean' when src/ and pyproject.toml match the commit, else the number of modified files."""
    try:
        here = Path(__file__).resolve().parent
        top = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True, timeout=10,
                             cwd=here).stdout.strip()
        if not top:
            return "unknown"
        r = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no", "--", "src", "pyproject.toml"],
                           capture_output=True, text=True, timeout=10, cwd=top)
        n = len([ln for ln in r.stdout.splitlines() if ln.strip()])
        return "clean" if n == 0 else f"modified ({n} files of src/ or pyproject.toml differ from the commit)"
    except Exception:
        return "unknown"


def src_tree_sha256(package=None):
    """Content identifier of the code: SHA-256 over the sorted list of (path, SHA-256) of the .py files of the
    krecord_kl package, with line endings normalised to LF. A copy without git history (an archive) can
    recompute it and compare it with provenance.csv (review finding O27)."""
    pkg = Path(package) if package else Path(__file__).resolve().parents[2]
    h = hashlib.sha256()
    for p in sorted(pkg.rglob("*.py"), key=lambda q: q.relative_to(pkg).as_posix()):
        data = p.read_bytes().replace(b"\r\n", b"\n")
        h.update(f"{p.relative_to(pkg).as_posix()}\0{hashlib.sha256(data).hexdigest()}\n".encode())
    return h.hexdigest()


def environment_rows():
    """Versions and platform for provenance.csv."""
    from ... import __version__
    rows = [("krecord_kl", __version__), ("git_commit", _git_commit()), ("git_code_state", _git_code_state()),
            ("src_sha256", src_tree_sha256()),
            ("platform", platform.platform()),
            ("python", sys.version.split()[0])]
    for mod in ("numpy", "scipy", "mpmath", "pandas", "matplotlib", "rdata"):
        try:
            m = __import__(mod)
            rows.append((mod, getattr(m, "__version__", "unknown")))
        except ImportError:
            rows.append((mod, "not installed"))
    return rows
