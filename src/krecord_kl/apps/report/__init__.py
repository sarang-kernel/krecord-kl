"""Report layer: style, figures with CSVs, tables, the raw-data guard, Markdown reports, lint.

matplotlib and pandas are imported lazily by the functions that need them."""
from .tables import RawDataError, RawGuard, write_table
from .figures import save_figure
from .style import PALETTE, apply_style, panel_letter
from .markdown import Report
from .lint import lint

__all__ = ["RawDataError", "RawGuard", "write_table", "save_figure", "PALETTE", "apply_style", "panel_letter",
           "Report", "lint"]
