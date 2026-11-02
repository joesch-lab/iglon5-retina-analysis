"""Output routing: every file lands in output/<figure>/ according to its name.

Figure scripts keep writing ``config.OUTPUT_DIR / "fig4p_centre_size_ONOFF.pdf"``; the router turns that into
``output/fig4/fig4p_centre_size_ONOFF.pdf``. A name starts with the figure it belongs to (``fig4``, ``fig6a``,
``ed11b``, ...). Files that serve several figures (no figure prefix) go to ``output/shared/``.
"""
import re
from pathlib import Path

_FIGURE = re.compile(r"^(fig|ed)(\d+)", re.IGNORECASE)
SHARED = "shared"


def figure_folder(name):
    """'fig4p_x.pdf' -> 'fig4', 'ed11a_i_source_data.csv' -> 'ed11', 'rf_stats.csv' -> 'shared'."""
    m = _FIGURE.match(Path(name).name)
    return f"{m.group(1).lower()}{int(m.group(2))}" if m else SHARED


class FigureOutput:
    def __init__(self, root):
        self.root = Path(root)

    def __truediv__(self, name):
        folder = self.root / figure_folder(name)
        folder.mkdir(parents=True, exist_ok=True)
        return folder / name

    def mkdir(self, *args, **kwargs):
        self.root.mkdir(*args, **kwargs)

    def __fspath__(self):
        return str(self.root)

    def __repr__(self):
        return f"FigureOutput({str(self.root)!r})"
