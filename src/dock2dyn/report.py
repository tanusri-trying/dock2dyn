"""Build a single-file HTML report from docking and MD analysis results."""
from __future__ import annotations

import base64
from datetime import date
from pathlib import Path

from jinja2 import Environment, FileSystemLoader

TEMPLATES = Path(__file__).parent / "templates"


def _embed(path: Path) -> str:
    """Read an image and return it as base64 text, so it can sit inside the HTML."""
    return base64.b64encode(path.read_bytes()).decode()


def _verdict(summary: dict) -> str:
    """One plain-language sentence about whether the ligand stayed bound."""
    if summary["distance_max"] < 4.0 and summary["contacts_mean"] > 5:
        return ("The ligand stayed in the binding pocket for the whole simulation "
                "(distance and contact criteria met).")
    return ("The ligand moved away from the starting pocket during the simulation. "
            "Check the distance and contact plots.")


def build_report(summary: dict, poses: list, plot_dir, out_path,
                 title="dock2dyn report", protein="protein", ligand="ligand",
                 smiles="") -> Path:
    """Fill the HTML template and write one self-contained report file."""
    from dock2dyn import __version__

    plot_dir = Path(plot_dir)
    images = [(name, _embed(plot_dir / name)) for name in summary["plots"]]
    env = Environment(loader=FileSystemLoader(str(TEMPLATES)), autoescape=True)
    html = env.get_template("report.html").render(
        title=title, version=__version__, date=date.today().isoformat(),
        protein=protein, ligand=ligand, smiles=smiles, poses=poses,
        s=type("S", (), summary), images=images, verdict=_verdict(summary),
    )
    out_path = Path(out_path)
    out_path.write_text(html, encoding="utf-8")
    return out_path
