"""Trajectory analysis: RMSD, RMSF, radius of gyration, ligand contacts."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw plots to files, no window needed
import matplotlib.pyplot as plt
import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis import align, rms

LIGAND_SEL = "resname UNL or resname BNZ"


def load(topology, trajectory) -> mda.Universe:
    """Open a trajectory together with a structure file."""
    return mda.Universe(str(topology), str(trajectory))


def compute_rmsd(u: mda.Universe) -> dict:
    """RMSD of the protein backbone and of the ligand (after fitting the protein)."""
    r = rms.RMSD(u, u, select="backbone", groupselections=[LIGAND_SEL])
    r.run()
    data = r.results.rmsd
    return {"time_ps": data[:, 1], "protein": data[:, 2], "ligand": data[:, 3]}


def compute_rmsf(u: mda.Universe) -> dict:
    """Per-residue flexibility from C-alpha atoms."""
    u.trajectory[0]
    align.AlignTraj(u, u, select="backbone", in_memory=True).run()
    ca = u.select_atoms("protein and name CA")
    r = rms.RMSF(ca).run()
    return {"resid": ca.resids, "rmsf": r.results.rmsf}


def compute_rg(u: mda.Universe) -> dict:
    """Radius of gyration of the protein over time."""
    protein = u.select_atoms("protein")
    times, rg = [], []
    for ts in u.trajectory:
        times.append(ts.time)
        rg.append(protein.radius_of_gyration())
    return {"time_ps": np.array(times), "rg": np.array(rg)}


def compute_contacts(u: mda.Universe, cutoff: float = 4.0) -> dict:
    """Protein atoms within `cutoff` A of the ligand, and distance to the pocket."""
    lig = u.select_atoms(LIGAND_SEL)
    u.trajectory[0]
    pocket = u.select_atoms("protein and around 5 group lig", lig=lig)
    pocket_res = u.select_atoms("resid " + " ".join(map(str, pocket.resids)))
    near = u.select_atoms(f"protein and around {cutoff} group lig",
                          lig=lig, updating=True)
    times, n_contacts, dist = [], [], []
    for ts in u.trajectory:
        times.append(ts.time)
        n_contacts.append(len(near))
        dist.append(np.linalg.norm(lig.center_of_geometry()
                                   - pocket_res.center_of_geometry()))
    return {"time_ps": np.array(times), "contacts": np.array(n_contacts),
            "distance": np.array(dist)}


def _plot(x, ys, labels, xlabel, ylabel, title, path):
    fig, ax = plt.subplots(figsize=(6, 3.6), dpi=150)
    for y, label in zip(ys, labels):
        ax.plot(x, y, label=label, lw=1.4)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    if len(ys) > 1:
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def run_analysis(topology, trajectory, outdir) -> dict:
    """Run every analysis, save PNG plots, and return summary numbers."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    u = load(topology, trajectory)

    rmsd = compute_rmsd(u)
    _plot(rmsd["time_ps"], [rmsd["protein"], rmsd["ligand"]],
          ["Protein backbone", "Ligand"], "Time (ps)", "RMSD (A)", "RMSD",
          outdir / "rmsd.png")

    rg = compute_rg(u)
    _plot(rg["time_ps"], [rg["rg"]], ["Rg"], "Time (ps)", "Rg (A)",
          "Protein radius of gyration", outdir / "rg.png")

    ct = compute_contacts(u)
    _plot(ct["time_ps"], [ct["contacts"]], ["Contacts"], "Time (ps)",
          "Protein atoms within 4 A", "Protein-ligand contacts",
          outdir / "contacts.png")
    _plot(ct["time_ps"], [ct["distance"]], ["Distance"], "Time (ps)",
          "Distance (A)", "Ligand distance from pocket centre",
          outdir / "distance.png")

    rf = compute_rmsf(u)
    _plot(rf["resid"], [rf["rmsf"]], ["RMSF"], "Residue", "RMSF (A)",
          "Per-residue fluctuation", outdir / "rmsf.png")

    return {
        "frames": len(u.trajectory),
        "length_ps": float(rmsd["time_ps"][-1]),
        "protein_rmsd_mean": float(rmsd["protein"].mean()),
        "ligand_rmsd_mean": float(rmsd["ligand"].mean()),
        "rg_mean": float(rg["rg"].mean()),
        "contacts_mean": float(ct["contacts"].mean()),
        "distance_max": float(ct["distance"].max()),
        "plots": ["rmsd.png", "rg.png", "contacts.png", "distance.png", "rmsf.png"],
    }
