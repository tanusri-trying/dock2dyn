"""Docking step: prepare inputs, run AutoDock Vina, parse the results."""
from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Pose:
    mode: int
    affinity: float  # kcal/mol, more negative = better


def _run(cmd: list[str]) -> str:
    """Run an external program and stop with a clear message if it fails."""
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{result.stderr}")
    return result.stdout


def prepare_receptor(pdb, out) -> Path:
    """Protein PDB -> rigid receptor PDBQT (adds hydrogens)."""
    _run(["obabel", str(pdb), "-O", str(out), "-xr", "-h"])
    return Path(out)


def prepare_ligand(smiles: str, out) -> Path:
    """SMILES string -> 3D ligand PDBQT."""
    _run(["obabel", f"-:{smiles}", "--gen3d", "-h", "-O", str(out)])
    return Path(out)


def centroid(path) -> tuple[float, float, float]:
    """Geometric centre of the first model in a PDB/PDBQT file."""
    xyz = []
    for line in open(path):
        if line.startswith("ENDMDL") and xyz:
            break
        if line.startswith(("ATOM", "HETATM")):
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    x, y, z = np.array(xyz).mean(axis=0)
    return round(float(x), 3), round(float(y), 3), round(float(z), 3)


def parse_vina_log(text: str) -> list[Pose]:
    """Read the results table that Vina prints."""
    poses = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0].isdigit():
            try:
                poses.append(Pose(int(parts[0]), float(parts[1])))
            except ValueError:
                continue
    return poses


def run_vina(receptor, ligand, center, out, size=(20, 20, 20),
             exhaustiveness=8, num_modes=9, seed=42) -> list[Pose]:
    """Dock a ligand and return the ranked poses."""
    cmd = [
        "vina", "--receptor", str(receptor), "--ligand", str(ligand),
        "--center_x", str(center[0]), "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(size[0]), "--size_y", str(size[1]),
        "--size_z", str(size[2]),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--seed", str(seed), "--out", str(out),
    ]
    return parse_vina_log(_run(cmd))


def read_poses(pdbqt) -> list[Pose]:
    """Read the docking scores that Vina stores in a docked PDBQT file."""
    poses = []
    for line in open(pdbqt):
        if line.startswith("REMARK VINA RESULT"):
            poses.append(Pose(len(poses) + 1, float(line.split()[3])))
    return poses
