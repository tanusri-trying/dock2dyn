"""MD setup: ligand parameters, system building, and the GROMACS run stages."""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

TEMPLATES = Path(__file__).parent / "templates"


def _run(cmd, cwd=None, stdin=None) -> str:
    """Run an external program in `cwd`; stop with a clear message if it fails."""
    cmd = [str(c) for c in cmd]
    result = subprocess.run(cmd, cwd=cwd, input=stdin, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{result.stderr[-2000:]}")
    return result.stdout + result.stderr


def parametrize_ligand(pose_pdbqt, workdir, name="BNZ", charge=0):
    """Best docked pose -> GAFF2 force-field files (via acpype).

    Returns the paths of the ligand .itp, .gro and position-restraint files.
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    pose = workdir / "pose1.pdb"
    _run(["obabel", pose_pdbqt, "-O", pose, "-f", "1", "-l", "1"])
    _run(["obabel", pose, "-O", workdir / "pose1_h.mol2", "-h"])
    out = workdir / f"{name}.acpype"
    if out.exists():
        shutil.rmtree(out)
    _run(["acpype", "-i", "pose1_h.mol2", "-b", name, "-c", "bcc",
          "-n", charge, "-a", "gaff2"], cwd=workdir)
    return (out / f"{name}_GMX.itp", out / f"{name}_GMX.gro",
            out / f"posre_{name}.itp")


def _read_gro(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    return lines[2:2 + n], lines[2 + n]


def build_system(protein_pdb, lig_itp, lig_gro, lig_posre, workdir,
                 name="BNZ", conc=0.15) -> Path:
    """Protein + ligand -> solvated, neutralised system ready for minimisation."""
    w = Path(workdir)
    w.mkdir(parents=True, exist_ok=True)
    shutil.copy(protein_pdb, w / "protein.pdb")
    shutil.copy(lig_itp, w / f"{name}_GMX.itp")
    shutil.copy(lig_posre, w / f"posre_{name}.itp")
    with open(w / f"{name}_GMX.itp", "a") as f:
        f.write(f'\n#ifdef POSRES\n#include "posre_{name}.itp"\n#endif\n')
    for mdp in ("ions.mdp", "em.mdp", "nvt.mdp", "npt.mdp", "md.mdp"):
        shutil.copy(TEMPLATES / mdp, w / mdp)

    _run(["gmx", "pdb2gmx", "-f", "protein.pdb", "-o", "protein.gro",
          "-p", "topol.top", "-i", "posre.itp", "-ff", "amber99sb-ildn",
          "-water", "tip3p", "-ignh"], cwd=w)

    prot, box = _read_gro(w / "protein.gro")
    lig, _ = _read_gro(lig_gro)
    (w / "complex.gro").write_text(
        "Protein + ligand\n" + f"{len(prot) + len(lig)}\n"
        + "\n".join(prot + lig) + "\n" + box + "\n")

    out = []
    for line in (w / "topol.top").read_text().splitlines():
        out.append(line)
        if "forcefield.itp" in line:
            out.append(f'#include "{name}_GMX.itp"')
    out.append(f"{name:<19}1")
    (w / "topol.top").write_text("\n".join(out) + "\n")

    _run(["gmx", "editconf", "-f", "complex.gro", "-o", "boxed.gro",
          "-c", "-d", "1.0", "-bt", "dodecahedron"], cwd=w)
    _run(["gmx", "solvate", "-cp", "boxed.gro", "-cs", "spc216.gro",
          "-o", "solv.gro", "-p", "topol.top"], cwd=w)
    _run(["gmx", "grompp", "-f", "ions.mdp", "-c", "solv.gro", "-p", "topol.top",
          "-o", "ions.tpr", "-maxwarn", "1"], cwd=w)
    _run(["gmx", "genion", "-s", "ions.tpr", "-o", "solv_ions.gro", "-p", "topol.top",
          "-pname", "NA", "-nname", "CL", "-neutral", "-conc", conc],
         cwd=w, stdin="SOL\n")
    return w / "solv_ions.gro"


def _stage(w, mdp, coords, name, ref=None, cpt=None):
    """Build the run file for one stage and run it."""
    args = ["gmx", "grompp", "-f", mdp, "-c", coords, "-p", "topol.top",
            "-o", f"{name}.tpr"]
    if ref:
        args += ["-r", ref]
    if cpt:
        args += ["-t", cpt]
    _run(args, cwd=w)
    _run(["gmx", "mdrun", "-deffnm", name], cwd=w)


def run_equilibration(workdir) -> None:
    """Energy minimisation, then NVT (temperature), then NPT (pressure)."""
    w = Path(workdir)
    _stage(w, "em.mdp", "solv_ions.gro", "em")
    _stage(w, "nvt.mdp", "em.gro", "nvt", ref="em.gro")
    _stage(w, "npt.mdp", "nvt.gro", "npt", ref="nvt.gro", cpt="nvt.cpt")


def run_production(workdir, nsteps=None):
    """Unrestrained MD, then fix periodic-boundary jumps for analysis.

    Returns (structure file, fixed trajectory).
    """
    w = Path(workdir)
    if nsteps:
        lines = (w / "md.mdp").read_text().splitlines()
        lines = [f"nsteps = {nsteps}" if l.split("=")[0].strip() == "nsteps" else l
                 for l in lines]
        (w / "md.mdp").write_text("\n".join(lines) + "\n")
    _stage(w, "md.mdp", "npt.gro", "md", cpt="npt.cpt")
    _run(["gmx", "trjconv", "-s", "md.tpr", "-f", "md.xtc", "-o", "md_fixed.xtc",
          "-center", "-pbc", "mol", "-ur", "compact"], cwd=w, stdin="Protein\nSystem\n")
    _run(["gmx", "trjconv", "-s", "md.tpr", "-f", "md.xtc", "-o", "md_start.pdb",
          "-dump", "0", "-center", "-pbc", "mol", "-ur", "compact"],
         cwd=w, stdin="Protein\nSystem\n")
    return w / "md_start.pdb", w / "md_fixed.xtc"
