"""Command-line interface for dock2dyn."""
from pathlib import Path

import typer

from dock2dyn import dock as dk

app = typer.Typer(help="Automated docking to molecular dynamics pipeline.")


@app.callback()
def main():
    """dock2dyn: from protein and ligand to docking, MD and report."""


@app.command("dock")
def dock_cmd(
    protein: Path = typer.Option(..., help="Protein PDB file"),
    smiles: str = typer.Option(..., help="Ligand as a SMILES string"),
    pocket_ref: Path = typer.Option(
        ..., help="PDB file whose centre defines the search box"
    ),
    outdir: Path = typer.Option(Path("results"), help="Output folder"),
    exhaustiveness: int = typer.Option(8, help="How hard Vina searches"),
    seed: int = typer.Option(42, help="Random seed for reproducibility"),
):
    """Dock one ligand into a protein with AutoDock Vina."""
    outdir.mkdir(parents=True, exist_ok=True)

    typer.echo("Preparing receptor and ligand...")
    receptor = dk.prepare_receptor(protein, outdir / "receptor.pdbqt")
    ligand = dk.prepare_ligand(smiles, outdir / "ligand.pdbqt")
    center = dk.centroid(pocket_ref)
    typer.echo(f"Search box centre: {center}")

    typer.echo("Running Vina...")
    poses = dk.run_vina(
        receptor, ligand, center, outdir / "docked.pdbqt",
        exhaustiveness=exhaustiveness, seed=seed,
    )

    typer.echo("\nmode  affinity (kcal/mol)")
    for p in poses:
        typer.echo(f"{p.mode:>4}  {p.affinity:>8.3f}")
    typer.echo(f"\nBest pose: {poses[0].affinity} kcal/mol")
    typer.echo(f"Results saved in: {outdir}/")


from dock2dyn import analysis as an  # noqa: E402
from dock2dyn import md_setup as ms  # noqa: E402
from dock2dyn import report as rp  # noqa: E402


@app.command("md")
def md_cmd(
    protein: Path = typer.Option(..., help="Protein PDB file"),
    pose: Path = typer.Option(..., help="Docked poses file (docked.pdbqt)"),
    outdir: Path = typer.Option(Path("md_run"), help="Output folder"),
    ligand_name: str = typer.Option("LIG", help="Short ligand name"),
    nsteps: int = typer.Option(250000, help="Production steps (2 fs each)"),
):
    """Build the system and run EM, NVT, NPT and production MD for the best pose."""
    typer.echo("Parametrising ligand (GAFF2)...")
    itp, gro, posre = ms.parametrize_ligand(pose, outdir / "ligand", name=ligand_name)
    typer.echo("Building solvated system...")
    ms.build_system(protein, itp, gro, posre, outdir / "system", name=ligand_name)
    typer.echo("Equilibrating (EM, NVT, NPT)...")
    ms.run_equilibration(outdir / "system")
    typer.echo(f"Production MD ({nsteps} steps)...")
    structure, traj = ms.run_production(outdir / "system", nsteps=nsteps)
    typer.echo(f"Done. Trajectory: {traj}")


@app.command("report")
def report_cmd(
    docked: Path = typer.Option(..., help="Docked poses file (docked.pdbqt)"),
    structure: Path = typer.Option(..., help="Structure file, e.g. md_start.pdb"),
    trajectory: Path = typer.Option(..., help="Fixed trajectory, e.g. md_fixed.xtc"),
    outdir: Path = typer.Option(Path("report_out"), help="Output folder"),
    title: str = typer.Option("dock2dyn report", help="Report title"),
    protein_name: str = typer.Option("protein", help="Protein name for the report"),
    ligand_name: str = typer.Option("ligand", help="Ligand name for the report"),
    smiles: str = typer.Option("", help="Ligand SMILES"),
):
    """Analyse a trajectory and write an HTML report."""
    typer.echo("Analysing trajectory...")
    summary = an.run_analysis(structure, trajectory, outdir / "plots")
    poses = dk.read_poses(docked)
    out = rp.build_report(summary, poses, outdir / "plots", outdir / "report.html",
                          title=title, protein=protein_name, ligand=ligand_name,
                          smiles=smiles)
    typer.echo(f"Report written: {out}")


@app.command("run")
def run_cmd(
    protein: Path = typer.Option(..., help="Protein PDB file"),
    smiles: str = typer.Option(..., help="Ligand as a SMILES string"),
    pocket_ref: Path = typer.Option(..., help="PDB file defining the pocket centre"),
    outdir: Path = typer.Option(Path("dock2dyn_run"), help="Output folder"),
    nsteps: int = typer.Option(250000, help="Production steps (2 fs each)"),
    ligand_name: str = typer.Option("LIG", help="Short ligand name"),
    title: str = typer.Option("dock2dyn report", help="Report title"),
):
    """Full pipeline: docking, MD and report in one command."""
    dock_cmd(protein=protein, smiles=smiles, pocket_ref=pocket_ref,
             outdir=outdir / "docking", exhaustiveness=8, seed=42)
    md_cmd(protein=protein, pose=outdir / "docking" / "docked.pdbqt",
           outdir=outdir / "md", ligand_name=ligand_name, nsteps=nsteps)
    system = outdir / "md" / "system"
    report_cmd(docked=outdir / "docking" / "docked.pdbqt",
               structure=system / "md_start.pdb",
               trajectory=system / "md_fixed.xtc",
               outdir=outdir / "report", title=title,
               protein_name=protein.stem, ligand_name=ligand_name, smiles=smiles)
