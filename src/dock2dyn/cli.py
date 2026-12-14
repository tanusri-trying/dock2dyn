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
