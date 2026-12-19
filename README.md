# dock2dyn

[![CI](https://github.com/tanusri-trying/dock2dyn/actions/workflows/ci.yml/badge.svg)](https://github.com/tanusri-trying/dock2dyn/actions)

Automated docking-to-molecular-dynamics pipeline: **AutoDock Vina → GROMACS → MDAnalysis → HTML report**.

Given a protein and a ligand, dock2dyn docks the ligand, builds a solvated simulation system with GAFF2 ligand parameters, runs equilibration and production MD, and summarises the trajectory in one self-contained HTML report.

## What problem does this solve?

Going from a docking pose to a checked MD simulation normally means 20+ manual commands across five programs (Open Babel, Vina, acpype, GROMACS, MDAnalysis). dock2dyn wraps that workflow in tested Python functions with fixed, versioned settings, so a result can be reproduced instead of retyped.

## Pipeline

```mermaid
flowchart LR
    A[protein.pdb + ligand SMILES] --> B[Vina docking]
    B --> C[best pose]
    C --> D[acpype: GAFF2 ligand topology]
    D --> E[GROMACS: solvate + ions]
    E --> F[EM → NVT → NPT]
    F --> G[Production MD]
    G --> H[MDAnalysis: RMSD, RMSF, Rg, contacts]
    H --> I[HTML report]
```

## Demo result: T4 lysozyme L99A + benzene (PDB 181L)

A small, well-studied system chosen so the full pipeline runs in under an hour on a laptop.

**Docking validation.** Benzene was docked blind (starting from a SMILES string, not the crystal coordinates). The best pose scored **-5.46 kcal/mol** and its centre lies **0.8 Å** from the crystallographic benzene.

**MD (500 ps, 1 run, AMBER99SB-ILDN + GAFF2 + TIP3P, 300 K, 1 bar).**

| Metric | Value |
|---|---|
| Frames analysed | 251 |
| Mean protein backbone RMSD | 0.94 Å |
| Mean radius of gyration | 16.84 Å |
| Mean protein atoms within 4 Å of ligand | 67.9 |
| Max ligand distance from pocket centre | 2.34 Å |
| Mean ligand RMSD | 2.44 Å |

Benzene stayed in the cavity for the whole run. The ligand RMSD is higher than the distance suggests because benzene is a symmetric ring that tumbles inside its pocket, so the distance and contact plots are the better measure here.

| Backbone and ligand RMSD | Ligand distance from pocket |
|---|---|
| ![RMSD](examples/output/rmsd.png) | ![Distance](examples/output/distance.png) |

The complete report is in [`examples/output/report_181L_benzene.html`](examples/output/report_181L_benzene.html) (download and open it in a browser).

**Limitations.** One 500 ps run is short and cannot show unbinding or give converged free energies. Benzene has no hydrogen-bond donors or acceptors, so interactions are summarised as contacts. These results show that the pipeline works end to end, not new biology.

## Quick start

```bash
git clone https://github.com/tanusri-trying/dock2dyn.git
cd dock2dyn
conda env create -f environment.yml
conda activate dock2dyn
pip install -e . --no-deps
```

Dock one ligand into the demo protein:

```bash
cd examples
dock2dyn dock --protein protein.pdb --smiles "c1ccccc1" \
              --pocket-ref ligand_crystal.pdb --outdir results
```

Or run the whole pipeline (docking, MD and report) with one command:

```bash
dock2dyn run --protein protein.pdb --smiles "c1ccccc1" \
             --pocket-ref ligand_crystal.pdb --outdir my_run --nsteps 250000
```

Build the system and run the MD stages from Python:

```python
from dock2dyn.md_setup import (parametrize_ligand, build_system,
                               run_equilibration, run_production)
from dock2dyn.analysis import run_analysis
from dock2dyn.report import build_report

itp, gro, posre = parametrize_ligand("results/docked.pdbqt", "run/ligand")
build_system("protein.pdb", itp, gro, posre, "run/system")
run_equilibration("run/system")
structure, trajectory = run_production("run/system")
summary = run_analysis(structure, trajectory, "run/analysis")
```

## Project layout

```
dock2dyn/
├── src/dock2dyn/
│   ├── cli.py          # dock2dyn dock / md / report / run commands (Typer)
│   ├── dock.py         # Vina wrapper, pocket centre, result parser
│   ├── md_setup.py     # acpype, GROMACS system build, EM/NVT/NPT/production
│   ├── analysis.py     # MDAnalysis: RMSD, RMSF, Rg, contacts, plots
│   ├── report.py       # Jinja2 HTML report
│   └── templates/      # .mdp files and report.html
├── examples/           # demo system 181L and example output
├── tests/
├── environment.yml
└── pyproject.toml
```

## Testing

Unit tests (`pytest`) cover the Vina output parsers and run in CI on every push. The full pipeline (docking, GROMACS MD, analysis, report) needs Vina, GROMACS and AmberTools, so it was verified locally with `dock2dyn run` on the 181L demo system (10 ps smoke test) and with a separate 500 ps production run.

## Status and roadmap

- [x] Docking wrapper and `dock2dyn dock` command
- [x] Ligand parametrisation and system building (acpype, GROMACS)
- [x] EM, NVT, NPT and production templates
- [x] Trajectory analysis and HTML report
- [x] `dock2dyn md`, `dock2dyn report` and one-command `dock2dyn run`
- [x] Continuous integration (GitHub Actions)
- [ ] MM-PBSA binding free energy (gmx_MMPBSA)
- [ ] Multi-ligand screening with one report per ligand

## Tools used

AutoDock Vina, Open Babel, acpype with AmberTools (GAFF2, AM1-BCC), GROMACS, MDAnalysis, Typer, Jinja2, Matplotlib, pytest.

## What I learned

- Ligands are the hard part of protein-ligand MD. The protein already has a force field, but benzene needed its own parameters, so I used acpype with GAFF2 and AM1-BCC charges and checked that the charges added up to zero.
- A docking score on its own means little. I docked benzene blind from a SMILES string and compared it with the crystal structure, and the centre was 0.8 A away, which is why I trust the pose.
- I made a real mistake: during the first NVT run only the protein was restrained, because acpype does not add the ligand restraint block itself. I only noticed when my grep for POSRES in the ligand file printed nothing. I added the block and reran NVT.
- Ligand RMSD can mislead. Benzene is a flat ring that flips inside its cavity, so its RMSD jumped around even though it never left the pocket. The distance from the pocket centre and the contact count told the real story.
- I checked every equilibration stage before moving on: about 300 K after NVT, and a density of about 1017 kg/m3 after NPT.
- Long jobs need babysitting. I ran the 500 ps simulation in the background with nohup, and had to learn how to check on it and resume it from the checkpoint when my terminal window changed.
- Writing code in small pieces and running py_compile after each piece saved me, because large pastes into the terminal kept getting scrambled.
- Turning a workflow I did by hand into a package (pyproject.toml, a CLI, tests, CI) forced me to understand every command, because a function cannot guess what I meant.

## Citation

If you use this tool, please cite the programs it wraps: AutoDock Vina (Eberhardt et al., J. Chem. Inf. Model. 2021), GROMACS, MDAnalysis and acpype.

## License

MIT. See [LICENSE](LICENSE).
