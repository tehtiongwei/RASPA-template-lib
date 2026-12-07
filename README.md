# RASPA2/3 simulation templates

Preprocessing pipeline for RASPA grand-canonical Monte Carlo (GCMC) and NPT
Monte Carlo simulations of polar/nonpolar gases (methane, nitrogen, CO2,
ammonia, water) in crystalline framework structures (and, for NPT, in bulk).
Given a set of framework CIFs and/or adsorbate definitions, marimo notebooks
generate ready-to-submit SLURM job directories.

Both [RASPA2](https://github.com/iRASPA/RASPA2) and
[RASPA3](https://github.com/iRASPA/RASPA3) input formats are supported side
by side, in `RASPA2/` and `RASPA3/`.

## Layout

Each of `RASPA2/` and `RASPA3/` is self-contained and follows the same base
structure (`RASPA2/` uses `templates/`, `RASPA3/` uses `template/` — the
directory name differs between the two trees):

```
forcefield/    force field definition(s) (framework + adsorbate LJ parameters)
molecules/     adsorbate definitions (one file per species)
structures/    framework CIF files
template(s)/   Jinja2 templates for the simulation input and SLURM job script
simulations/   generated job directories (working output; see note below)
```

RASPA2 uses the classic text formats (`.def`, `.input`); RASPA3 uses JSON
throughout. Molecule and force-field data were translated from RASPA2 into
RASPA3's format, keeping the same pseudo-atom names so both trees describe
the same physics.

One notable RASPA2 → RASPA3 difference: the Lennard-Jones cutoff radius is
set in `simulation.input` for RASPA2, but in `force_field.json` for RASPA3.
All preprocessing scripts default to a 14 Å cutoff, except TIP4P/2005 water,
which uses 8.5 Å.

**Note:** despite `simulations/` being intended as git-ignored working
output, `.gitignore` currently only excludes `**structures` and
`**__marimo__` — it does not exclude `simulations/`. Check `git status`
before staging broadly so generated job directories don't get committed by
accident.

## Setup

Requires Python 3.14 and [uv](https://docs.astral.sh/uv/).

```
uv sync
```

Key dependencies: `pymatgen` (framework/lattice geometry), `feos` (PC-SAFT
equation of state, for fugacity coefficients and bulk densities), `jinja2`
(templating), `marimo` (interactive notebooks), `numpy`, `si-units`.

## Usage

Each preprocessing script is a [marimo](https://marimo.io) notebook. Run it
interactively, e.g.:

```
uv run marimo edit RASPA3/preprocessing_gcmc.py
```

or non-interactively as a plain script (`uv run python3 RASPA3/preprocessing_gcmc.py`).

### RASPA2: `RASPA2/preprocessing.py`

For each adsorbate × framework structure pair, generates a full pressure
isotherm (log-spaced, 10–10⁵ Pa) under
`simulations/<adsorbate>_<structure>/p_<pressure>/`.

### RASPA3: `RASPA3/preprocessing_gcmc.py`

Same isotherm sweep as the RASPA2 script, targeting RASPA3's JSON input
format. For each adsorbate × framework structure pair:

1. Loads the framework CIF with `pymatgen` and computes the minimal
   supercell replication (`nx`, `ny`, `nz`) needed to satisfy the cutoff
   radius in every lattice direction.
2. Computes the fugacity coefficient at each pressure point via PC-SAFT
   (`feos`), using the critical parameters in `parameters/esper2023.json`.
3. Renders the force field, simulation input (`template/simulation.template.gcmc`),
   and SLURM job (`template/slurm.job.template`) into
   `simulations/<adsorbate>_<structure>/p_<pressure>/`, alongside copies of
   the framework CIF and molecule definition.

Submit each generated job with `sbatch raspa.job` (or use `submit.job` to
submit the whole `simulations/*/p_*` tree at once).

### RASPA3: `RASPA3/preprocessing_gcmc_equi_prod.py`

Runs a canonical (NVT) equilibration of the adsorbate's positions in the
framework, then continues into a GCMC production run at a single (T, p)
point using RASPA3's [restart file](https://iraspa.github.io/RASPA3/restart.html)
mechanism. For each framework structure × temperature:

1. Computes the supercell (`nx`, `ny`, `nz`) as above, and scales the
   requested per-unit-cell molecule count by the number of unit cells.
2. Renders an NVT input (`template/simulation.template.gcmc_equi`) into a
   `simulations/<adsorbate>_<structure>_T<temperature>/equi/` directory —
   no fugacity/insertion moves, since this stage only relaxes positions of
   a fixed number of molecules.
3. Renders a GCMC production input (`template/simulation.template.gcmc_prod`)
   into the sibling `.../gcmc/` directory, with `RestartFileName` pointed at
   a fixed filename (`restart_input.s0`).

The two stages are chained via SLURM job dependencies, not by the notebook
itself — see `RASPA3/submit_equi_gcmc.sh`, which for each `equi/`+`gcmc/`
pair submits the equilibration job, then submits the production job with
`--dependency=afterok:<equi_jobid>`. The production job's `raspa.job` (via
`template/slurm.job.template`) copies the equilibration's restart file in
automatically — `cp ../equi/output/restart_*.s0.json ./restart_input.s0.json`
— right before launching `raspa3`, once SLURM has confirmed the equilibration
job finished successfully. If the equilibration job fails, the production
job is left pending until it's cancelled or the equilibration is fixed and
resubmitted.

### RASPA3: `RASPA3/preprocessing_npt.py`

Bulk (framework-free) NPT Monte Carlo for a pure adsorbate, swept over
temperature at a fixed pressure. No CIF is involved — the system is a cubic
`"Box"` rather than a `"Framework"`. Since there's no unit cell to anchor a
box size, the starting cubic box length is estimated from the PC-SAFT
equilibrium density (`feos`) at each (T, p) so the fixed molecule count
starts neither absurdly dense nor dilute; the script asserts the resulting
box is at least twice the LJ cutoff so the minimum-image convention holds.
Output goes to `simulations/<adsorbate>_npt_T<temperature>/`.

### RASPA3: Widom insertion (`RASPA3/template/simulation.template.widom`)

Henry coefficient and excess chemical potential at infinite dilution via
Widom test-particle insertion: no molecules in the framework, no
initialization cycles, `WidomProbability` only. Placeholders: `structure`,
`nx`/`ny`/`nz`, `temperature`, `adsorbate`. With an empty framework RASPA3
performs 20 insertions per cycle, so the default 100 000 cycles give 2×10⁶
insertions. Results are reported in the output as "Average Henry
coefficient" (mol/kg/Pa and molec./uc/Pa) and "Excess chemical potential".

### RASPA3: UFF force field (`RASPA3/forcefield/UFF/`)

Pure UFF (Rappé et al. 1992) for all framework elements, with TraPPE CO2,
N2, CH4, Darkrim-Levesque H2 and TIP4P water; Lorentz-Berthelot mixing,
truncated Lennard-Jones, **no tail corrections**. It is a one-to-one
translation of the gRASPA `UFF_notail` force field
(`force_field_mixing_rules.def` + `pseudo_atoms.def`), so pseudo-atom names
follow gRASPA (`CH4_sp3`, `Lw`) and differ from `molecules/methane.json`
and `molecules/water.json`. Unlike `DREDING_UFF`, it also sets
`CutOffCoulomb` to `{{ cutoff_radius }}`: RASPA3 ignores `CutOffCoulomb` as
a system key in `simulation.json` and otherwise picks the Coulomb cutoff
automatically.

### SLURM job template (`RASPA3/template/slurm.job.template`)

Shared by all three RASPA3 preprocessing scripts. Requests
`--ntasks=1 --cpus-per-task=4` and exports `OMP_NUM_THREADS` accordingly,
matching RASPA3's OpenMP (not MPI) parallelism — the `raspa3` binary is
linked against `libgomp`, so cores must be requested via `--cpus-per-task`,
not `--ntasks`. Contains an optional restart-copy block, rendered only when
the calling script passes `restart_source_dir`/`restart_file_name` (used by
`preprocessing_gcmc_equi_prod.py`'s production stage; harmless no-op
otherwise).

### Cleanup

Each preprocessing notebook has a trailing (disabled by default) cell that
wipes `simulations/*` for a clean re-run — enable it deliberately, since it
deletes all generated output.

## Postprocessing

`RASPA3/postprocessing_gcmc.py` is a marimo notebook that parses RASPA3 GCMC
output files (loading, enthalpy of adsorption, chemical potentials, Widom
fugacity) across a `simulations/` isotherm sweep into per-adsorbent CSVs,
with interactive isotherm/enthalpy plots.

## Publications using this simulation pipeline:
- Teh, Tiong Wei, Philipp Franz, Rolf Stierle, Niels Hansen, and Joachim Gross. 2025. “Classical Density Functional Theory for Alkane Adsorption in Cationic Faujasites: Comparison with Grand Canonical Monte Carlo Simulations.” Molecular Physics 123 (21–22). doi:10.1080/00268976.2025.2471510.
- Tiong Wei Teh, André Kowoll, Gernot Bauer, Rolf Stierle, Joachim Gross, Niels Hansen; Parametrized, Transferable Classical Density Functional Theory for Alkane/Alkene Separation in Cationic Zeolites. J. Phys. Chem. B 4 December 2025; 129 (48): 12551–12563. https://doi.org/10.1021/acs.jpcb.5c06005
- Nadine Thiele, Tiong Wei Teh, Benjamin Bursik, Marcel Granderath, Gernot Bauer, Vincent Dufour-Décieux, Philipp Rehner, Rolf Stierle, André Bardow, Niels Hansen, Joachim Gross; Efficient Prediction of Multicomponent Adsorption Isotherms and Enthalpies of Adsorption in MOFs Using Classical Density Functional Theory. J. Phys. Chem. B 19 February 2026; 130 (7): 2299–2313. https://doi.org/10.1021/acs.jpcb.5c08035
