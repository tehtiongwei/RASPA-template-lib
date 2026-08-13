import marimo

__generated_with = "0.23.16"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import os
    import shutil
    from pymatgen.core import Structure
    from tqdm import tqdm
    import si_units as si
    import numpy as np
    from glob import glob
    from jinja2 import Template
    from pathlib import Path

    return Path, Structure, Template, glob, np, os, shutil, si


@app.cell
def _(si):
    # NVT equilibration -> GCMC production workflow for a single adsorbate/pressure,
    # swept over temperature and framework structure. Each (structure, temperature)
    # pair gets a sibling `equi/` and `gcmc/` directory; the GCMC job depends on the
    # NVT job via SLURM (see submit_equi_gcmc.sh) and copies its restart file in
    # automatically before running raspa3 (see template/slurm.job.template).
    default_cutoff = 14.0 * si.ANGSTROM

    adsorbate = "nitrogen"
    temperatures = [323, 473]  # KELVIN
    pressure = 0.5 * si.BAR
    molecules_per_unit_cell = 32

    equi_template = "simulation.template.gcmc_equi"
    prod_template = "simulation.template.gcmc_prod"
    force_field_template = "force_field.template"
    forcefield_name = "TraPPEZeo"
    restart_file_name = "restart_input.s0"

    home_dir = "/pfs/10/work/st_ac139418-raspa_simulations/raspa_templates/RASPA3/"
    print(home_dir)
    return (
        adsorbate,
        default_cutoff,
        equi_template,
        force_field_template,
        forcefield_name,
        home_dir,
        molecules_per_unit_cell,
        pressure,
        prod_template,
        restart_file_name,
        temperatures,
    )


@app.cell
def _(glob, home_dir):
    cifs = glob(home_dir + "structures/*.cif")
    return (cifs,)


@app.cell
def _(
    Path,
    Structure,
    Template,
    adsorbate,
    cifs,
    default_cutoff,
    equi_template,
    force_field_template,
    forcefield_name,
    home_dir,
    molecules_per_unit_cell,
    np,
    os,
    pressure,
    prod_template,
    restart_file_name,
    shutil,
    si,
    temperatures,
):
    cutoff_radius = default_cutoff

    adsorbate_path = home_dir + f"molecules/{adsorbate}.json"

    def render(template_path, renderdict):
        with open(template_path) as file_:
            template = Template(file_.read())
        return template.render(renderdict)

    def write(text, path):
        with open(path, "w") as f:
            f.write(text)

    for cif in cifs:
        cif_path = cif
        structure = Path(cif).stem

        # get number of unit cells needed to satisfy the cutoff radius
        struct_pymatgen = Structure.from_file(cif_path)
        lattice_matrix = struct_pymatgen.lattice.matrix
        a, b, c = lattice_matrix[0, :], lattice_matrix[1, :], lattice_matrix[2, :]

        n_a = np.cross(b, c); n_a /= np.linalg.norm(n_a)
        n_b = np.cross(c, a); n_b /= np.linalg.norm(n_b)
        n_c = np.cross(a, b); n_c /= np.linalg.norm(n_c)

        d_a = abs(np.dot(a, n_a)) / 2.0
        d_b = abs(np.dot(b, n_b)) / 2.0
        d_c = abs(np.dot(c, n_c)) / 2.0

        nx = int(np.ceil(cutoff_radius / si.ANGSTROM / d_a))
        ny = int(np.ceil(cutoff_radius / si.ANGSTROM / d_b))
        nz = int(np.ceil(cutoff_radius / si.ANGSTROM / d_c))
        num_unit_cells = nx * ny * nz
        num_adsorbate = molecules_per_unit_cell * num_unit_cells

        print(structure, "nx,ny,nz =", nx, ny, nz, "-> N2 molecules =", num_adsorbate)

        for temperature in temperatures:
            run_dir = f"simulations/{adsorbate}_{structure}_T{temperature}"
            equi_dir = home_dir + run_dir + "/equi/"
            prod_dir = home_dir + run_dir + "/gcmc/"
            os.makedirs(equi_dir)
            os.makedirs(prod_dir)

            # force field is identical for both stages
            ff_renderdict = {"cutoff_radius": cutoff_radius / si.ANGSTROM}
            ff_rendered = render(
                home_dir + f"forcefield/{forcefield_name}/{force_field_template}",
                ff_renderdict,
            )

            # ---- NVT equilibration ----
            shutil.copy(cif_path, equi_dir + structure + ".cif")
            shutil.copy(adsorbate_path, equi_dir + adsorbate + ".json")
            write(ff_rendered, equi_dir + "force_field.json")

            equi_renderdict = {
                "structure": structure,
                "nx": nx,
                "ny": ny,
                "nz": nz,
                "temperature": temperature,
                "adsorbate": adsorbate,
                "num_adsorbate": num_adsorbate,
            }
            equi_rendered = render(home_dir + f"template/{equi_template}", equi_renderdict)
            write(equi_rendered, equi_dir + "simulation.json")

            equi_job_name = f"equi_{adsorbate}_{structure}_{temperature}"
            equi_job_rendered = render(
                home_dir + "template/slurm.job.template",
                {"job_name": equi_job_name},
            )
            write(equi_job_rendered, equi_dir + "raspa.job")

            # ---- GCMC production, continued from the NVT restart file ----
            shutil.copy(cif_path, prod_dir + structure + ".cif")
            shutil.copy(adsorbate_path, prod_dir + adsorbate + ".json")
            write(ff_rendered, prod_dir + "force_field.json")

            prod_renderdict = {
                "structure": structure,
                "nx": nx,
                "ny": ny,
                "nz": nz,
                "temperature": temperature,
                "pressure": pressure / si.PASCAL,
                "adsorbate": adsorbate,
                "restart_file_name": restart_file_name,
            }
            prod_rendered = render(home_dir + f"template/{prod_template}", prod_renderdict)
            write(prod_rendered, prod_dir + "simulation.json")

            prod_job_name = f"gcmc_{adsorbate}_{structure}_{temperature}"
            prod_job_rendered = render(
                home_dir + "template/slurm.job.template",
                {
                    "job_name": prod_job_name,
                    "restart_source_dir": "../equi",
                    "restart_file_name": restart_file_name,
                },
            )
            write(prod_job_rendered, prod_dir + "raspa.job")
    return


@app.cell(disabled=True)
def _(glob, home_dir, os, shutil):
    for folder in glob(home_dir + "simulations/*"):
        if os.path.isdir(folder):
            shutil.rmtree(folder)
    return


if __name__ == "__main__":
    app.run()
