import marimo

__generated_with = "0.23.14"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    from io import StringIO
    import os
    import shutil
    from pymatgen.core import Structure, Lattice
    from tqdm import tqdm
    import si_units as si
    import numpy as np
    from glob import glob
    from jinja2 import Template
    from pathlib import Path
    from feos import EquationOfState, Parameters, PhaseEquilibrium, State

    return (
        EquationOfState,
        Parameters,
        Path,
        PhaseEquilibrium,
        State,
        Structure,
        Template,
        glob,
        np,
        os,
        shutil,
        si,
    )


@app.cell
def _(os, si):
    # cutoff radius per adsorbate; anything not listed here falls back to default_cutoff
    default_cutoff = 14.0 * si.ANGSTROM
    cutoff_radii = {
        "water": 8.5 * si.ANGSTROM,  # TIP4P/2005
    }

    temp = 298.15 # KELVIN
    simulation_template = 'simulation.template.gcmc'
    force_field_template = 'force_field.template'
    forcefield_name = 'TraPPEZeo'

    home_dir = os.getcwd() + '/' #'simulations/'
    home_dir = "/pfs/10/work/st_ac139418-raspa_simulations/raspa_templates/RASPA3/"
    print(home_dir)
    return (
        cutoff_radii,
        default_cutoff,
        force_field_template,
        forcefield_name,
        home_dir,
        simulation_template,
        temp,
    )


@app.cell
def _(glob, home_dir):
    adsorbates = glob(home_dir + 'molecules/*.json')
    cifs = glob(home_dir + 'structures/*.cif')
    return adsorbates, cifs


@app.cell
def _(
    EquationOfState,
    Parameters,
    Path,
    PhaseEquilibrium,
    State,
    Structure,
    Template,
    adsorbates,
    cifs,
    cutoff_radii,
    default_cutoff,
    force_field_template,
    forcefield_name,
    home_dir,
    np,
    os,
    shutil,
    si,
    simulation_template,
    temp,
):
    # RASPA .def/.json stems use concatenated names; esper2023.json identifiers use
    # the spaced-out chemical name. Map between the two here as mismatches turn up.
    adsorbate_eos_names = {
        "carbondioxide": "carbon dioxide",
    }

    # explicit maximum pressure per adsorbate; anything not listed here (currently
    # just water) uses its own PC-SAFT saturation pressure at `temp` instead, since
    # a supercritical-style bar value doesn't apply below the critical point.
    max_pressures = {
        "methane": 200 * si.BAR,
        "carbondioxide": 50 * si.BAR,
        "nitrogen": 50 * si.BAR,
        "ammonia": 10 * si.BAR,
    }

    for adsorbate in adsorbates:

        adsorbate_path = adsorbate
        adsorbate = Path(adsorbate).stem

        cutoff_radius = cutoff_radii.get(adsorbate, default_cutoff)

        eos_name = adsorbate_eos_names.get(adsorbate, adsorbate)
        params = Parameters.from_json([eos_name], home_dir + "parameters/esper2023.json")
        eos = EquationOfState.pcsaft(params)

        if adsorbate in max_pressures:
            max_pressure = max_pressures[adsorbate]
        else:
            max_pressure = PhaseEquilibrium.pure(eos, temp * si.KELVIN).vapor.pressure()

        for cif in cifs:

            cif_path = cif
            structure = Path(cif).stem

            print(adsorbate, structure)

            # get number of unit cells
            struct_pymatgen = Structure.from_file(cif_path)
            coordinates = struct_pymatgen.cart_coords.T * si.ANGSTROM
            system_size = [l * si.ANGSTROM for l in struct_pymatgen.lattice.lengths]
            lattice_matrix = struct_pymatgen.lattice.matrix

            # Extract lattice vectors
            a = lattice_matrix[0, :]
            b = lattice_matrix[1, :]
            c = lattice_matrix[2, :]

            # Compute unit normals for the faces:
            n_a = np.cross(b, c)
            n_a /= np.linalg.norm(n_a)
            n_b = np.cross(c, a)
            n_b /= np.linalg.norm(n_b)
            n_c = np.cross(a, b)
            n_c /= np.linalg.norm(n_c)

            # Compute distances from the center to each face (half of the projection of each lattice vector)
            d_a = abs(np.dot(a, n_a)) / 2.0
            d_b = abs(np.dot(b, n_b)) / 2.0
            d_c = abs(np.dot(c, n_c)) / 2.0

            # Compute the replication factors needed in each direction.
            nx = int(np.ceil(cutoff_radius/si.ANGSTROM / d_a))
            ny = int(np.ceil(cutoff_radius/si.ANGSTROM / d_b))
            nz = int(np.ceil(cutoff_radius/si.ANGSTROM / d_c))

            temperature = temp
            pressures = np.logspace(1, np.log10(max_pressure/si.PASCAL), 12) * si.PASCAL
            run_dir = 'simulations/' + adsorbate + '_' + structure
            dir_path = home_dir + run_dir + '/'
            os.mkdir(dir_path)

            for pressure in pressures:
                # make pressure directories
                pressure_dir = 'p_' + str('%.3E' % (pressure/si.PASCAL))
                working_path = dir_path + pressure_dir
                os.mkdir(working_path)

                # copy structure and molecule definition into the job directory
                shutil.copy(str(cif_path), working_path + '/' + structure + '.cif')
                shutil.copy(str(adsorbate_path), working_path + '/' + adsorbate + '.json')

                # EoS (params/eos built once per adsorbate, above)
                state = State(eos, temperature=temp*si.KELVIN, pressure=pressure)
                phi = np.exp(state.ln_phi())

                # render force field (carries the per-adsorbate cutoff radius)
                renderdict = {}
                renderdict["cutoff_radius"] = cutoff_radius/si.ANGSTROM

                with open(home_dir + f"forcefield/{forcefield_name}/{force_field_template}") as file_:
                    template = Template(file_.read())
                rendered = template.render(renderdict)

                outputfile = "force_field.json"
                file_path = os.path.join(working_path, outputfile)
                with open(file_path, "w") as f:
                    f.write(rendered)

                # render simulation input
                renderdict = {}
                renderdict["structure"] = structure
                renderdict["nx"] = nx
                renderdict["ny"] = ny
                renderdict["nz"] = nz
                renderdict["temperature"] = temp
                renderdict["pressure"] = pressure/si.PASCAL
                renderdict["adsorbate"] = adsorbate
                renderdict["phi"] = phi[0]

                with open(home_dir + f"template/{simulation_template}") as file_:
                    template = Template(file_.read())
                rendered = template.render(renderdict)

                outputfile = "simulation.json"
                file_path = os.path.join(working_path, outputfile)
                with open(file_path, "w") as f:
                    f.write(rendered)

                renderdict = {}
                job_name = f"{adsorbate}_{structure}_{int(pressure/si.PASCAL)}"
                renderdict["job_name"] = job_name
                with open(home_dir + "template/slurm.job.template") as file_:
                    template = Template(file_.read())
                rendered = template.render(renderdict)

                outputfile = "raspa.job"
                file_path = os.path.join(working_path, outputfile)
                with open(file_path, "w") as f:
                    f.write(rendered)
    return


@app.cell(disabled=True)
def _(glob, home_dir, os, shutil):
    for folder in glob(home_dir + 'simulations/*'):
        if os.path.isdir(folder):
            shutil.rmtree(folder)
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
