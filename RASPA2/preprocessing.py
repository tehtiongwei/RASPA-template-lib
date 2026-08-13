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
    cutoff_radius = 14.0 * si.ANGSTROM
    temp = 298.15 # KELVIN
    raspa_template = 'simulation_pure.input.template'

    #params = Parameters.from_json()

    home_dir = os.getcwd()  + '/' #'simulations/'
    home_dir = "/pfs/10/work/st_ac139418-raspa_simulations/polar/RASPA2/"
    print(home_dir)
    return cutoff_radius, home_dir, raspa_template, temp


@app.cell
def _(glob, home_dir):
    adsorbates = glob(home_dir + 'molecules/*.def')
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
    cutoff_radius,
    glob,
    home_dir,
    np,
    os,
    raspa_template,
    shutil,
    si,
    temp,
):
    # RASPA .def stems use concatenated names; esper2023.json identifiers use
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

            def_files = glob(home_dir + "forcefield/*.def")
            temperature = temp
            pressures = np.logspace(1, np.log10(max_pressure/si.PASCAL), 15) * si.PASCAL
            run_dir = 'simulations/' + adsorbate + '_' + structure
            dir_path = home_dir + run_dir + '/'
            os.mkdir(dir_path)

            for pressure in pressures:
                # print(f'Creating files for p={(pressure/PASCAL):g} Pa')
                # make pressure directories 
                pressure_dir = 'p_' + str('%.3E' % (pressure/si.PASCAL))
                working_path = dir_path + pressure_dir
                os.mkdir(working_path)

                # copy necessary input files from template #
                for file in def_files:
                    shutil.copy(str(file), str(file.replace(home_dir + 'forcefield/', working_path + '/')))
                    shutil.copy(str(cif_path), working_path + '/' + structure + '.cif')
                    shutil.copy(str(adsorbate_path), working_path + '/' + adsorbate + '.def')

                # EoS (params/eos built once per adsorbate, above)
                state = State(eos, temperature=temp*si.KELVIN, pressure=pressure)
                phi = np.exp(state.ln_phi())

                # render template
                renderdict = {}
                renderdict["structure"] = structure
                renderdict["nx"] = nx
                renderdict["ny"] = ny
                renderdict["nz"] = nz
                renderdict["temperature"] = temp
                renderdict["pressure"] = pressure/si.PASCAL
                renderdict["adsorbate"] = adsorbate
                renderdict["phi"] = phi[0]

                with open(home_dir + f"templates/{raspa_template}") as file_:
                    template = Template(file_.read())
                rendered = template.render(renderdict)

                outputfile = "simulation.input"
                file_path = os.path.join(working_path, outputfile)
                with open(file_path, "w") as f:
                    f.write(rendered)

                renderdict = {}
                job_name = f"{adsorbate}_{structure}_{int(pressure/si.PASCAL)}"
                renderdict["job_name"] = job_name
                with open(home_dir + "templates/slurm.job.template") as file_:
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
