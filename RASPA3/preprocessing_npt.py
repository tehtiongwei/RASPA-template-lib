import marimo

__generated_with = "0.23.16"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import os
    import shutil
    import si_units as si
    from glob import glob
    from jinja2 import Template
    from feos import EquationOfState, Parameters, State

    return EquationOfState, Parameters, State, Template, glob, os, shutil, si


@app.cell
def _(si):
    # Bulk NPT box simulation for pure N2, swept over temperature at a fixed
    # pressure. No framework/CIF involved -- this is a "Box" system, so the
    # starting box size is estimated from the PC-SAFT density at each state
    # point (via feos) so CreateNumberofmolecules doesn't start absurdly
    # over- or under-packed.
    default_cutoff = 14.0 * si.ANGSTROM

    adsorbate = "nitrogen"
    temperatures = [323, 473]  # KELVIN
    pressure = 35.0 * si.BAR
    num_adsorbate = 256

    npt_template = "simulation.template.npt"
    force_field_template = "force_field.template"
    forcefield_name = "TraPPEZeo"

    home_dir = "/pfs/10/work/st_ac139418-raspa_simulations/raspa_templates/RASPA3/"
    print(home_dir)
    return (
        adsorbate,
        default_cutoff,
        force_field_template,
        forcefield_name,
        home_dir,
        npt_template,
        num_adsorbate,
        pressure,
        temperatures,
    )


@app.cell
def _(
    EquationOfState,
    Parameters,
    State,
    Template,
    adsorbate,
    default_cutoff,
    force_field_template,
    forcefield_name,
    home_dir,
    npt_template,
    num_adsorbate,
    os,
    pressure,
    shutil,
    si,
    temperatures,
):
    cutoff_radius = default_cutoff

    adsorbate_path = home_dir + f"molecules/{adsorbate}.json"
    params = Parameters.from_json([adsorbate], home_dir + "parameters/esper2023.json")
    eos = EquationOfState.pcsaft(params)

    NA = 6.02214076e23  # mol^-1

    def render(template_path, renderdict):
        with open(template_path) as file_:
            template = Template(file_.read())
        return template.render(renderdict)

    def write(text, path):
        with open(path, "w") as f:
            f.write(text)

    for temperature in temperatures:
        # estimate a cubic box that holds num_adsorbate molecules at the
        # PC-SAFT equilibrium density for this (T, p)
        state = State(eos, temperature=temperature * si.KELVIN, pressure=pressure)
        density = state.density / (si.MOL / si.METER**3)  # mol/m^3
        volume_m3 = (num_adsorbate / NA) / density
        box_length = (volume_m3 ** (1 / 3)) * 1e10  # Angstrom

        assert box_length / 2 > cutoff_radius / si.ANGSTROM, (
            f"box too small for the {cutoff_radius / si.ANGSTROM} A cutoff "
            f"at {temperature} K (box_length={box_length:.2f} A) -- "
            "increase num_adsorbate or lower the cutoff"
        )

        print(temperature, "density [mol/m3] =", density, "-> box length =", box_length)

        run_dir = f"simulations/{adsorbate}_npt_T{temperature}"
        working_path = home_dir + run_dir

        os.makedirs(working_path)

        shutil.copy(adsorbate_path, working_path + f"/{adsorbate}.json")

        ff_renderdict = {"cutoff_radius": cutoff_radius / si.ANGSTROM}
        ff_rendered = render(
            home_dir + f"forcefield/{forcefield_name}/{force_field_template}",
            ff_renderdict,
        )
        write(ff_rendered, working_path + "/force_field.json")

        sim_renderdict = {
            "adsorbate": adsorbate,
            "temperature": temperature,
            "pressure": pressure / si.PASCAL,
            "num_adsorbate": num_adsorbate,
            "box_length": box_length,
        }
        sim_rendered = render(home_dir + f"template/{npt_template}", sim_renderdict)
        write(sim_rendered, working_path + "/simulation.json")

        job_name = f"npt_{adsorbate}_{temperature}"
        job_rendered = render(
            home_dir + "template/slurm.job.template",
            {"job_name": job_name},
        )
        write(job_rendered, working_path + "/raspa.job")
    return


@app.cell(disabled=True)
def _(glob, home_dir, os, shutil):
    for folder in glob(home_dir + "simulations/*"):
        if os.path.isdir(folder):
            shutil.rmtree(folder)
    return


if __name__ == "__main__":
    app.run()
