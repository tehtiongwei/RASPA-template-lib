import marimo

__generated_with = "0.23.14"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import os
    import glob
    import numpy as np
    from tqdm import tqdm
    from matplotlib import pyplot as plt
    import re
    from feos import Parameters, EquationOfState, State, PhaseEquilibrium
    import si_units as si

    return (
        EquationOfState,
        Parameters,
        PhaseEquilibrium,
        glob,
        mo,
        np,
        os,
        pd,
        plt,
        si,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # RASPA 3 Simulation Parser

    This notebook parses output files of RASPA3 simulations.
    """)
    return


@app.cell
def _(np, pd):
    def parse_pure(file_paths, output_path, adsorbate):
        """
        Parse RASPA3 pure-component GCMC output files.
        """
        pressure = []
        partial_fugacity0 = []
        heat_ads_0 = []
        heat_ads_err_0 = []
        abs_loading_mol_uc0 = []
        abs_loading_mol_uc_err0 = []
        abs_loading_mol_kg0 = []
        abs_loading_mol_kg_err0 = []
        abs_loading_mg_g0 = []
        abs_loading_mg_g_err0 = []
        excess_mu0 = []
        excess_mu_err0 = []
        ideal_mu0 = []
        ideal_mu_err0 = []
        total_mu0 = []
        total_mu_err0 = []
        imposed_mu0 = []
        measured_fugacity0 = []
        measured_fugacity_err0 = []
        sim_time = []
        for file_path in file_paths:
            # print(f"Parsing {file_path}...")
            with open(file_path, "r", encoding="utf-8") as file:
                complete_check = None
                heat_data = []
                heat_err_data = []
                ads_switch0 = False
                enthalpy_flag = False
                # Widom-section per-file values (default NaN if the block is absent)
                excess_mu = np.nan
                excess_mu_err = np.nan
                ideal_mu = np.nan
                ideal_mu_err = np.nan
                total_mu = np.nan
                total_mu_err = np.nan
                imposed_mu = np.nan
                measured_fug = np.nan
                measured_fug_err = np.nan
                for line in file:
                    s = line.strip()
                    # Imposed system pressure, e.g. "Pressure:             10 [Pa]"
                    if line.startswith("Pressure:"):
                        pressure.append(float(line.split(':')[1].split('[')[0]))
                    # Component section marker, e.g. "Component 0 [ammonia]"
                    if f"[{adsorbate}]" in line:
                        ads_switch0 = True
                    # Component fugacity, e.g. "    Fugacity:   9.999... [Pa]"
                    # (excludes "Fugacity coefficient:", "Imposed/Measured fugacity:")
                    if s.startswith("Fugacity:") and ads_switch0 == True:
                        partial_fugacity0.append(float(line.split(':')[1].split('[Pa]')[0]))
                    # Enthalpy of adsorption block: the "[K]" summary line is followed
                    # by the "[kJ/mol]" line we want.
                    if "Enthalpy of adsorption:" in line:
                        enthalpy_flag = True
                        continue
                    if enthalpy_flag and "[kJ/mol]" in line:
                        heat_data.append(float(line.split('+/-')[0]))
                        heat_err_data.append(float(line.split('+/-')[1].split('[')[0]))
                        enthalpy_flag = False
                    # Widom chemical potentials in kJ/mol (the [K] block is skipped)
                    if s.startswith("Excess chemical potential:") and "[kJ/mol]" in line:
                        excess_mu = float(line.split(':')[1].split('+/-')[0])
                        excess_mu_err = float(line.split('+/-')[1].split('[')[0])
                    if s.startswith("Ideal chemical potential:") and "[kJ/mol]" in line:
                        ideal_mu = float(line.split(':')[1].split('+/-')[0])
                        ideal_mu_err = float(line.split('+/-')[1].split('[')[0])
                    if s.startswith("Total chemical potential:") and "[kJ/mol]" in line:
                        total_mu = float(line.split(':')[1].split('+/-')[0])
                        total_mu_err = float(line.split('+/-')[1].split('[')[0])
                    if s.startswith("Imposed chemical potential:") and "[kJ/mol]" in line:
                        imposed_mu = float(line.split(':')[1].split('[')[0])
                    # Widom measured fugacity
                    if s.startswith("Measured fugacity:"):
                        measured_fug = float(line.split(':')[1].split('+/-')[0])
                        measured_fug_err = float(line.split('+/-')[1].split('[')[0])
                    # Absolute loading in molecules per unit cell
                    if "Abs. loading average" in line and "[molecules/uc]" in line and ads_switch0 == True:
                        complete_check = float(line.split('+/-')[0].split()[-1])
                        abs_loading_mol_uc0.append(float(line.split('+/-')[0].split()[-1]))
                        abs_loading_mol_uc_err0.append(float(line.split('+/-')[1].split('[')[0]))
                    # Absolute loading in mol/kg framework
                    if "Abs. loading average" in line and "[mol/kg-framework]" in line and ads_switch0 == True:
                        abs_loading_mol_kg0.append(float(line.split('+/-')[0].split()[-1]))
                        abs_loading_mol_kg_err0.append(float(line.split('+/-')[1].split('[')[0]))
                    # Absolute loading in mg/g framework
                    if "Abs. loading average" in line and "[mg/g-framework]" in line and ads_switch0 == True:
                        abs_loading_mg_g0.append(float(line.split('+/-')[0].split()[-1]))
                        abs_loading_mg_g_err0.append(float(line.split('+/-')[1].split('[')[0]))
                    # Total wall-clock simulation time
                    if line.startswith("Total simulation time:"):
                        sim_time.append(float(line.split(':')[1].split('[')[0]))
                try:
                    heat_ads_0.append(heat_data[0])
                    heat_ads_err_0.append(heat_err_data[0])
                except:
                    heat_ads_0.append(np.nan)
                    heat_ads_err_0.append(np.nan)
                # Widom-section values: one entry per file
                excess_mu0.append(excess_mu)
                excess_mu_err0.append(excess_mu_err)
                ideal_mu0.append(ideal_mu)
                ideal_mu_err0.append(ideal_mu_err)
                total_mu0.append(total_mu)
                total_mu_err0.append(total_mu_err)
                imposed_mu0.append(imposed_mu)
                measured_fugacity0.append(measured_fug)
                measured_fugacity_err0.append(measured_fug_err)
            if isinstance(complete_check, float):
                pass
            else:
                abs_loading_mol_uc0.append(np.nan)
                abs_loading_mol_uc_err0.append(np.nan)
                abs_loading_mol_kg0.append(np.nan)
                abs_loading_mol_kg_err0.append(np.nan)
                abs_loading_mg_g0.append(np.nan)
                abs_loading_mg_g_err0.append(np.nan)
                sim_time.append(np.nan)
        dict = {
            'pressure_Pa': pressure,
            f'partial_fugacity_{adsorbate}': partial_fugacity0,
            f'measured_fugacity_{adsorbate}': measured_fugacity0,
            f'measured_fugacity_err_{adsorbate}': measured_fugacity_err0,
            f'abs_loading_mol_uc_{adsorbate}': abs_loading_mol_uc0,
            f'abs_loading_mol_uc_err_{adsorbate}': abs_loading_mol_uc_err0,
            f'abs_loading_mol_kg_{adsorbate}': abs_loading_mol_kg0,
            f'abs_loading_mol_kg_err_{adsorbate}': abs_loading_mol_kg_err0,
            f'abs_loading_mg_g_{adsorbate}': abs_loading_mg_g0,
            f'abs_loading_mg_g_err_{adsorbate}': abs_loading_mg_g_err0,
            f'heat_kj_mol_{adsorbate}': heat_ads_0,
            f'heat_kj_mol_err_{adsorbate}': heat_ads_err_0,
            f'excess_chem_pot_kj_mol_{adsorbate}': excess_mu0,
            f'excess_chem_pot_kj_mol_err_{adsorbate}': excess_mu_err0,
            f'ideal_chem_pot_kj_mol_{adsorbate}': ideal_mu0,
            f'ideal_chem_pot_kj_mol_err_{adsorbate}': ideal_mu_err0,
            f'total_chem_pot_kj_mol_{adsorbate}': total_mu0,
            f'total_chem_pot_kj_mol_err_{adsorbate}': total_mu_err0,
            f'imposed_chem_pot_kj_mol_{adsorbate}': imposed_mu0,
            'sim_time_sec': sim_time,
        }
        df = pd.DataFrame(dict)
        df.sort_values(by="pressure_Pa", inplace=True)
        if len(df) > 1:
            df.to_csv(output_path)

    return (parse_pure,)


@app.cell
def _(os):
    base_dir = '/pfs/10/work/st_ac139418-raspa_simulations/polar/RASPA3'
    results_dir = os.path.join(base_dir, 'results')
    adsorbates = ['ammonia', 'carbondioxide', 'methane', 'nitrogen', 'water']
    return adsorbates, results_dir


@app.cell
def _(mo):
    run_button = mo.ui.run_button(label="Parse runs")
    run_button
    return (run_button,)


@app.cell
def _(
    EquationOfState,
    Parameters,
    PhaseEquilibrium,
    adsorbates,
    glob,
    mo,
    np,
    os,
    parse_pure,
    results_dir,
    run_button,
    si,
):
    mo.stop(not run_button.value, mo.md("Click **Parse runs** to run parsing."))

    pcsaft_file = '/pfs/10/work/st_ac139418-raspa_simulations/polar/RASPA3/parameters/esper2023.json'

    structures = glob.glob('/pfs/10/work/st_ac139418-raspa_simulations/polar/RASPA3/structures/*.cif')

    vapor_pressures = []
    run_dir = '/pfs/10/work/st_ac139418-raspa_simulations/polar/RASPA3/simulations/'

    for adsorbate in adsorbates:

        print(f"Parsing {adsorbate}: ")

        parameters = Parameters.from_json([adsorbate.replace('carbondioxide','carbon dioxide')], pure_path=pcsaft_file)
        eos = EquationOfState.pcsaft(parameters)
        vapor_pressure = PhaseEquilibrium.vapor_pressure(eos, 298.15*si.KELVIN)[0]
        if vapor_pressure is not None:
            vapor_pressures.append(vapor_pressure/si.PASCAL)
        else:
            vapor_pressures.append(np.nan)

        with mo.status.progress_bar(
            total=len(structures),
            title=f"Parsing {adsorbate}",
            subtitle="Processing structures",
            remove_on_exit=False,
        ) as bar:
            for structure in structures:
                structure_name = os.path.splitext(os.path.basename(structure))[0]
                simulation_paths = glob.glob(f"{run_dir}{adsorbate}_{structure_name}")

                for path in simulation_paths:
                    result_files = glob.glob(f"{path}/p_*/output/output*.txt")
                    tmp = path.replace(f"{run_dir}",'')
                    output_file = f"{results_dir}/{tmp}.csv"

                    parse_pure(result_files, output_file, adsorbate)
                bar.update()
    return


@app.cell
def result_lookup(adsorbates, glob, mo, os, results_dir):
    result_lookup = {}
    for _f in sorted(glob.glob(os.path.join(results_dir, '*.csv'))):
        _base = os.path.splitext(os.path.basename(_f))[0]
        for _a in adsorbates:
            if _base.startswith(_a + '_'):
                result_lookup.setdefault(_a, {})[_base[len(_a) + 1:]] = _f
                break
    mo.md(f"Found results for {len(result_lookup)} adsorbates "
          f"({sum(len(v) for v in result_lookup.values())} adsorbent/adsorbate pairs).")
    return (result_lookup,)


@app.cell
def property_labels():
    PROPERTY_LABELS = {
        'abs_loading_mol_kg': 'Absolute loading [mol/kg]',
        'abs_loading_mg_g': 'Absolute loading [mg/g]',
        'abs_loading_mol_uc': 'Absolute loading [molecules/uc]',
        'heat_kj_mol': 'Enthalpy of adsorption [kJ/mol]',
    }
    return (PROPERTY_LABELS,)


@app.cell
def _(mo, result_lookup):
    adsorbate_dropdown = mo.ui.dropdown(
        options=sorted(result_lookup.keys()),
        value=sorted(result_lookup.keys())[0] if result_lookup else None,
        label='Adsorbate',
    )
    return (adsorbate_dropdown,)


@app.cell
def _(adsorbate_dropdown, mo, result_lookup):
    _structures = sorted(result_lookup.get(adsorbate_dropdown.value, {}).keys())
    adsorbent_dropdown = mo.ui.dropdown(
        options=_structures,
        value=_structures[0] if _structures else None,
        label='Adsorbent (structure)',
    )
    return (adsorbent_dropdown,)


@app.cell
def _(PROPERTY_LABELS, mo):
    property_dropdown = mo.ui.dropdown(
        options={
            label: key
            for key, label in PROPERTY_LABELS.items()
            if key != 'heat_kj_mol'
        },
        value=PROPERTY_LABELS['abs_loading_mol_kg'],
        label='Loading units',
    )
    return (property_dropdown,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Isotherm plots
    """)
    return


@app.cell
def _(adsorbate_dropdown, adsorbent_dropdown, mo, property_dropdown):
    mo.hstack([adsorbate_dropdown, adsorbent_dropdown, property_dropdown])
    return


@app.cell
def plot_isotherm(plt):
    def plot_isotherm(df, y_col, yerr_col, ylabel, title):
        fig, ax = plt.subplots()
        ax.errorbar(
            df['pressure_Pa'], df[y_col],
            yerr=df.get(yerr_col),
            marker='o', linestyle='-', capsize=3,
        )
        ax.set_xscale('log')
        ax.set_xlabel('Pressure [Pa]')
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        return fig

    return (plot_isotherm,)


@app.cell
def isotherm_df(adsorbate_dropdown, adsorbent_dropdown, pd, result_lookup):
    _path = result_lookup.get(adsorbate_dropdown.value, {}).get(adsorbent_dropdown.value)
    isotherm_df = pd.read_csv(_path) if _path is not None else None
    return (isotherm_df,)


@app.cell
def loading_plot(
    PROPERTY_LABELS,
    adsorbate_dropdown,
    adsorbent_dropdown,
    isotherm_df,
    mo,
    plot_isotherm,
    property_dropdown,
):
    if isotherm_df is None:
        loading_plot = mo.md('No data available for this selection.')
    else:
        _prop_key = property_dropdown.value
        loading_plot = plot_isotherm(
            isotherm_df,
            f'{_prop_key}_{adsorbate_dropdown.value}',
            f'{_prop_key}_err_{adsorbate_dropdown.value}',
            PROPERTY_LABELS[_prop_key],
            f'{adsorbate_dropdown.value} on {adsorbent_dropdown.value}',
        )
    return (loading_plot,)


@app.cell
def enthalpy_plot(
    PROPERTY_LABELS,
    adsorbate_dropdown,
    adsorbent_dropdown,
    isotherm_df,
    mo,
    plot_isotherm,
):
    if isotherm_df is None:
        enthalpy_plot = mo.md('No data available for this selection.')
    else:
        enthalpy_plot = plot_isotherm(
            isotherm_df,
            f'heat_kj_mol_{adsorbate_dropdown.value}',
            f'heat_kj_mol_err_{adsorbate_dropdown.value}',
            PROPERTY_LABELS['heat_kj_mol'],
            f'{adsorbate_dropdown.value} on {adsorbent_dropdown.value}',
        )
    return (enthalpy_plot,)


@app.cell
def isotherm_plots(enthalpy_plot, loading_plot, mo):
    mo.hstack([loading_plot, enthalpy_plot])
    return


if __name__ == "__main__":
    app.run()
