import numpy as np
import matplotlib.pyplot as plt
from openpyxl.utils.dataframe import dataframe_to_rows
from scipy.stats import norm
import pandas as pd
import tkinter as tk
from tkinter import ttk
from tkinter import font
from tkinter import messagebox
from tkinter import filedialog
import openpyxl
from fitting import fit_parameters, compare_models, observations
from initial_amounts import DEFAULT_BOUND_FRACTION, convert_mass, split_initial_mass
from reversible_binding import binding_rates, simulate_release


def check():
    try:
        global geometry
        if geometry_var.get() == 1:
            geometry = 'slab'
        if geometry_var.get() == 2:
            geometry = 'cylinder'
        if geometry_var.get() == 3:
            geometry = 'sphere'
        global plot
        plot = []
        if plot_q.get() == 1:
            plot.append('Q')
        if plot_flux.get() == 1:
            plot.append('flux')
        if plot_total_flux.get() == 1:
            plot.append('total_flux')
        if plot_concentration.get() == 1:
            plot.append('concentration')
        global define_parameters
        define_parameters = True
        global choose_geometry
        choose_geometry = True
        global define_functions
        define_functions = True
        global Input_Parameters
        Input_Parameters = define_input_parameters()
        if len(Input_Parameters) < 3:
            raise ValueError
        global Output_Parameters
        Output_Parameters = define_output_parameters()
        if len(Output_Parameters) < 3:
            raise ValueError
        global N
        N = get_entry_value(entry_N)  # Number of compartments
        N = int(N)
        global count
        count = int(get_entry_value(entry_count))  # Number of particles / fibres
        global mass, mass_free, mass_bound, k_off, k_on
        mass = get_entry_value(entry_mass)  # Total initial drug mass per particle/fibre (M)
        bound_fraction = get_entry_value(entry_bound_percent) / 100.0
        # Validate loading before converting units or running the solver.
        split_initial_mass(mass, bound_fraction)
        k_off = get_entry_value(entry_k_off)
        binding_rates(bound_fraction, k_off)
        global v
        v = get_entry_value(entry_v)  # Erosion front velocity (L/T)
        global D
        D = get_entry_value(entry_D)  # Diffusion coefficient (L^2/T)
        global R0
        R0 = get_entry_value(entry_R0)  # Initial radius/width (L)
        global h
        h = get_entry_value(entry_h)  # Height of cylinder (L)
        global slab_area
        slab_area = get_entry_value(entry_slab_area)  # Area if solving in a slab (L^2)
        global kp
        kp = N * D / h  # Permeability coefficient with constant volume (L/T)
        global t0
        t0 = get_entry_value(entry_t0)  # Start time (T)
        global tm
        tm = get_entry_value(entry_tm)  # End time (T)
        global ti
        ti = get_entry_value(entry_ti)  # How many time intervals
        ti = int(ti)
        global tolerance
        tolerance = get_entry_value(entry_tolerance)  # Determine when to stop kpn2 from growing
        global SD
        SD = get_entry_value(entry_SD)  # Standard deviation of distribution (L)
        global bins
        bins = int(get_entry_value(entry_bins))  # Number of bins in distribution
        # This next part just converts units
        mass = convert_mass(mass, Input_Parameters[0], Output_Parameters[0])
        mass_free, mass_bound = split_initial_mass(mass, bound_fraction)

        if Input_Parameters[1] != Output_Parameters[1]:
            if Input_Parameters[1] == 'pm':
                v = v * 1e-12
                D = D * 1e-24
                R0 = R0 * 1e-12
                h = h * 1e-12
                slab_area = slab_area * 1e-24
                kp = kp * 1e-12
                SD = SD * 1e-12
            if Input_Parameters[1] == 'nm':
                v = v * 1e-9
                D = D * 1e-18
                R0 = R0 * 1e-9
                h = h * 1e-9
                slab_area = slab_area * 1e-18
                kp = kp * 1e-9
                SD = SD * 1e-9
            if Input_Parameters[1] == 'um':
                v = v * 1e-6
                D = D * 1e-12
                R0 = R0 * 1e-6
                h = h * 1e-6
                slab_area = slab_area * 1e-12
                kp = kp * 1e-6
                SD = SD * 1e-6
            if Input_Parameters[1] == 'mm':
                v = v * 1e-3
                D = D * 1e-6
                R0 = R0 * 1e-3
                h = h * 1e-3
                slab_area = slab_area * 1e-6
                kp = kp * 1e-3
                SD = SD * 1e-3
            if Input_Parameters[1] == 'cm':
                v = v * 1e-2
                D = D * 1e-4
                R0 = R0 * 1e-2
                h = h * 1e-2
                slab_area = slab_area * 1e-4
                kp = kp * 1e-2
                SD = SD * 1e-2
            if Output_Parameters[1] == 'pm':
                v = v * 1e12
                D = D * 1e24
                R0 = R0 * 1e12
                h = h * 1e12
                slab_area = slab_area * 1e12
                kp = kp * 1e12
                SD = SD * 1e12
            if Output_Parameters[1] == 'nm':
                v = v * 1e9
                D = D * 1e18
                R0 = R0 * 1e9
                h = h * 1e9
                slab_area = slab_area * 1e18
                kp = kp * 1e9
                SD = SD * 1e9
            if Output_Parameters[1] == 'um':
                v = v * 1e6
                D = D * 1e12
                R0 = R0 * 1e6
                h = h * 1e6
                slab_area = slab_area * 1e12
                kp = kp * 1e6
                SD = SD * 1e6
            if Output_Parameters[1] == 'mm':
                v = v * 1e3
                D = D * 1e6
                R0 = R0 * 1e3
                h = h * 1e3
                slab_area = slab_area * 1e6
                kp = kp * 1e3
                SD = SD * 1e3
            if Output_Parameters[1] == 'cm':
                v = v * 1e2
                D = D * 1e4
                R0 = R0 * 1e2
                h = h * 1e2
                slab_area = slab_area * 1e4
                kp = kp * 1e2
                SD = SD * 1e2

        if Input_Parameters[2] != Output_Parameters[2]:
            if Input_Parameters[2] == 'min':
                v = v / 60
                D = D / 60
                kp = kp / 60
                t0 = t0 * 60
                tm = tm * 60
            if Input_Parameters[2] == 'hour':
                v = v / 3600
                D = D / 3600
                kp = kp / 3600
                t0 = t0 * 3600
                tm = tm * 3600
            if Input_Parameters[2] == 'day':
                v = v / 86400
                D = D / 86400
                kp = kp / 86400
                t0 = t0 * 86400
                tm = tm * 86400
            if Input_Parameters[2] == 'year':
                v = v / 31536000
                D = D / 31536000
                kp = kp / 31536000
                t0 = t0 * 31536000
                tm = tm * 31536000
            if Output_Parameters[2] == 'min':
                v = v * 60
                D = D * 60
                kp = kp * 60
                t0 = t0 / 60
                tm = tm / 60
            if Output_Parameters[2] == 'hour':
                v = v * 3600
                D = D * 3600
                kp = kp * 3600
                t0 = t0 / 3600
                tm = tm / 3600
            if Output_Parameters[2] == 'day':
                v = v * 86400
                D = D * 86400
                kp = kp * 86400
                t0 = t0 / 86400
                tm = tm / 86400
            if Output_Parameters[2] == 'year':
                v = v * 31536000
                D = D * 31536000
                kp = kp * 31536000
                t0 = t0 / 31536000
                tm = tm / 31536000

        seconds = {'s': 1, 'min': 60, 'hour': 3600, 'day': 86400, 'year': 31536000}
        k_off *= seconds[Output_Parameters[2]] / seconds[Input_Parameters[2]]
        k_on, k_off = binding_rates(bound_fraction, k_off)

        if Output_Parameters[0] == 'ug':
            Output_Parameters[0] = r'\mu g'  # Fixes display of mu in figure titles

        if Output_Parameters[1] == 'um':
            Output_Parameters[1] = r'\mu m'  # Fixes display of mu in figure titles

        global experimental_time_column_number
        if entry_time_column.get() != '':
            experimental_time_column_number = int(get_entry_value(entry_time_column))
        else:
            experimental_time_column_number = -1

        global experimental_flux_column_number
        if entry_flux_column.get() != '':
            experimental_flux_column_number = int(get_entry_value(entry_flux_column))
        else:
            experimental_flux_column_number = -1

        global experimental_total_flux_column_number
        if entry_total_flux_column.get() != '':
            experimental_total_flux_column_number = int(get_entry_value(entry_total_flux_column))
        else:
            experimental_total_flux_column_number = -1

        global experimental_release_column_number
        if entry_release_column.get() != '':
            experimental_release_column_number = int(get_entry_value(entry_release_column))
        else:
            experimental_release_column_number = -1

        global experimental_x_column_number  # This is desplayed wrong in GUI heading
        if entry_x_column.get() != '':
            experimental_x_column_number = int(get_entry_value(entry_x_column))
        else:
            experimental_x_column_number = -1

        global experimental_concentration_column_number  # This is desplayed wrong in GUI heading
        if entry_concentration_column.get() != '':
            experimental_concentration_column_number = int(get_entry_value(entry_concentration_column))
        else:
            experimental_concentration_column_number = -1

    except ValueError as exc:
        tk.messagebox.showerror("Error", str(exc))
        return False
    except NameError:
        tk.messagebox.showerror("Error", "All parameters must be entered!")
        return False
    return True

    # print("check end")


def define_params():
    global experimental_time, experimental_flux, y_regression, experimental_total_flux
    global experimental_release, experimental_x, experimental_concentration, experimental_sigma
    global t
    t = np.linspace(t0, tm, ti)
    experimental_flux, experimental_total_flux, experimental_release = [], [], []
    experimental_concentration, experimental_x, experimental_sigma = [], [], None
    if not enter_experimental_data.get():
        return
    if experimental_time_column_number <= 0:
        raise ValueError('Select an experimental time column.')
    choices = [(experimental_release_column_number, 'release'),
               (experimental_flux_column_number, 'flux'),
               (experimental_total_flux_column_number, 'total_flux')]
    selected = [(column, name) for column, name in choices if column > 0]
    if len(selected) != 1 or experimental_concentration_column_number > 0:
        raise ValueError('Select exactly one release or flux column for fitting.')
    if 'imported_data_1' not in globals():
        raise ValueError('Open an experimental data file first.')
    column, observable = selected[0]
    sigma_column = int(entry_sigma_column.get()) if entry_sigma_column.get().strip() else 0
    if sigma_column < 0:
        raise ValueError('Uncertainty column must be positive or blank.')
    try:
        times = np.asarray(imported_data_1[experimental_time_column_number - 1], float)
        values = np.asarray(imported_data_1[column - 1], float)
        sigma = np.asarray(imported_data_1[sigma_column - 1], float) if sigma_column else None
    except (IndexError, ValueError) as exc:
        raise ValueError('Select valid numeric columns. The GUI spreadsheet must have no header row.') from exc
    times, values, experimental_sigma = observations(times, values, sigma)
    experimental_time, y_regression = [times], [values]
    if observable == 'release':
        experimental_release = [values]
    elif observable == 'flux':
        experimental_flux = [values]
    else:
        experimental_total_flux = [values]


def calculate(time, D, v, off_rate=None, observations_only=False):
    """Run transport, sampling observations directly during parameter fitting."""
    global Q1, J_out, J_total, solver, bound_solver, concentration_radius
    global free_remaining, bound_remaining, simulation_result
    sample_times = np.unique(np.asarray(time, float)) if observations_only else np.linspace(t0, tm, ti)
    sample_count = len(sample_times)
    if ti < 2 or t0 < 0 or tm <= t0:
        raise ValueError('Use at least two time points and 0 <= start < end time.')
    rate = k_off if off_rate is None else off_rate
    fraction = mass_bound / mass
    if count < 1:
        raise ValueError('Number of particles/fibres must be positive.')
    if not np.isfinite(SD) or SD < 0 or bins < 1:
        raise ValueError('Size standard deviation must be nonnegative and bins positive.')
    if use_distribution.get() and geometry == 'slab':
        raise ValueError('Size distributions are supported for cylinders and spheres.')

    def run(radius):
        return simulate_release(
            sample_times, geometry=geometry, radius=radius, compartments=N,
            diffusion=D, erosion=v, total_mass=mass, bound_fraction=fraction,
            k_off=rate, height=h, slab_area=slab_area, tolerance=tolerance)

    radii = np.array([R0])
    weights = np.array([1 if geometry == 'slab' else count])
    if use_distribution.get() and SD > 0:
        # Deterministic quantiles keep the same size population during fitting.
        sizes = norm.ppf((np.arange(count) + 0.5) / count, loc=R0, scale=SD)
        if np.any(sizes <= 0):
            raise ValueError('Size distribution includes nonpositive radii; reduce SD.')
        if np.ptp(sizes) == 0:
            radii, weights = sizes[:1], np.array([count])
        else:
            populations, edges = np.histogram(sizes, bins=bins)
            radii = (edges[:-1] + edges[1:]) / 2
            occupied = populations > 0
            radii, weights = radii[occupied], populations[occupied]

    Q1, J_total, J_out = (np.zeros(sample_count) for _ in range(3))
    free_remaining, bound_remaining = (np.zeros(sample_count) for _ in range(2))
    for radius, weight in zip(radii, weights):
        result = run(radius)
        Q1 += weight * result['released_mass']
        J_total += weight * result['release_rate']
        J_out += weight * result['flux']
        free_remaining += weight * result['free_mass'].sum(axis=1)
        bound_remaining += weight * result['bound_mass'].sum(axis=1)
    J_out /= weights.sum()
    # A size population has no single spatial profile; show the mean-radius
    # object's profile while the time histories above include the population.
    simulation_result = result if len(radii) == 1 and radii[0] == R0 else run(R0)
    active = simulation_result['volumes'][-1] > 0
    concentration_radius = simulation_result['centers'][-1, active]
    solver = simulation_result['free_concentration'][:, active]
    bound_solver = simulation_result['bound_concentration'][:, active]
    if enter_experimental_data.get():
        requested = np.asarray(time, dtype=float)
        if np.any(requested < t0) or np.any(requested > tm):
            raise ValueError('The simulation time range must cover the experimental times.')
        if len(experimental_concentration):
            raise ValueError('Fit release or flux data; spatial concentration fitting is not supported.')
        values = Q1 if len(experimental_release) else (
            J_total if len(experimental_total_flux) else J_out)
        if len(experimental_release) and release_percent.get():
            values = values * 100 / (mass * weights.sum())
        return np.interp(requested, sample_times, values)
    return Q1


def define_input_parameters():
    Input_Parameters = []
    # Choose from pg, ng, ug, mg, g, kg
    if input_mass_var.get() == 1:
        Input_Parameters.append('pg')
    if input_mass_var.get() == 2:
        Input_Parameters.append('ng')
    if input_mass_var.get() == 3:
        Input_Parameters.append('ug')
    if input_mass_var.get() == 4:
        Input_Parameters.append('mg')
    if input_mass_var.get() == 5:
        Input_Parameters.append('g')
    if input_mass_var.get() == 6:
        Input_Parameters.append('kg')
    #             pm, nm, um, mm, cm, m
    if input_length_var.get() == 1:
        Input_Parameters.append('pm')
    if input_length_var.get() == 2:
        Input_Parameters.append('nm')
    if input_length_var.get() == 3:
        Input_Parameters.append('um')
    if input_length_var.get() == 4:
        Input_Parameters.append('mm')
    if input_length_var.get() == 5:
        Input_Parameters.append('cm')
    if input_length_var.get() == 6:
        Input_Parameters.append('m')
    #             s, min, hour, day, year
    if input_time_var.get() == 1:
        Input_Parameters.append('s')
    if input_time_var.get() == 2:
        Input_Parameters.append('min')
    if input_time_var.get() == 3:
        Input_Parameters.append('hour')
    if input_time_var.get() == 4:
        Input_Parameters.append('day')
    if input_time_var.get() == 5:
        Input_Parameters.append('year')
    return Input_Parameters


def define_output_parameters():
    Output_Parameters = []
    # Choose from pg, ng, ug, mg, g, kg
    if output_mass_var.get() == 1:
        Output_Parameters.append('pg')
    if output_mass_var.get() == 2:
        Output_Parameters.append('ng')
    if output_mass_var.get() == 3:
        Output_Parameters.append('ug')
    if output_mass_var.get() == 4:
        Output_Parameters.append('mg')
    if output_mass_var.get() == 5:
        Output_Parameters.append('g')
    if output_mass_var.get() == 6:
        Output_Parameters.append('kg')
    #             pm, nm, um, mm, cm, m
    if output_length_var.get() == 1:
        Output_Parameters.append('pm')
    if output_length_var.get() == 2:
        Output_Parameters.append('nm')
    if output_length_var.get() == 3:
        Output_Parameters.append('um')
    if output_length_var.get() == 4:
        Output_Parameters.append('mm')
    if output_length_var.get() == 5:
        Output_Parameters.append('cm')
    if output_length_var.get() == 6:
        Output_Parameters.append('m')
    #             s, min, hour, day, year
    if output_time_var.get() == 1:
        Output_Parameters.append('s')
    if output_time_var.get() == 2:
        Output_Parameters.append('min')
    if output_time_var.get() == 3:
        Output_Parameters.append('hour')
    if output_time_var.get() == 4:
        Output_Parameters.append('day')
    if output_time_var.get() == 5:
        Output_Parameters.append('year')
    return Output_Parameters


def get_entry_value(entr):
    vals = entr.get().split(' ')
    if len(vals) > 0:
        return float(vals[0])
    return float(entr.get())


def regression():
    global stat_D, stat_v, stat_k_off, k_on, k_off, fit_result, comparison, original_Q
    comparison, fit_result, original_Q = None, None, None
    if not enter_experimental_data.get():
        calculate(t, D, v)
        return
    times, values = experimental_time[0], y_regression[0]
    if np.any(times < t0) or np.any(times > tm):
        raise ValueError('The plot time range must cover all fitted observations.')
    predict = lambda ts, d, velocity, off: calculate(ts, d, velocity, off, observations_only=True)
    if fit_binding.get():
        if not 0 < mass_bound / mass < 1:
            raise ValueError('Fitting binding requires an initial bound percentage strictly between 0 and 100.')
        rates = np.geomspace(.001 / times.max(), 100 / times.max(), 7) if profile_binding.get() else []
        comparison = compare_models(predict, times, values, [D, v, k_off], radius=R0,
                                    sigma=experimental_sigma, profile_rates=rates,
                                    progress=lambda message: print(message, flush=True))
        fit_result = comparison['reversible']
        baseline = comparison['irreversible']
        calculate(t, baseline['D'], baseline['v'], 0)
        original_Q = Q1.copy()
    else:
        fit_result = fit_parameters(predict, times, values, [D, v, k_off], radius=R0,
                                    sigma=experimental_sigma, fixed_off=k_off)
        if not fit_result['success']:
            raise RuntimeError('Fit did not converge: ' + fit_result['message'])
    stat_D, stat_v, stat_k_off = (fit_result[name] for name in ['D', 'v', 'k_off'])
    k_off = stat_k_off
    k_on, k_off = binding_rates(mass_bound / mass, k_off)
    calculate(t, stat_D, stat_v, k_off)


def save_calcilated_data():
    file_name = tk.filedialog.asksaveasfilename()
    if not file_name:
        return

    wb = openpyxl.Workbook()
    i = 0
    t_label = 'Time ({})'.format(Output_Parameters[2])
    ws = wb.active

    # Plot the amount of drug released over time.
    if 'Q' in plot:
        if i == 0:
            ws.title = "Amount of Drug Released"
        else:
            ws = wb.create_sheet("Amount of Drug Released")

        Q_label = 'Amount of Drug Released ({})'.format(Output_Parameters[0])
        dataset = pd.DataFrame({t_label: t, Q_label: Q1}, columns=[t_label, Q_label])

        for r in dataframe_to_rows(dataset, index=False, header=True):
            ws.append(r)

        i = i + 1

    # # Plot the flux
    if 'flux' in plot:
        if i == 0:
            ws.title = "Flux per Unit Area"
        else:
            ws = wb.create_sheet("Flux per Unit Area")

        J_label = 'Flux per Unit Area ({}/{}/{}^2)'.format(Output_Parameters[0], Output_Parameters[2], Output_Parameters[1])
        dataset = pd.DataFrame({t_label: t[0:len(J_out)], J_label: J_out}, columns=[t_label, J_label])

        for r in dataframe_to_rows(dataset, index=False, header=True):
            ws.append(r)

        i = i + 1

    # Plot the concentration values
    if 'concentration' in plot:
        if i == 0:
            ws.title = "Flux per Unit Area"
        else:
            ws = wb.create_sheet("Concentration")

        R_label = 'Radius ({})'.format(Output_Parameters[1])
        C_label = 'Concentration ({}/{}^3)'.format(Output_Parameters[0], Output_Parameters[1])
        dataset = pd.DataFrame({R_label: concentration_radius,
                                'Free ' + C_label: solver[-1, :],
                                'Bound ' + C_label: bound_solver[-1, :]})

        for r in dataframe_to_rows(dataset, index=False, header=True):
            ws.append(r)

        i = i + 1

    # Plot the total flux
    if 'total_flux' in plot:
        if i == 0:
            ws.title = "Flux per Unit Area"
        else:
            ws = wb.create_sheet("Total Flux Out")

        F_label = 'Total Flux Out ({}/{})'.format(Output_Parameters[0], Output_Parameters[2])
        dataset = pd.DataFrame({t_label: t[0:len(J_total)], F_label: J_total}, columns=[t_label, F_label])

        for r in dataframe_to_rows(dataset, index=False, header=True):
            ws.append(r)

    ws = wb.create_sheet('Drug mass balance')
    for row in dataframe_to_rows(pd.DataFrame({
            t_label: t, 'Free remaining': free_remaining,
            'Bound remaining': bound_remaining, 'Released': Q1}), index=False):
        ws.append(row)
    ws.cell(1, 5, 'Mass unit: ' + Output_Parameters[0])
    ws.cell(2, 5, 'k_off (1/' + Output_Parameters[2] + ')')
    ws.cell(2, 6, k_off)
    ws.cell(3, 5, 'k_on (1/' + Output_Parameters[2] + ')')
    ws.cell(3, 6, k_on)
    if fit_result is not None:
        ws = wb.create_sheet('Fit summary')
        ws.append(['Model', 'D', 'v', 'k_off', 'RMSE', 'Objective', 'Converged', 'At bounds'])
        fitted = {'reversible': fit_result} if comparison is None else {
            name: comparison[name] for name in ['irreversible', 'reversible']}
        for name, fit in fitted.items():
            ws.append([name, fit['D'], fit['v'], fit['k_off'], fit['rmse'],
                       fit['objective'], fit['success'], ', '.join(fit['at_bounds'])])
        ws.append(['Time unit', Output_Parameters[2], 'Length unit', Output_Parameters[1]])
        ws.append(['Profile scores are descriptive, not confidence intervals.'])
        ws = wb.create_sheet('Residuals')
        ws.append(['Time', 'Observed', 'Predicted', 'Residual'])
        for row in zip(experimental_time[0], y_regression[0], fit_result['prediction'], fit_result['residuals']):
            ws.append([float(item) for item in row])
    if comparison is not None:
        ws = wb.create_sheet('Model comparison')
        ws.append(['Time', 'Irreversible released mass', 'Reversible released mass', 'Difference'])
        for row in zip(t, original_Q, Q1, Q1 - original_Q):
            ws.append([float(item) for item in row])
        ws = wb.create_sheet('Rate profile')
        ws.append(['k_off', 'D', 'v', 'Objective', 'Delta objective', 'Converged'])
        for fit in comparison['profile']:
            ws.append([fit['k_off'], fit['D'], fit['v'], fit['objective'],
                       fit['delta_objective'], fit['success']])
    wb.save(file_name if file_name.lower().endswith('.xlsx') else file_name + '.xlsx')


def show_results():
    rows = 2
    columns = 2
    x_text_size = 12
    y_text_size = 11
    Q_position = 3
    flux_position = 1
    concentration_position = 4
    total_flux_position = 2
    plt.subplots_adjust(
        wspace=0.5,
        hspace=0.5,
    )
    print("{:.2f}".format(Q1[-1]))
    release_label = tk.Label(output_results_root, text='RESULTS', font=arial)
    release_label.grid(row=0, column=0, padx=30, pady=15, sticky=tk.N)

    coefficients_label = tk.Label(output_results_root, text='Some input parameters for the graph are:', font=arial)
    coefficients_label.grid(row=1, column=0, padx=30, pady=3, sticky=tk.N)

    D_v_N_label = tk.Label(output_results_root,
                           text='D = {:.2e} {}^2/{},    v = {:.2e} {}/{},    N = {}'.format(D, Output_Parameters[1],
                                                                                            Output_Parameters[2],
                                                                                            v, Output_Parameters[1],
                                                                                            Output_Parameters[2], N),
                           font=arial)

    D_v_N_label.grid(row=2, column=0, padx=30, pady=3, sticky=tk.N)

    R_CV_label = tk.Label(output_results_root,
                          text='R0 = {:.2f} {},    CV = {:.2f}'.format(R0, Output_Parameters[1], SD / R0), font=arial)
    R_CV_label.grid(row=3, column=0, padx=30, pady=3, sticky=tk.N)

    mass_label = tk.Label(
        output_results_root,
        text='Initial drug per particle/fibre: total {:.6g}, free {:.6g}, bound {:.6g} {} ({:.2f}% bound)'.format(
            mass, mass_free, mass_bound, Output_Parameters[0], mass_bound / mass * 100),
        font=arial)
    mass_label.grid(row=4, column=0, padx=30, pady=10, sticky=tk.N)
    tk.Label(output_results_root,
             text='Binding rates: k_off = {:.4g}, k_on = {:.4g} (1/{})'.format(
                 k_off, k_on, Output_Parameters[2]), font=arial).grid(row=8, column=0)


    # -=-=-=-=-=- the following prints some relevant information to screen after calculations are complete

    if enter_experimental_data.get() is True:
        info_best_fit_label = tk.Label(output_results_root, text="The parameters with best fit are below:", font=arial)
        info_best_fit_label.grid(row=5, column=0, padx=30, pady=3, sticky=tk.N)

        tk.Label(output_results_root,
                 text='D = {:.4e}, v = {:.4e}, k_off = {:.4e} (output units)'.format(
                     stat_D, stat_v, stat_k_off), font=arial).grid(row=6, column=0)
        fit_note = 'RMSE = {:.4g}; bounds: {}'.format(
            fit_result['rmse'], ', '.join(fit_result['at_bounds']) or 'none')
        if comparison is not None:
            fit_note += '; irreversible RMSE = {:.4g}'.format(comparison['irreversible']['rmse'])
            if comparison['warnings']:
                fit_note += '\n' + '\n'.join(comparison['warnings'])
        tk.Label(output_results_root, text=fit_note, font=arial).grid(row=7, column=0)

    style.configure('Save.TButton', font=arial, borderless=1)
    save_calcilated_data_button = ttk.Button(output_results_root, text="Save fitted points",
                                             command=lambda: [save_calcilated_data()], style='Save.TButton')
    save_calcilated_data_button.grid(row=9, padx=30, column=0, pady=3)

    "###-=-=-=-=-=-=-=-=-=-=-=-=- Graph Results -=-=-=-=-=-=-=-=-=-=-=-=-=-###"
    if make_graphs.get() is True:
        # Plot experimental results
        if enter_experimental_data.get() is True:

            for i in range(len(experimental_flux)):
                if type(experimental_flux[i]) == np.ndarray:
                    if i == 0:
                        plt.subplot(rows, columns, flux_position)
                    plt.plot(experimental_time, experimental_flux[i])

            for i in range(len(experimental_total_flux)):
                if type(experimental_total_flux[i]) == np.ndarray:
                    if i == 0:
                        plt.subplot(rows, columns, total_flux_position)
                    plt.plot(experimental_time, experimental_total_flux[i])

            for i in range(len(experimental_release)):
                if type(experimental_release[i]) == np.ndarray:
                    if i == 0:
                        plt.subplot(rows, columns, Q_position)
                    scale = mass * (1 if geometry == 'slab' else count) / 100 if release_percent.get() else 1
                    plt.plot(experimental_time[0], experimental_release[i] * scale, 'ok', label='Observed')

            for i in range(len(experimental_concentration)):
                if type(experimental_concentration[i]) == np.ndarray:
                    if i == 0:
                        plt.subplot(rows, columns, concentration_position)
                    plt.plot(experimental_x, experimental_concentration[i])

        # Plot the amount of drug released over time.
        if 'Q' in plot:
            plt.subplot(rows, columns, Q_position)
            plt.plot(t, Q1, ':b', label='Reversible' if comparison is not None else 'Model')
            if original_Q is not None:
                plt.plot(t, original_Q, '--', color='gray', label='Irreversible')
                plt.legend()
            plt.xlabel(f'Time (${Output_Parameters[2]}$)', fontsize=x_text_size)
            plt.ylabel(f'Amount of Drug Released (${Output_Parameters[0]}$)',
                       fontsize=y_text_size)

        # Plot the flux
        if 'flux' in plot:
            plt.subplot(rows, columns, flux_position)
            plt.plot(t[0:len(J_out)], J_out, 'r')
            plt.xlabel(f"Time (${Output_Parameters[2]}$)", fontsize=x_text_size)
            plt.ylabel(f"Flux per Unit Area "
                       f"(${Output_Parameters[0]}/{Output_Parameters[2]}"
                       f"/{Output_Parameters[1]}^2$)",
                       fontsize=y_text_size)

        # Plot the concentration values
        if 'concentration' in plot:
            plt.subplot(rows, columns, concentration_position)
            plt.plot(concentration_radius, solver[-1, :], 'o-', label='Free')
            plt.plot(concentration_radius, bound_solver[-1, :], 's-', label='Bound')
            plt.legend()
            plt.title('Final concentrations (mean radius for distributions)')
            plt.xlabel(f"Radius (${Output_Parameters[1]}$)", fontsize=x_text_size)
            plt.ylabel("Concentration "
                       f"(${Output_Parameters[0]}/{Output_Parameters[1]}^3$)",
                       fontsize=y_text_size)
            plt.xticks(np.linspace(0, R0, N + 1))
            plt.ylim(bottom=0)

        # Plot the total flux
        if 'total_flux' in plot:
            plt.subplot(rows, columns, total_flux_position)
            plt.plot(t[0:len(J_total)], J_total, 'r')
            plt.xlabel(f"Time (${Output_Parameters[2]}$)",
                       fontsize=x_text_size)
            plt.ylabel("Total Flux Out "
                       f"(${Output_Parameters[0]}/{Output_Parameters[2]}$)",
                       fontsize=y_text_size)

        plt.suptitle("Results graphs", fontsize=y_text_size * 1.4)
        if comparison is not None:
            fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
            axes[0].plot(t, Q1 - original_Q, color='crimson')
            axes[0].axvline(max(experimental_time[0]), color='gray', linestyle=':')
            axes[0].set(xlabel='Time (' + Output_Parameters[2] + ')',
                        ylabel='Released mass difference (' + Output_Parameters[0] + ')',
                        title='Reversible minus irreversible')
            profile = [fit for fit in comparison['profile'] if fit['success']]
            axes[1].plot([fit['k_off'] for fit in profile], [fit['delta_objective'] for fit in profile], 'o-')
            axes[1].set(xlabel='k_off (1/' + Output_Parameters[2] + ')', ylabel='Increase in objective',
                        title='Rate profile (not a confidence interval)')
        plt.show()


root = tk.Tk()
style = tk.ttk.Style()
root.title("Compartments")

width = (root.winfo_screenwidth() - root.winfo_reqwidth()) / 2
height = (root.winfo_screenheight() - root.winfo_reqheight()) / 4
# root.wm_geometry("+%d+%d" % (width/2, height))

arial = tk.font.Font(family='Times New Roman', size=12, weight=tk.font.BOLD)
info_font = tk.font.Font(family='Times New Roman', size=9, weight=tk.font.BOLD)

note = tk.ttk.Notebook(root)
note.pack(fill=tk.BOTH, expand=True)

tab01 = tk.ttk.Frame(note)
tab01.pack(fill=tk.BOTH, expand=True)

canvas = tk.Canvas(tab01)
vbar = tk.Scrollbar(tab01, orient=tk.VERTICAL, command=canvas.yview)
vbar.pack(side=tk.RIGHT, fill=tk.Y)
canvas.configure(yscrollcommand=vbar.set, scrollregion=canvas.bbox("all"))
canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
tab1 = tk.Frame(canvas)
canvas.create_window((0, 0), window=tab1, anchor=tk.NW)

tab2 = tk.ttk.Frame(note)
tab2.pack(fill=tk.BOTH, expand=True)
tab3 = tk.ttk.Frame(note)
tab3.pack(fill=tk.BOTH, expand=True)
note.add(tab01, text="Modeling")
note.add(tab2, text="Manual")
note.add(tab3, text="About")

######### TAB 1 Modeling ##########
"###-=-=-=-=-=-=-=-=-=- Choose what you want -=-=-=-=-=-=-=-=-=-=-###"

choose_label = tk.Label(tab1, text='Please, Choose what you want:', font=arial)
choose_label.grid(row=0, column=0, padx=10, pady=10, sticky=tk.W)
choose_root = tk.Label(tab1)
choose_root.grid(row=1, column=0, padx=10, sticky=tk.W)
enter_experimental_data = tk.BooleanVar()
enter_experimental_data.set(0)
enter_experimental_data_checkbox = tk.Checkbutton(choose_root, text="Enter experimental data",
                                                  variable=enter_experimental_data,
                                                  onvalue=1, offvalue=0)
enter_experimental_data_checkbox.pack(anchor=tk.W, padx=10)

use_distribution = tk.BooleanVar()
use_distribution.set(0)
use_distribution_checkbox = tk.Checkbutton(choose_root, text="Use distribution",
                                           variable=use_distribution,
                                           onvalue=1, offvalue=0)
use_distribution_checkbox.pack(anchor=tk.W, padx=10)

make_graphs = tk.BooleanVar()
make_graphs.set(0)
make_graphs_checkbox = tk.Checkbutton(choose_root, text="Make graphs",
                                      variable=make_graphs,
                                      onvalue=1, offvalue=0)
make_graphs_checkbox.pack(anchor=tk.W, padx=10)

"###-=-=-=-=-=-=- Choose the geometry -=-=-=-=-=-=-###"

geometry_label = tk.Label(tab1, text='Please, choose the geometry:', font=arial)
geometry_label.grid(row=2, column=1, padx=30, pady=10, sticky=tk.W)
geometry_root = tk.Label(tab1)
geometry_root.grid(row=3, column=1, padx=30, sticky=tk.W)
geometry_var = tk.IntVar()
geometry_var.set(0)
rbutton_slab = tk.Radiobutton(geometry_root, text='slab', variable=geometry_var, value=1,
                              command=lambda: [choose_geometry(1)])
rbutton_cylinder = tk.Radiobutton(geometry_root, text='cylinder', variable=geometry_var, value=2,
                                  command=lambda: [choose_geometry(2)])
rbutton_sphere = tk.Radiobutton(geometry_root, text='sphere', variable=geometry_var, value=3,
                                command=lambda: [choose_geometry(3)])
rbutton_slab.grid(row=0, column=0, padx=10, sticky=tk.W)
rbutton_cylinder.grid(row=0, column=1, padx=10, sticky=tk.W)
rbutton_sphere.grid(row=0, column=2, padx=10, sticky=tk.W)


def choose_geometry(val):
    geometry_var.set(val)


"###-=-=-=-=-=-=- Choose what to plot -=-=-=-=-=-=-###"

plot_label = tk.Label(tab1, text='Please, Choose what to plot:', font=arial)
plot_label.grid(row=2, column=0, padx=10, pady=10, sticky=tk.W)
plot_root = tk.Label(tab1)
plot_root.grid(row=3, column=0, padx=10, sticky=tk.W)
plot_q = tk.BooleanVar()
plot_q.set(0)
plot_q_checkbox = tk.Checkbutton(plot_root, text="total release",
                                 variable=plot_q,
                                 onvalue=1, offvalue=0)
plot_q_checkbox.grid(row=0, column=0, padx=5, sticky=tk.W)
plot_flux = tk.BooleanVar()
plot_flux.set(0)
plot_flux_checkbox = tk.Checkbutton(plot_root, text="flux",
                                    variable=plot_flux,
                                    onvalue=1, offvalue=0)
plot_flux_checkbox.grid(row=0, column=1, padx=5, sticky=tk.W)
plot_total_flux = tk.BooleanVar()
plot_total_flux.set(0)
plot_total_flux_checkbox = tk.Checkbutton(plot_root, text="total flux",
                                          variable=plot_total_flux,
                                          onvalue=1, offvalue=0)
plot_total_flux_checkbox.grid(row=1, column=0, padx=5, sticky=tk.W)
plot_concentration = tk.BooleanVar()
plot_concentration.set(0)
plot_concentration_checkbox = tk.Checkbutton(plot_root, text="concentration",
                                             variable=plot_concentration,
                                             onvalue=1, offvalue=0)
plot_concentration_checkbox.grid(row=1, column=1, padx=5, sticky=tk.W)

"###-=-=-=-=-=-=-=- Define Parameters and Constants -=-=-=-=-=-=-=-###"
input_parameters_label = tk.Label(tab1, text='Decide the units of your input parameters:', font=arial)
input_parameters_label.grid(row=4, column=0, columnspan=3, padx=10, pady=10, sticky=tk.W)
input_parameters_root = tk.Label(tab1)
input_parameters_root.grid(row=5, column=0, columnspan=3, padx=10, sticky=tk.W)

# Choose from pg, ng, ug, mg, g, kg

mass_label = tk.Label(input_parameters_root, text='Mass')
mass_label.grid(row=0, column=0, padx=10, sticky=tk.W)

input_mass_var = tk.IntVar()
input_mass_var.set(0)
intput_pg = tk.Radiobutton(input_parameters_root, text='pg', variable=input_mass_var, value=1,
                           command=lambda: [choose_input_mass(1)])
intput_pg.grid(row=1, column=0, padx=10, sticky=tk.W)
intput_ng = tk.Radiobutton(input_parameters_root, text='ng', variable=input_mass_var, value=2,
                           command=lambda: [choose_input_mass(2)])
intput_ng.grid(row=2, column=0, padx=10, sticky=tk.W)
intput_ug = tk.Radiobutton(input_parameters_root, text='ug', variable=input_mass_var, value=3,
                           command=lambda: [choose_input_mass(3)])
intput_ug.grid(row=3, column=0, padx=10, sticky=tk.W)
intput_mg = tk.Radiobutton(input_parameters_root, text='mg', variable=input_mass_var, value=4,
                           command=lambda: [choose_input_mass(4)])
intput_mg.grid(row=4, column=0, padx=10, sticky=tk.W)
intput_g = tk.Radiobutton(input_parameters_root, text='g', variable=input_mass_var, value=5,
                          command=lambda: [choose_input_mass(5)])
intput_g.grid(row=5, column=0, padx=10, sticky=tk.W)
intput_kg = tk.Radiobutton(input_parameters_root, text='kg', variable=input_mass_var, value=6,
                           command=lambda: [choose_input_mass(6)])
intput_kg.grid(row=6, column=0, padx=10, sticky=tk.W)


def choose_input_mass(val):
    input_mass_var.set(val)


#             pm, nm, um, mm, cm, m

length_label = tk.Label(input_parameters_root, text='Length')
length_label.grid(row=0, column=1, padx=10, sticky=tk.W)
input_length_var = tk.IntVar()
input_length_var.set(0)
intput_pm = tk.Radiobutton(input_parameters_root, text='pm', variable=input_length_var, value=1,
                           command=lambda: [choose_input_length(1)])
intput_pm.grid(row=1, column=1, padx=10, sticky=tk.W)
intput_nm = tk.Radiobutton(input_parameters_root, text='nm', variable=input_length_var, value=2,
                           command=lambda: [choose_input_length(2)])
intput_nm.grid(row=2, column=1, padx=10, sticky=tk.W)
intput_um = tk.Radiobutton(input_parameters_root, text='um', variable=input_length_var, value=3,
                           command=lambda: [choose_input_length(3)])
intput_um.grid(row=3, column=1, padx=10, sticky=tk.W)
intput_mm = tk.Radiobutton(input_parameters_root, text='mm', variable=input_length_var, value=4,
                           command=lambda: [choose_input_length(4)])
intput_mm.grid(row=4, column=1, padx=10, sticky=tk.W)
intput_cm = tk.Radiobutton(input_parameters_root, text='cm', variable=input_length_var, value=5,
                           command=lambda: [choose_input_length(5)])
intput_cm.grid(row=5, column=1, padx=10, sticky=tk.W)
intput_m = tk.Radiobutton(input_parameters_root, text='m', variable=input_length_var, value=6,
                          command=lambda: [choose_input_length(6)])
intput_m.grid(row=6, column=1, padx=10, sticky=tk.W)


def choose_input_length(val):
    input_length_var.set(val)


#             s, min, hour, day, year

time_label = tk.Label(input_parameters_root, text='Time')
time_label.grid(row=0, column=2, padx=10, sticky=tk.W)
input_time_var = tk.IntVar()
input_time_var.set(0)
intput_s = tk.Radiobutton(input_parameters_root, text='s', variable=input_time_var, value=1,
                          command=lambda: [choose_input_time(1)])
intput_s.grid(row=1, column=2, padx=10, sticky=tk.W)
intput_min = tk.Radiobutton(input_parameters_root, text='min', variable=input_time_var, value=2,
                            command=lambda: [choose_input_time(2)])
intput_min.grid(row=2, column=2, padx=10, sticky=tk.W)
intput_hour = tk.Radiobutton(input_parameters_root, text='hour', variable=input_time_var, value=3,
                             command=lambda: [choose_input_time(3)])
intput_hour.grid(row=3, column=2, padx=10, sticky=tk.W)
intput_day = tk.Radiobutton(input_parameters_root, text='day', variable=input_time_var, value=4,
                            command=lambda: [choose_input_time(4)])
intput_day.grid(row=4, column=2, padx=10, sticky=tk.W)
intput_year = tk.Radiobutton(input_parameters_root, text='year', variable=input_time_var, value=5,
                             command=lambda: [choose_input_time(5)])
intput_year.grid(row=5, column=2, padx=10, sticky=tk.W)


def choose_input_time(val):
    input_time_var.set(val)


### OUTPUT PARAMETERS ####
output_parameters_label = tk.Label(tab1, text='Decide the units to graph results with:', font=arial)
output_parameters_label.grid(row=4, column=1, columnspan=3, padx=30, pady=10, sticky=tk.W)
output_parameters_root = tk.Label(tab1)
output_parameters_root.grid(row=5, column=1, columnspan=3, padx=30, sticky=tk.W)

# Choose from pg, ng, ug, mg, g, kg

mass_label = tk.Label(output_parameters_root, text='Mass')
mass_label.grid(row=0, column=0, padx=10, sticky=tk.W)

output_mass_var = tk.IntVar()
output_mass_var.set(0)
intput_pg = tk.Radiobutton(output_parameters_root, text='pg', variable=output_mass_var, value=1,
                           command=lambda: [choose_output_mass(1)])
intput_pg.grid(row=1, column=0, padx=10, sticky=tk.W)
intput_ng = tk.Radiobutton(output_parameters_root, text='ng', variable=output_mass_var, value=2,
                           command=lambda: [choose_output_mass(2)])
intput_ng.grid(row=2, column=0, padx=10, sticky=tk.W)
intput_ug = tk.Radiobutton(output_parameters_root, text='ug', variable=output_mass_var, value=3,
                           command=lambda: [choose_output_mass(3)])
intput_ug.grid(row=3, column=0, padx=10, sticky=tk.W)
intput_mg = tk.Radiobutton(output_parameters_root, text='mg', variable=output_mass_var, value=4,
                           command=lambda: [choose_output_mass(4)])
intput_mg.grid(row=4, column=0, padx=10, sticky=tk.W)
intput_g = tk.Radiobutton(output_parameters_root, text='g', variable=output_mass_var, value=5,
                          command=lambda: [choose_output_mass(5)])
intput_g.grid(row=5, column=0, padx=10, sticky=tk.W)
intput_kg = tk.Radiobutton(output_parameters_root, text='kg', variable=output_mass_var, value=6,
                           command=lambda: [choose_output_mass(6)])
intput_kg.grid(row=6, column=0, padx=10, sticky=tk.W)


def choose_output_mass(val):
    output_mass_var.set(val)


#             pm, nm, um, mm, cm, m

length_label = tk.Label(output_parameters_root, text='Length')
length_label.grid(row=0, column=1, padx=10, sticky=tk.W)
output_length_var = tk.IntVar()
output_length_var.set(0)
intput_pm = tk.Radiobutton(output_parameters_root, text='pm', variable=output_length_var, value=1,
                           command=lambda: [choose_output_length(1)])
intput_pm.grid(row=1, column=1, padx=10, sticky=tk.W)
intput_nm = tk.Radiobutton(output_parameters_root, text='nm', variable=output_length_var, value=2,
                           command=lambda: [choose_output_length(2)])
intput_nm.grid(row=2, column=1, padx=10, sticky=tk.W)
intput_um = tk.Radiobutton(output_parameters_root, text='um', variable=output_length_var, value=3,
                           command=lambda: [choose_output_length(3)])
intput_um.grid(row=3, column=1, padx=10, sticky=tk.W)
intput_mm = tk.Radiobutton(output_parameters_root, text='mm', variable=output_length_var, value=4,
                           command=lambda: [choose_output_length(4)])
intput_mm.grid(row=4, column=1, padx=10, sticky=tk.W)
intput_cm = tk.Radiobutton(output_parameters_root, text='cm', variable=output_length_var, value=5,
                           command=lambda: [choose_output_length(5)])
intput_cm.grid(row=5, column=1, padx=10, sticky=tk.W)
intput_m = tk.Radiobutton(output_parameters_root, text='m', variable=output_length_var, value=6,
                          command=lambda: [choose_output_length(6)])
intput_m.grid(row=6, column=1, padx=10, sticky=tk.W)


def choose_output_length(val):
    output_length_var.set(val)


#             s, min, hour, day, year

time_label = tk.Label(output_parameters_root, text='Time')
time_label.grid(row=0, column=2, padx=10, sticky=tk.W)
output_time_var = tk.IntVar()
output_time_var.set(0)
intput_s = tk.Radiobutton(output_parameters_root, text='s', variable=output_time_var, value=1,
                          command=lambda: [choose_output_time(1)])
intput_s.grid(row=1, column=2, padx=10, sticky=tk.W)
intput_min = tk.Radiobutton(output_parameters_root, text='min', variable=output_time_var, value=2,
                            command=lambda: [choose_output_time(2)])
intput_min.grid(row=2, column=2, padx=10, sticky=tk.W)
intput_hour = tk.Radiobutton(output_parameters_root, text='hour', variable=output_time_var, value=3,
                             command=lambda: [choose_output_time(3)])
intput_hour.grid(row=3, column=2, padx=10, sticky=tk.W)
intput_day = tk.Radiobutton(output_parameters_root, text='day', variable=output_time_var, value=4,
                            command=lambda: [choose_output_time(4)])
intput_day.grid(row=4, column=2, padx=10, sticky=tk.W)
intput_year = tk.Radiobutton(output_parameters_root, text='year', variable=output_time_var, value=5,
                             command=lambda: [choose_output_time(5)])
intput_year.grid(row=5, column=2, padx=10, sticky=tk.W)


def choose_output_time(val):
    output_time_var.set(val)


######## Other Parameters #########
# N = 10  # Number of compartments
# count = 1000  # Number of particles / fibres
# mass = 120  # Total initial drug mass (M)
# mass_free, mass_bound = split_initial_mass(mass)
# v = 1.9e-8  # Erosion front velocity (L/T)
# D = 5e-9  # Diffusion coefficient (L^2/T)
# R0 = 0.1  # Initial radius/width (L)
# h = 1000  # Height of cylinder (L)
# slab_area = 1000  # Area if solving in a slab (L^2)
# kp = N * D / h  # Permeability coefficient with constant volume (L/T)
# t0 = 0  # Start time (T)
# tm = R0 ** 2 / D  # End time (T)
# ti = 10000  # How many time intervals
# tolerance = 0.01  # Determine when to stop kpn2 from growing
# SD = R0 / 100  # Standard deviation of distribution (L)
# bins = 10  # Number of bins in distribution

emply_label = tk.Label(tab1, text='')
emply_label.grid(row=6, column=0, sticky=tk.S)

N_label = tk.Label(tab1, text='Number of compartments:')
N_label.grid(row=7, column=0, padx=15, pady=3, sticky=tk.E)
entry_N = tk.Entry(tab1, width=15)
entry_N.grid(row=7, column=1, padx=15, pady=3, sticky=tk.W)
entry_N.insert(0, '10 (default)')

ti_label = tk.Label(tab1, text='Number of time intervals:')
ti_label.grid(row=8, column=0, padx=15, pady=3, sticky=tk.E)
entry_ti = tk.Entry(tab1, width=15)
entry_ti.grid(row=8, column=1, padx=15, pady=3, sticky=tk.W)
entry_ti.insert(0, '10000 (default)')

count_label = tk.Label(tab1, text='Number of particles / fibres:')
count_label.grid(row=9, column=0, padx=15, pady=3, sticky=tk.E)
entry_count = tk.Entry(tab1, width=15)
entry_count.grid(row=9, column=1, padx=15, pady=3, sticky=tk.W)
entry_count.insert(0, '1000 (default)')

mass_label = tk.Label(tab1, text='Total initial drug per particle / fibre [M]:')
mass_label.grid(row=10, column=0, padx=15, pady=3, sticky=tk.E)
entry_mass = tk.Entry(tab1, width=15)
entry_mass.grid(row=10, column=1, padx=15, pady=3, sticky=tk.W)
entry_mass.insert(0, '120 (default)')

mass_bound_label = tk.Label(tab1, text='Initially bound drug [% of total]:')
mass_bound_label.grid(row=11, column=0, padx=15, pady=3, sticky=tk.E)
entry_bound_percent = tk.Entry(tab1, width=15)
entry_bound_percent.grid(row=11, column=1, padx=15, pady=3, sticky=tk.W)
entry_bound_percent.insert(0, '{:.2f} (default)'.format(DEFAULT_BOUND_FRACTION * 100))

v_label = tk.Label(tab1, text='Erosion front velocity [L/T]:')
v_label.grid(row=12, column=0, padx=15, pady=3, sticky=tk.E)
entry_v = tk.Entry(tab1, width=15)
entry_v.grid(row=12, column=1, padx=15, pady=3, sticky=tk.W)
entry_v.insert(0, '1.9e-8 (default)')

D_label = tk.Label(tab1, text='Diffusion coefficient [L^2/T]:')
D_label.grid(row=13, column=0, padx=15, pady=3, sticky=tk.E)
entry_D = tk.Entry(tab1, width=15)
entry_D.grid(row=13, column=1, padx=15, pady=3, sticky=tk.W)
entry_D.insert(0, '5e-9 (default)')

R0_label = tk.Label(tab1, text='Initial radius/width [L]:')
R0_label.grid(row=14, column=0, padx=15, pady=3, sticky=tk.E)
entry_R0 = tk.Entry(tab1, width=15)
entry_R0.grid(row=14, column=1, padx=15, pady=3, sticky=tk.W)
entry_R0.insert(0, '0.1 (default)')

h_label = tk.Label(tab1, text='Height of cylinder [L]:')
h_label.grid(row=15, column=0, padx=15, pady=3, sticky=tk.E)
entry_h = tk.Entry(tab1, width=15)
entry_h.grid(row=15, column=1, padx=15, pady=3, sticky=tk.W)
entry_h.insert(0, '1000 (default)')

slab_area_label = tk.Label(tab1, text='Area of slab [L^2]:')
slab_area_label.grid(row=16, column=0, padx=15, pady=3, sticky=tk.E)
entry_slab_area = tk.Entry(tab1, width=15)
entry_slab_area.grid(row=16, column=1, padx=15, pady=3, sticky=tk.W)
entry_slab_area.insert(0, '1000 (default)')

t0_label = tk.Label(tab1, text='Start time [T]:')
t0_label.grid(row=17, column=0, padx=15, pady=3, sticky=tk.E)
entry_t0 = tk.Entry(tab1, width=15)
entry_t0.grid(row=17, column=1, padx=15, pady=3, sticky=tk.W)
entry_t0.insert(0, '0 (default)')

tm_label = tk.Label(tab1, text='End time [T]:')
tm_label.grid(row=18, column=0, padx=15, pady=3, sticky=tk.E)
entry_tm = tk.Entry(tab1, width=15)
entry_tm.grid(row=18, column=1, padx=15, pady=3, sticky=tk.W)
entry_tm.insert(0, '100 (default)')

tolerance_label = tk.Label(tab1, text='Tolerance:')
tolerance_label.grid(row=19, column=0, padx=15, pady=3, sticky=tk.E)
entry_tolerance = tk.Entry(tab1, width=15)
entry_tolerance.grid(row=19, column=1, padx=15, pady=3, sticky=tk.W)
entry_tolerance.insert(0, '0.01 (default)')

SD_label = tk.Label(tab1, text='Standard deviation [L]:')
SD_label.grid(row=20, column=0, padx=15, pady=3, sticky=tk.E)
entry_SD = tk.Entry(tab1, width=15)
entry_SD.grid(row=20, column=1, padx=15, pady=3, sticky=tk.W)
entry_SD.insert(0, '0 (default)')

bins_label = tk.Label(tab1, text='Number of bins in distribution:')
bins_label.grid(row=21, column=0, padx=15, pady=3, sticky=tk.E)
entry_bins = tk.Entry(tab1, width=15)
entry_bins.grid(row=21, column=1, padx=15, pady=3, sticky=tk.W)
entry_bins.insert(0, '10 (default)')

k_off_label = tk.Label(tab1, text='k_off / fit guess [1/input time unit]:')
k_off_label.grid(row=22, column=0, padx=15, pady=3, sticky=tk.E)
entry_k_off = tk.Entry(tab1, width=15)
entry_k_off.grid(row=22, column=1, padx=15, pady=3, sticky=tk.W)
entry_k_off.insert(0, '0 (irreversible)')

"###-=-=-=-=-=-=-=- Experimental data -=-=-=-=-=-=-=-###"


def read_experimental_data():
    file_name = tk.filedialog.askopenfilename()
    # import data as numpy arrays
    global imported_data_1
    if type(file_name) is str:
        try:
            imported_data_1 = np.array(pd.read_excel(file_name, header=None, engine='openpyxl')).T
        except Exception:
            tk.messagebox.showerror(title="invalid file format!", message="openpyxl does not support the old .xls "
                                                                          "file format, please use xlrd to read this "
                                                                          "file, or convert it to the more recent "
                                                                          ".xlsx file format.")


style.configure('Open.TButton', font=arial, borderless=1)
data_file_button = ttk.Button(tab1, text="Open experimental data file (.xlsx)",
                              command=lambda: [read_experimental_data()], style='Open.TButton')
data_file_button.grid(row=7, column=2, pady=3, columnspan=2)

columns_label = tk.Label(tab1, text='Please enter column numbers for your\nexperimental data (actual only, starting at '
                                    '1)', font=arial)
columns_label.grid(row=9, rowspan=2, column=2, padx=10, pady=3, sticky=tk.N, columnspan=2)

time_column_label = tk.Label(tab1, text='Time column number:')
time_column_label.grid(row=11, column=2, padx=10, pady=3, sticky=tk.W)
entry_time_column = tk.Entry(tab1, width=10)
entry_time_column.grid(row=11, column=3, padx=10, pady=3, sticky=tk.W)

release_column_label = tk.Label(tab1, text='Release column number:')
release_column_label.grid(row=12, column=2, padx=10, pady=3, sticky=tk.W)
entry_release_column = tk.Entry(tab1, width=10)
entry_release_column.grid(row=12, column=3, padx=10, pady=3, sticky=tk.W)

flux_column_label = tk.Label(tab1, text='Flux column number:')
flux_column_label.grid(row=13, column=2, padx=10, pady=3, sticky=tk.W)
entry_flux_column = tk.Entry(tab1, width=10)
entry_flux_column.grid(row=13, column=3, padx=10, pady=3, sticky=tk.W)

total_flux_column_label = tk.Label(tab1, text='Total flux column number:')
total_flux_column_label.grid(row=14, column=2, padx=10, pady=3, sticky=tk.W)
entry_total_flux_column = tk.Entry(tab1, width=10)
entry_total_flux_column.grid(row=14, column=3, padx=10, pady=3, sticky=tk.W)

x_column_label = tk.Label(tab1, text='Flux column number:')
x_column_label.grid(row=15, column=2, padx=10, pady=3, sticky=tk.W)
entry_x_column = tk.Entry(tab1, width=10)
entry_x_column.grid(row=15, column=3, padx=10, pady=3, sticky=tk.W)

concentration_column_label = tk.Label(tab1, text='Flux column number:')
concentration_column_label.grid(row=16, column=2, padx=10, pady=3, sticky=tk.W)
entry_concentration_column = tk.Entry(tab1, width=10)
entry_concentration_column.grid(row=16, column=3, padx=10, pady=3, sticky=tk.W)

tk.Label(tab1, text='Uncertainty column (optional):').grid(row=17, column=2, sticky=tk.W)
entry_sigma_column = tk.Entry(tab1, width=10)
entry_sigma_column.grid(row=17, column=3, sticky=tk.W)
fit_binding = tk.BooleanVar(value=True)
tk.Checkbutton(tab1, text='Fit k_off and compare with irreversible', variable=fit_binding).grid(
    row=18, column=2, columnspan=2, sticky=tk.W)
profile_binding = tk.BooleanVar(value=False)
tk.Checkbutton(tab1, text='Profile k_off (additional fits)', variable=profile_binding).grid(
    row=19, column=2, columnspan=2, sticky=tk.W)
release_percent = tk.BooleanVar(value=False)
tk.Checkbutton(tab1, text='Release data are percent of total loading', variable=release_percent).grid(
    row=20, column=2, columnspan=2, sticky=tk.W)

"###-=-=-=-=-=-=-=- Output results -=-=-=-=-=-=-=-###"

output_results_root = tk.Label(tab1, highlightthickness=1)
output_results_root.grid(row=0, column=2, pady=10, sticky=tk.N, columnspan=2, rowspan=5)

######### TAB 2 GUIDE ##########

info_label = tk.Label(tab2, text='Step-by-step Instructions', font=arial). \
    grid(row=0, column=0, padx=10, sticky=tk.N, pady=10)
info1_label = tk.Label(tab2, text='(1) Under "choose what you want" section, decide whether you have ' +
                                  'experimental data, or a known distribution and if you want to plot ' +
                                  'graphs by changing the truth value of the appropriate variable.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=1, column=0, padx=10, sticky=tk.W, pady=2)
info2_label = tk.Label(tab2, text='(2) Under the "choose geometry" section, enter the geometry of the ' +
                                  'problem, which results you want to plot and some style choices for the plots.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=2, column=0, padx=10, sticky=tk.W, pady=2)
info3_label = tk.Label(tab2, text='(3) Under the "define parameters" section, enter the units of your input ' +
                                  'parameters and the units that you want to be graphed (output), then ' +
                                  'enter all parameters.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=3, column=0, padx=10, sticky=tk.W, pady=2)
info4_label = tk.Label(tab2, text='(4) If you have experimental data. Under "Enter experimental data" ' +
                                  'section, import your data from an excel document (up to 5 files), it ' +
                                  'will be converted into a numpy array with transposed rows/columns. ' +
                                  'Then assign the data to either flux, total flux, concentration or ' +
                                  'release, (up to 5 of each) as appropriate.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=4, column=0, padx=10, sticky=tk.W, pady=2)

info5_label = tk.Label(tab2, text='Notes About Parameter Choices', font=arial). \
    grid(row=5, column=0, padx=10, sticky=tk.N, pady=10)
info6_label = tk.Label(tab2, text='- Total drug includes free and bound drug. The 13.88% bound default is the PLA/betamethasone assumption; use 0% for all-free loading.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=6, column=0, padx=10, sticky=tk.W, pady=2)
info7_label = tk.Label(tab2, text='- k_off uses inverse input time units. Zero disables binding exchange; k_on is derived from the initial bound fraction. Enable Fit k_off to estimate unbinding; disable it to hold the rate fixed.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=7, column=0, padx=10, sticky=tk.W, pady=2)
info8_label = tk.Label(tab2, text='- The larger the value chosen for N is, ti must chosen sufficiently large and ' +
                                  'tolerance sufficiently low.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=8, column=0, padx=10, sticky=tk.W, pady=2)
info9_label = tk.Label(tab2, text='- Make sure SD is appropriately small for the choice of R0, if SD is too large ' +
                                  'there will be particles with negative radius, the equality on line 287 ' +
                                  'will always hold and the solver will not run, and an error will be ' +
                                  'produced on line 395.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=9, column=0, padx=10, sticky=tk.W, pady=2)
nfo10_label = tk.Label(tab2, text='- When v is made too large, discontinuities in the flux can become bad ' +
                                  'v should not be more than 1 order of magnitude larger than D.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=10, column=0, padx=10, sticky=tk.W, pady=2)
nfo11_label = tk.Label(tab2, text='- Diffusion coefficients are much smaller in nanoparticles/fibres than in slabs.',
                       wraplength=root.winfo_reqwidth() * 5).grid(row=11, column=0, padx=10, sticky=tk.W, pady=2)

######### TAB 3 ABOUT ##########

about_label = tk.Label(tab3, text="This program based on the compartmental and size distribution models " +
                                  "and was developed by the Griffith University and " +
                                  "Tomsk Polytechnic University research team \n " +
                                  "(Anissimov Y.G., Spiridonova T.I., Marriott R. and Petlin D.G.)",
                       wraplength=root.winfo_reqwidth() * 2).pack(pady=10)
about1_label = tk.Label(tab3,
                        text='The contact e-mails:\ny.anissimov@griffith.edu.au\nrory.marriott@griffithuni.edu.au',
                        wraplength=root.winfo_reqwidth() * 2, anchor='w').pack(pady=10)

################################

def run_calculation():
    if not check():
        return
    try:
        define_params()
        regression()
        show_results()
    except (ValueError, RuntimeError) as exc:
        tk.messagebox.showerror('Calculation failed', str(exc))


style.configure('Calculate.TButton', background='#3CB371', font=arial, width=20)
b5 = ttk.Button(tab1, text='Calculate', command=run_calculation,
                style='Calculate.TButton')
b5.grid(row=21, column=2, sticky=tk.E)

emply_label = tk.Label(tab1, text='')
emply_label.grid(row=23, column=0)

root.mainloop()

# Changes Rory has made: 
#   Edited the wording of some of the parameter labels
#   Added a display of some important parameters
#   Changed the output text to only display after a calculation is performed
