"""Simulate the dietary tyrosine pathway through neuronal dopamine and D₂ feedback."""
import argparse
from dataclasses import dataclass
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pysb import Expression, Model, Monomer, Observable, Parameter, Rule
from scipy.integrate import solve_ivp
from sympy import lambdify

# Amounts per common reference volume (µM equivalents); hours.
REST = (126.0, 0.36, 2.65, 81.0, 0.81 / 400)
T0, L0, C0, V0, E0 = REST
STATES = ("Tyrosine", "LDOPA", "Cytosolic", "Vesicular", "Extracellular",
          "IntracellularTurnover", "ExtracellularTurnover", "Clearance")
PARAMETERS = {
    "th_rest": (27.33, "uM/h", "derived", "10*C0 + 400*E0 + 0.02; rounded paper anchors"),
    "th_km": (46, "uM", "published model", "Best et al. Fig. 2"),
    "th_ki": (160, "uM", "published model", "Best et al. TH substrate inhibition fit"),
    "aadc_km": (110, "uM", "measured assay", "Recombinant human WT, pH 7.4, Bi et al. doi:10.1016/j.bbrc.2023.08.049"),
    "vmat_km": (2.65, "uM", "assumed", "Illustrative half saturation at resting cytosolic pool"),
    "release_rest": (1, "1/h", "published assumption", "Best et al. tonic fractional release"),
    "dat_km": (0.2, "uM", "published model", "Best et al. Fig. 8, rat striatal context"),
    "mao_rate": (10, "1/h", "published assumption", "Best et al. intracellular turnover"),
    "comt_km": (3, "uM", "published model", "Best et al. effective extracellular catabolism"),
    "clear_rate": (400, "1/h", "published fit", "Best et al. effective extracellular removal"),
    "extra_rest": (0.02, "uM/h", "published model output", "Best et al. resting extracellular catabolism"),
    "d2_hill": (4, "unitless", "published model assumption", "Best et al. TH feedback steepness"),
    "d2_floor": (0.5, "unitless", "published model assumption", "Best et al. high-dopamine TH feedback floor"),
    "d2_ceiling": (5, "unitless", "published model assumption", "Best et al. low-dopamine TH feedback ceiling"),
    "release_gain": (0.010051624243435336, "unitless", "pilot fit",
                     "Best PyDREAM sample for the untreated Zhang et al. (2009) Fig. 4b frequency response"),
}


def build_model():
    model = Model("dopamine_terminal", _export=False)
    species = {}
    concentrations = {}
    for name in STATES:
        monomer = Monomer(name, _export=False)
        obs = Observable("obs_" + name, monomer(), _export=False)
        model.add_component(monomer)
        model.add_component(obs)
        species[name] = monomer()
        concentrations[name] = obs
    params = {}
    for name, (value, *_provenance) in PARAMETERS.items():
        parameter = Parameter(name, value, _export=False)
        model.add_component(parameter)
        params[name] = parameter
    for name, value in (("drive", 1), ("th_feedback", 1), ("release_feedback", 1), ("tyr_supply", 1)):
        parameter = Parameter(name, value, _export=False)
        model.add_component(parameter)
        params[name] = parameter
    p = params
    tyr, ldopa, cyt, ves, ext = (concentrations[name] for name in STATES[:5])

    def saturation(x, km):
        return x / (km + x)

    def th_substrate(x):
        return x / (p["th_km"] + x + x*x / p["th_ki"])

    # Normalize the published low/high limits to a multiplier of one at E0.
    occupancy = (ext/E0)**p["d2_hill"]
    offset = (p["d2_ceiling"] - 1) / (1 - p["d2_floor"])
    th_factor = p["d2_floor"] + (p["d2_ceiling"] - p["d2_floor"]) / (1 + offset*occupancy)
    # The release branch isolates additional inhibition above basal D2 tone.
    release_factor = 1 / (1 + p["release_feedback"]*p["release_gain"]*ext/(E0+ext))
    release_factor *= 1 + p["release_feedback"]*p["release_gain"]/2
    release_rest_flux = p["release_rest"]*V0
    dat_rest_flux = release_rest_flux - p["extra_rest"] - p["clear_rate"]*E0
    rates = [
        ("Supply", None, "Tyrosine", p["tyr_supply"]*p["th_rest"]),
        ("TH", "Tyrosine", "LDOPA", p["th_rest"]*th_substrate(tyr)/th_substrate(T0)
         * (1 + p["th_feedback"]*(th_factor - 1))),
        ("AADC", "LDOPA", "Cytosolic", p["th_rest"]*saturation(ldopa, p["aadc_km"])/saturation(L0, p["aadc_km"])),
        ("VMAT2", "Cytosolic", "Vesicular", release_rest_flux*saturation(cyt, p["vmat_km"])/saturation(C0, p["vmat_km"])),
        ("Release", "Vesicular", "Extracellular", p["drive"]*p["release_rest"]*ves*release_factor),
        ("DAT", "Extracellular", "Cytosolic", dat_rest_flux*saturation(ext, p["dat_km"])/saturation(E0, p["dat_km"])),
        ("MAO_path", "Cytosolic", "IntracellularTurnover", p["mao_rate"]*cyt),
        ("COMT_path", "Extracellular", "ExtracellularTurnover", p["extra_rest"]*saturation(ext, p["comt_km"])/saturation(E0, p["comt_km"])),
        ("Other_clearance", "Extracellular", "Clearance", p["clear_rate"]*ext),
    ]
    stoich = np.zeros((len(STATES), len(rates)))
    expressions = []
    for j, (name, source, dest, rate) in enumerate(rates):
        expression = Expression("rate_" + name, rate, _export=False)
        model.add_component(expression)
        model.add_component(Rule(name, species.get(source) >> species[dest], expression,
                                 total_rate=True, _export=False))
        expressions.append(expression.expr)
        if source is not None:
            stoich[STATES.index(source), j] -= 1
        stoich[STATES.index(dest), j] += 1
    return model, stoich, lambdify([*concentrations.values(), *p.values()], expressions, "numpy")


MODEL, STOICH, FLUX = build_model()
BASE = np.array([*REST, 0, 0, 0])


def simulate_terminal(schedule, feedback=(1, 1), method="BDF", supply=1):
    """Integrate constant-drive segments, restarting at stimulus boundaries."""
    state = BASE.copy()
    t = 0
    frames = []
    constants = [entry[0] for entry in PARAMETERS.values()]
    for duration, drive, points in schedule:
        inputs = [*constants, drive, *feedback, supply]

        def rhs(_, y):
            return STOICH @ FLUX(*np.maximum(y, 0), *inputs)

        grid = np.linspace(t, t + duration, points)
        sol = solve_ivp(rhs, (t, t + duration), state, t_eval=grid,
                        method=method, rtol=1e-8, atol=1e-11)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:, -1]
        frame = pd.DataFrame(sol.y.T, columns=STATES)
        frame.insert(0, "time_h", sol.t)
        frames.append(frame if not frames else frame.iloc[1:])
        t += duration
    result = pd.concat(frames, ignore_index=True)
    balance = result[list(STATES)].sum(axis=1) - BASE.sum() - PARAMETERS["th_rest"][0]*supply*result.time_h
    if result[list(STATES)].min().min() < -1e-8 or abs(balance).max() > 1e-6:
        raise RuntimeError("Positivity or bookkeeping check failed")
    return result, float(abs(balance).max())



def plot_pool_dynamics(figure_dir, runs):
    """Plot complementary views of the existing simulation trajectories."""
    sustained = runs["sustained_both"]
    low_supply = runs["low_tyrosine_supply"]
    pulse = runs["pulse_both"]

    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True, layout="constrained")
    for ax, pool, label in zip(axes.flat, STATES[:4],
                              ("Tyrosine", "L-DOPA", "Cytosolic dopamine", "Vesicular dopamine")):
        ax.plot(sustained.time_h, sustained[pool], color="#236784")
        ax.axvspan(1, 5, color="#E5B65A", alpha=0.25)
        ax.set(title=label, ylabel="µM equivalent")
    for ax in axes[-1]:
        ax.set(xlabel="Time (h)")
    fig.suptitle("Intracellular response to sustained release drive\nShaded interval: 3× drive, both D₂ feedback terms active")
    fig.savefig(figure_dir / "sustained_intracellular_pools.png", dpi=600)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    seconds = 3600 * pulse.time_h
    axes[0].plot(seconds, pulse.Vesicular - pulse.Vesicular.iloc[0], color="#236784")
    axes[0].set(title="Vesicular dopamine", ylabel="Change from baseline (µM equivalent)")
    axes[1].plot(seconds, 1000 * pulse.Extracellular, color="#A44255")
    axes[1].set(title="Extracellular dopamine", ylabel="nM equivalent")
    for ax in axes:
        ax.axvspan(1, 3, color="#E5B65A", alpha=0.25)
        ax.set(xlabel="Time (s)")
    fig.suptitle("Vesicle depletion and extracellular recovery\nShaded interval: 10× drive, both D₂ feedback terms active")
    fig.savefig(figure_dir / "pulse_release_recovery.png", dpi=600)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for ax, pool, label, scale in [(axes[0], "Tyrosine", "Tyrosine", 1),
                                  (axes[1], "Extracellular", "Extracellular dopamine", 1000)]:
        ax.axhline(low_supply[pool].iloc[0] * scale, color="#555555", linestyle="--", label="Tonic baseline")
        ax.plot(low_supply.time_h, low_supply[pool] * scale, color="#236784", label="50% supply")
        ax.set(title=label, xlabel="Time (h)", ylabel="nM equivalent" if scale == 1000 else "µM equivalent")
        ax.legend()
    fig.suptitle("Response to reduced tyrosine input to the terminal")
    fig.savefig(figure_dir / "low_tyrosine_supply.png", dpi=600)
    plt.close(fig)


def run_terminal(out):
    data_dir, figure_dir = out / "data", out / "figures"
    data_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)
    # Piecewise constant effective release drive, not individual action potentials.
    pulse = [(1/3600, 1, 101), (2/3600, 10, 201), (3/3600, 1, 301)]
    sustained = [(1, 1, 101), (4, 3, 401), (1, 1, 101)]
    scenarios = {
        "tonic": ([(2, 1, 201)], (1, 1), 1),
        "pulse_both": (pulse, (1, 1), 1),
        "pulse_th_only": (pulse, (1, 0), 1),
        "pulse_off": (pulse, (0, 0), 1),
        "sustained_both": (sustained, (1, 1), 1),
        "sustained_th_only": (sustained, (1, 0), 1),
        "sustained_off": (sustained, (0, 0), 1),
        "low_tyrosine_supply": ([(6, 1, 601)], (1, 1), 0.5),
    }
    frames = []
    summaries = []
    for name, (schedule, feedback, supply) in scenarios.items():
        frame, balance = simulate_terminal(schedule, feedback, supply=supply)
        other, _ = simulate_terminal(schedule, feedback, method="Radau", supply=supply)
        error = np.max(np.abs(frame[list(STATES)].to_numpy() - other[list(STATES)].to_numpy()))
        if error > 1e-5:
            raise RuntimeError(f"Solver cross-check failed for {name}: {error}")
        if name == "tonic" and np.max(np.abs(frame[list(STATES[:5])].to_numpy() - BASE[:5])) > 1e-8:
            raise RuntimeError("Baseline is not stationary")
        summaries.append(dict(scenario=name, peak_E_nM=1000*float(frame.Extracellular.max()),
                              final_E_nM=1000*float(frame.Extracellular.iloc[-1]),
                              max_balance_error_uM=balance, max_solver_error_uM=float(error)))
        frames.append(frame.assign(scenario=name))
    pd.concat(frames).to_csv(data_dir / "trajectories.csv", index=False)
    pd.DataFrame(summaries).to_csv(data_dir / "scenario_summary.csv", index=False)
    pd.DataFrame([(key, *entry) for key, entry in PARAMETERS.items()],
                 columns=["name", "value", "unit", "status", "provenance"]).to_csv(data_dir / "parameters.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for ax, group, time_scale, unit in [(axes[0], "pulse", 3600, "s"), (axes[1], "sustained", 1, "h")]:
        for frame in frames:
            name = frame.scenario.iat[0]
            if name.startswith(group):
                ax.plot(frame.time_h*time_scale, frame.Extracellular*1000,
                        label=name.removeprefix(group+"_").replace("_", " "))
        ax.set(xlabel=f"Time ({unit})", ylabel="Extracellular dopamine (nM equivalent)", title=group.capitalize())
        ax.legend(title="D₂ feedback")
    fig.savefig(figure_dir / "feedback.png", dpi=600)
    plt.close(fig)
    plot_pool_dynamics(figure_dir, {frame.scenario.iat[0]: frame for frame in frames})
    print(json.dumps(summaries, indent=2))

# Diet, systemic circulation, and brain delivery.
ROOT = Path(__file__).resolve().parents[1]
PARAMS = {
    "fasting_plasma": (55.0, "µmol/L", "measured group mean", "Tessari et al. Table 2"),
    "fasting_appearance": (33.0, "µmol/kg lean mass/h", "derived", "Tessari et al. Table 3: 0.55 × 60"),
    "fed_appearance": (55.2, "µmol/kg lean mass/h", "derived", "Tessari et al. Table 3: 0.92 × 60"),
    "plasma_volume": (0.6, "L/kg lean mass", "illustrative", "Effective pool volume sets response time, not blood volume"),
    "digestion_rate": (1.0, "1/h", "illustrative", "First-order protein-to-luminal tyrosine"),
    "absorption_rate": (1.5, "1/h", "illustrative", "Effective luminal uptake"),
    "transit_rate": (0.4, "1/h", "illustrative", "Unabsorbed luminal tyrosine loss"),
    "portal_rate": (4.0, "1/h", "illustrative", "Effective portal turnover"),
    "hepatic_pass": (0.8, "fraction", "illustrative", "Net fraction of incremental portal flux entering plasma"),
    "meal_duration_scale": (2.0, "h", "illustrative", "Scales the fed–fasting appearance difference to a scenario bolus"),
    "lat1_tyr_km": (64.0, "µmol/L", "published model input", "Best et al. 2009, tyrosine transport section; effective affinity"),
    "basal_competition": (1.0, "unitless", "illustrative", "Aggregate sum of competitor concentration/affinity"),
    "pet_coefficient": (0.052, "mL/g/min", "human PET estimate", "Wiesel et al. 1991, uptake coefficient"),
    "brain_response_rate": (2.0, "1/h", "illustrative", "Brain extracellular delivery index equilibration and uptake"),
}
P = {name: row[0] for name, row in PARAMS.items()}
CLEARANCE = P["fasting_appearance"] / P["fasting_plasma"]
MEAL = (P["fed_appearance"] - P["fasting_appearance"]) * P["meal_duration_scale"]
KINETICS = [row[0] for row in PARAMETERS.values()]
BASE_PET = P["pet_coefficient"] * P["fasting_plasma"]
UPSTREAM = ["protein_tyr", "lumen_tyr", "portal_tyr", "plasma_tyr",
            "unabsorbed_tyr", "hepatic_retention", "systemic_disposal", "brain_tyr_index"]
SCENARIOS = {"fasting": (0, 1), "meal": (MEAL, 1), "meal_high_competition": (MEAL, 2)}


def lat1_fraction(plasma, competition_multiplier):
    substrate = plasma / P["lat1_tyr_km"]
    return substrate / (1 + substrate + P["basal_competition"] * competition_multiplier)


def influx_index(plasma, competitor):
    return lat1_fraction(plasma, competitor) / lat1_fraction(P["fasting_plasma"], 1)


def simulate_integrated(meal, competitor, method, cofactors=None, synapse=None):
    initial = np.r_[meal, 0, 0, P["fasting_plasma"] * P["plasma_volume"], 0, 0, 0, 1, BASE, 0]
    if cofactors is not None:
        initial = np.r_[initial, cofactors.initial()]
    if synapse is not None:
        initial = np.r_[initial, synapse.initial()]
    upstream_count = len(UPSTREAM)
    terminal_stop = upstream_count + len(STATES)

    def rhs(time_h, state):
        protein, lumen, portal, plasma_amount, _, _, _, brain = np.maximum(state[:upstream_count], 0)
        plasma = plasma_amount / P["plasma_volume"]
        digestion = P["digestion_rate"] * protein
        uptake = P["absorption_rate"] * lumen
        transit = P["transit_rate"] * lumen
        outflow = P["portal_rate"] * portal
        delivered = P["hepatic_pass"] * outflow
        disposal = CLEARANCE * plasma
        upstream_rates = [-digestion, digestion-uptake-transit, uptake-outflow,
                          P["fasting_appearance"]+delivered-disposal, transit,
                          outflow-delivered, disposal,
                          P["brain_response_rate"]*(influx_index(plasma, competitor)-brain)]
        terminal = np.maximum(state[upstream_count:terminal_stop], 0)
        terminal_fluxes = np.asarray(FLUX(*terminal, *KINETICS, 1, 1, 1, brain))
        extra = ()
        extension_start = terminal_stop + 1
        if cofactors is not None:
            extra = cofactors.adjust_fluxes(state[extension_start:], terminal_fluxes)
            extension_start += len(extra)
        synapse_rates = ()
        if synapse is not None:
            synapse_rates = synapse.adjust_fluxes(time_h, terminal, state[extension_start:], terminal_fluxes)
        return np.r_[upstream_rates, STOICH @ terminal_fluxes, terminal_fluxes[0], extra, synapse_rates]

    time = np.linspace(0, 10, 501)
    sol = solve_ivp(rhs, (time[0], time[-1]), initial, t_eval=time, method=method,
                    rtol=1e-8, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    upstream_error = abs(sol.y[:7].sum(axis=0) - initial[:7].sum() - P["fasting_appearance"]*time).max()
    terminal_error = abs(sol.y[upstream_count:terminal_stop].sum(axis=0) - BASE.sum() - sol.y[terminal_stop]).max()
    if sol.y[:terminal_stop+1].min() < -1e-8 or max(upstream_error, terminal_error) > 1e-6:
        raise RuntimeError("Nonnegativity or material balance check failed")
    return sol.y, time, upstream_error, terminal_error


def run_integrated(out):
    data_dir, figure_dir = out / "data", out / "figures"
    data_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)
    frames, summaries = [], []
    for name, (meal, competitor) in SCENARIOS.items():
        states, times, systemic_error, terminal_error = simulate_integrated(meal, competitor, "BDF")
        other, *_ = simulate_integrated(meal, competitor, "Radau")
        solver_error = abs(other-states).max()
        if solver_error > 1e-5:
            raise RuntimeError(f"Solver disagreement: {name} {solver_error}")
        if name == "fasting" and abs(states[7:13]-np.r_[1, BASE[:5]][:, None]).max() > 1e-7:
            raise RuntimeError("Fasting coupled state drifted")
        frame = pd.DataFrame(states.T, columns=[*UPSTREAM, *STATES, "terminal_supply_integral"])
        frame["time_h"] = times
        frame["scenario"] = name
        frame["plasma_uM"] = frame.plasma_tyr / P["plasma_volume"]
        frame["bbb_influx_index"] = influx_index(frame.plasma_uM, competitor)
        frame["conditional_influx_nmol_g_min"] = frame.bbb_influx_index * BASE_PET
        frame["extracellular_da_nM_equiv"] = 1000 * frame.Extracellular
        frames.append(frame)
        summaries.append({"scenario": name, "peak_plasma_uM": frame.plasma_uM.max(),
                          "peak_bbb_influx_index": frame.bbb_influx_index.max(),
                          "peak_neuronal_tyr_uM_equiv": frame.Tyrosine.max(),
                          "peak_extracellular_da_nM_equiv": frame.extracellular_da_nM_equiv.max(),
                          "final_extracellular_da_nM_equiv": frame.extracellular_da_nM_equiv.iat[-1],
                          "systemic_balance_error": systemic_error, "terminal_balance_error": terminal_error,
                          "max_solver_difference": solver_error})
    traces = pd.concat(frames, ignore_index=True)
    meal_rows = traces[traces.scenario == "meal"]
    high_rows = traces[traces.scenario == "meal_high_competition"]
    if not (np.allclose(meal_rows.plasma_uM, high_rows.plasma_uM, atol=1e-6) and
            np.all(meal_rows.bbb_influx_index.to_numpy() > high_rows.bbb_influx_index.to_numpy())):
        raise RuntimeError("Matched-meal LAT1 competition check failed")
    traces.to_csv(data_dir / "trajectories.csv", index=False)
    pd.DataFrame(summaries).to_csv(data_dir / "scenario_summary.csv", index=False)
    pd.DataFrame([(name, *row) for name, row in PARAMS.items()],
                 columns=["parameter", "value", "unit", "status", "provenance"]).to_csv(data_dir / "parameters.csv", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained", sharex=True)
    for axis, column, label in zip(axes.flat,
            ("plasma_uM", "bbb_influx_index", "Tyrosine", "extracellular_da_nM_equiv"),
            ("Plasma tyrosine (µM)", "BBB influx relative to fasting",
             "Neuronal tyrosine (µM equivalent)", "Extracellular dopamine (nM equivalent)")):
        for frame in frames:
            axis.plot(frame.time_h, frame[column], label=frame.scenario.iat[0].replace("_", " "))
        axis.set(ylabel=label)
    for axis in axes[-1]:
        axis.set(xlabel="Time (h)")
    axes[0, 0].legend()
    fig.suptitle("Dietary tyrosine delivery and neuronal dopamine: illustrative scenarios")
    fig.savefig(figure_dir / "integrated_pathway.png", dpi=600)
    plt.close(fig)
    print(pd.DataFrame(summaries).to_string(index=False))

# Cofactor dynamics and perturbation scenarios.
TH_REFERENCE = PARAMETERS["th_rest"][0]
COFACTOR_STATES = ["BH4", "oxidized_pterin", "oxygen", "oxygen_net_supply", "TH_integral"]
TH, AADC = 1, 2

# All concentration and kinetic anchors below are scenario assumptions.
BH4_REST, OXIDIZED_REST, OXYGEN_REST = 10.0, 2.0, 30.0
BH4_HALF, OXYGEN_HALF = 10.0, 30.0
OXYGEN_EXCHANGE = 4.0
RECYCLE = TH_REFERENCE / OXIDIZED_REST


def relative_saturation(value, reference, half):
    return (value / (half + value)) / (reference / (half + reference))


@dataclass(frozen=True)
class Cofactors:
    """Fractions of reference activity or supply, held fixed within a scenario."""
    recycle_fraction: float = 1
    oxygen_supply_fraction: float = 1
    active_iron_fraction: float = 1
    plp_active_fraction: float = 1

    def initial(self):
        return [BH4_REST, OXIDIZED_REST, OXYGEN_REST, 0, 0]

    def adjust_fluxes(self, states, fluxes):
        bh4, oxidized, oxygen = np.maximum(states[:3], 0)
        fluxes[TH] *= (self.active_iron_fraction
                       * relative_saturation(bh4, BH4_REST, BH4_HALF)
                       * relative_saturation(oxygen, OXYGEN_REST, OXYGEN_HALF))
        fluxes[AADC] *= self.plp_active_fraction
        th = fluxes[TH]
        recycling = self.recycle_fraction * RECYCLE * oxidized
        # Basal external delivery offsets TH oxygen demand at the reference state.
        oxygen_supply = (self.oxygen_supply_fraction * TH_REFERENCE
                         + OXYGEN_EXCHANGE * (self.oxygen_supply_fraction * OXYGEN_REST - oxygen))
        return [recycling - th, th - recycling, oxygen_supply - th, oxygen_supply, th]


def run_cofactors(out):
    data, figures = out / "data", out / "figures"
    data.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    normal = Cofactors()
    scenarios = {
        "fasting_reference": (0, normal),
        "meal_reference": (MEAL, normal),
        "meal_half_recycling": (MEAL, Cofactors(recycle_fraction=0.5)),
        "meal_half_oxygen_supply": (MEAL, Cofactors(oxygen_supply_fraction=0.5)),
        "meal_half_active_iron": (MEAL, Cofactors(active_iron_fraction=0.5)),
        "meal_half_plp_active": (MEAL, Cofactors(plp_active_fraction=0.5)),
    }
    columns = [*UPSTREAM, *STATES, "terminal_supply_integral", *COFACTOR_STATES]
    frames, summaries = [], []
    for name, (meal, cofactors) in scenarios.items():
        states, times, upstream_error, terminal_error = simulate_integrated(meal, 1, "BDF", cofactors)
        other, *_ = simulate_integrated(meal, 1, "Radau", cofactors)
        difference = abs(other-states).max()
        frame = pd.DataFrame(states.T, columns=columns).assign(time_h=times, scenario=name)
        pterin_error = abs(frame.BH4 + frame.oxidized_pterin - BH4_REST - OXIDIZED_REST).max()
        oxygen_error = abs(frame.oxygen - OXYGEN_REST - frame.oxygen_net_supply + frame.TH_integral).max()
        if (difference > 1e-5 or max(pterin_error, oxygen_error) > 1e-6
                or frame[COFACTOR_STATES[:3]].min().min() < -1e-8):
            raise RuntimeError(f"Cofactor verification failed: {name}")
        if name == "fasting_reference":
            steady = list(STATES[:5]) + COFACTOR_STATES[:3]
            if abs(frame[steady] - frame[steady].iloc[0]).max().max() > 1e-7:
                raise RuntimeError("Fasting cofactor reference drifted")
        summaries.append({"scenario": name, "final_BH4_uM_equiv": frame.BH4.iat[-1],
                          "final_oxygen_uM_equiv": frame.oxygen.iat[-1],
                          "final_LDOPA_uM_equiv": frame.LDOPA.iat[-1],
                          "final_extracellular_da_nM_equiv": 1000*frame.Extracellular.iat[-1],
                          "total_TH_uM_equiv": frame.TH_integral.iat[-1],
                          "pterin_balance_error": pterin_error, "oxygen_balance_error": oxygen_error,
                          "systemic_balance_error": upstream_error, "terminal_balance_error": terminal_error,
                          "max_solver_difference": difference})
        frames.append(frame)

    pd.concat(frames, ignore_index=True).to_csv(data / "trajectories.csv", index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(data / "scenario_summary.csv", index=False)
    pd.DataFrame([
        ("BH4_rest", BH4_REST, "µM equivalent", "assumed"),
        ("oxidized_pterin_rest", OXIDIZED_REST, "µM equivalent", "assumed"),
        ("oxygen_rest", OXYGEN_REST, "µM equivalent", "assumed"),
        ("BH4_half", BH4_HALF, "µM equivalent", "assumed"),
        ("oxygen_half", OXYGEN_HALF, "µM equivalent", "assumed"),
        ("oxygen_exchange", OXYGEN_EXCHANGE, "1/h", "assumed"),
        ("recycle_rate", RECYCLE, "1/h", "derived from reference TH flux and oxidized pool"),
    ], columns=["parameter", "value", "unit", "status"]).to_csv(data / "parameters.csv", index=False)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, layout="constrained")
    for axis, column, title, scale in zip(axes.flat, ("BH4", "oxygen", "LDOPA", "Extracellular"),
            ("BH₄", "Oxygen", "L-DOPA", "Extracellular dopamine"), (1, 1, 1, 1000)):
        for frame in frames[1:]:
            axis.plot(frame.time_h, frame[column]*scale, label=frame.scenario.iat[0].replace("meal_", "").replace("_", " "))
        axis.set(title=title, ylabel="nM equivalent" if scale == 1000 else "µM equivalent")
    axes[0, 1].legend(fontsize=8)
    for axis in axes[-1]:
        axis.set(xlabel="Time (h)")
    fig.suptitle("Cofactor availability in illustrative meal scenarios")
    fig.savefig(figures / "cofactor_scenarios.png", dpi=600)
    plt.close(fig)
    print(summary.to_string(index=False))


# Effective vesicle priming, SNARE fusion, and dopamine metabolite pathways.
SYNAPSE_STATES = ["primed_da", "DOPAC", "methoxytyramine", "HVA", "HVA_clearance"]
RELEASE, INTRACELLULAR_TURNOVER, EXTRACELLULAR_TURNOVER = 4, 6, 7
PRIMING, UNPRIMING = 12.0, 48.0  # Illustrative 1/h
DOPAC_TO_HVA, MT_TO_HVA = 2.0, 2.0  # Illustrative effective 1/h
HVA_CLEARANCE = 3.45  # Best et al. 2009 model, 1/h
BASE_RELEASE = PARAMETERS["release_rest"][0] * V0
PRIMED_REST = (PRIMING * V0 - BASE_RELEASE) / (PRIMING + UNPRIMING)
FUSION_RATE = BASE_RELEASE / PRIMED_REST
MAO_REST = PARAMETERS["mao_rate"][0] * C0
COMT_REST = PARAMETERS["extra_rest"][0]


@dataclass(frozen=True)
class Synapse:
    stimulus: bool = False
    fusion_fraction: float = 1.0

    def initial(self):
        return [PRIMED_REST, MAO_REST / DOPAC_TO_HVA, COMT_REST / MT_TO_HVA,
                (MAO_REST + COMT_REST) / HVA_CLEARANCE, 0.0]

    def adjust_fluxes(self, time_h, terminal, states, fluxes):
        vesicular = terminal[STATES.index("Vesicular")]
        primed, dopac, methoxytyramine, hva = np.maximum(states[:4], 0)
        activity = 1.0
        if self.stimulus and 1.0 < time_h < 2.0:
            activity += 2.0 * np.sin(np.pi * (time_h - 1.0))**2
        # Retain the Phase 1 D2 factor, replacing only the pool available for release.
        if vesicular > 0:
            d2_factor = fluxes[RELEASE] / (PARAMETERS["release_rest"][0] * vesicular)
        else:
            d2_factor = 1.0
        release = FUSION_RATE * min(primed, vesicular) * d2_factor * activity * self.fusion_fraction
        fluxes[RELEASE] = release
        priming = PRIMING * max(vesicular - primed, 0)
        dopac_conversion = DOPAC_TO_HVA * dopac
        mt_conversion = MT_TO_HVA * methoxytyramine
        hva_loss = HVA_CLEARANCE * hva
        return [priming - UNPRIMING * primed - release,
                fluxes[INTRACELLULAR_TURNOVER] - dopac_conversion,
                fluxes[EXTRACELLULAR_TURNOVER] - mt_conversion,
                dopac_conversion + mt_conversion - hva_loss, hva_loss]


def run_synapse(out):
    data, figures = out / "data", out / "figures"
    data.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    conditions = {
        "fasting_reference": (0, Synapse()),
        "meal_reference": (MEAL, Synapse()),
        "meal_stimulus": (MEAL, Synapse(stimulus=True)),
        "meal_stimulus_half_fusion": (MEAL, Synapse(stimulus=True, fusion_fraction=0.5)),
    }
    columns = [*UPSTREAM, *STATES, "terminal_supply_integral", *COFACTOR_STATES, *SYNAPSE_STATES]
    frames, summaries = [], []
    products = ["DOPAC", "methoxytyramine", "HVA", "HVA_clearance"]
    for name, (meal, synapse) in conditions.items():
        states, times, host_error, terminal_error = simulate_integrated(meal, 1, "BDF", Cofactors(), synapse)
        other, *_ = simulate_integrated(meal, 1, "Radau", Cofactors(), synapse)
        frame = pd.DataFrame(states.T, columns=columns).assign(time_h=times, scenario=name)
        product_error = abs(frame[products].sum(axis=1) - frame[products].iloc[0].sum()
                            - frame.IntracellularTurnover - frame.ExtracellularTurnover).max()
        pterin_error = abs(frame.BH4 + frame.oxidized_pterin - BH4_REST - OXIDIZED_REST).max()
        oxygen_error = abs(frame.oxygen - OXYGEN_REST - frame.oxygen_net_supply + frame.TH_integral).max()
        difference = abs(states - other).max()
        if (max(product_error, pterin_error, oxygen_error) > 1e-6 or difference > 1e-5
                or frame[SYNAPSE_STATES + COFACTOR_STATES[:3]].min().min() < -1e-8
                or (frame.primed_da - frame.Vesicular).max() > 1e-8):
            raise RuntimeError(f"Synapse balance, bounds, or solver check failed: {name}")
        if name == "fasting_reference":
            steady = [*STATES[:5], *SYNAPSE_STATES[:4], *COFACTOR_STATES[:3]]
            if abs(frame[steady] - frame[steady].iloc[0]).max().max() > 1e-7:
                raise RuntimeError("Fasting synapse state drifted")
        frames.append(frame)
        summaries.append(dict(scenario=name, peak_extracellular_da_nM_equiv=1000*frame.Extracellular.max(),
                              minimum_primed_da_uM_equiv=frame.primed_da.min(),
                              final_DOPAC_uM_equiv=frame.DOPAC.iat[-1], final_HVA_uM_equiv=frame.HVA.iat[-1],
                              metabolite_balance_error=product_error, pterin_balance_error=pterin_error,
                              oxygen_balance_error=oxygen_error, systemic_balance_error=host_error,
                              terminal_balance_error=terminal_error, solver_difference=difference))
    pd.concat(frames, ignore_index=True).to_csv(data / "trajectories.csv", index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(data / "scenario_summary.csv", index=False)
    pd.DataFrame([
        ("priming", PRIMING, "1/h", "illustrative"),
        ("unpriming", UNPRIMING, "1/h", "illustrative"),
        ("fusion_rate", FUSION_RATE, "1/h", "derived from reference release and primed pool"),
        ("DOPAC_to_HVA", DOPAC_TO_HVA, "1/h", "illustrative effective conversion"),
        ("3MT_to_HVA", MT_TO_HVA, "1/h", "illustrative effective conversion"),
        ("HVA_clearance", HVA_CLEARANCE, "1/h", "Best et al. (2009) model, doi:10.1186/1742-4682-6-21"),
    ], columns=["parameter", "value", "unit", "status"]).to_csv(data / "parameters.csv", index=False)
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True, layout="constrained")
    for axis, column, label, scale in zip(axes.flat,
            ("primed_da", "Extracellular", "DOPAC", "HVA"),
            ("Fusion-ready vesicular dopamine", "Extracellular dopamine", "DOPAC", "HVA"), (1, 1000, 1, 1)):
        for frame in frames[1:]:
            axis.plot(frame.time_h, scale * frame[column], label=frame.scenario.iat[0].replace("_", " "))
        axis.axvspan(1, 2, alpha=0.17, color="#dfac50")
        axis.set(title=label, ylabel="nM equivalent" if scale == 1000 else "µM equivalent")
    axes[0, 0].legend(fontsize=8)
    for axis in axes[-1]:
        axis.set(xlabel="Time (h)")
    fig.suptitle("Fusion-ready dopamine and metabolite pools")
    fig.savefig(figures / "fusion_and_metabolites.png", dpi=600)
    plt.close(fig)
    print(summary.to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/full_model")
    parser.add_argument("--mode", choices=("all", "terminal", "integrated", "cofactors", "synapse"),
                        default="all", help="Choose a scenario group. Default: all four groups.")
    args = parser.parse_args()
    for name, runner in (("terminal", run_terminal), ("integrated", run_integrated),
                         ("cofactors", run_cofactors), ("synapse", run_synapse)):
        if args.mode in ("all", name):
            print(f"Running {name} scenarios")
            runner(args.output_dir / name)


if __name__ == "__main__":
    main()
