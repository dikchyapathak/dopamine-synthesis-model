"""Stress-check frozen V1 and probe the Zhang protocol without fitting."""
from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "model"))
import full_model as v1

FROZEN_SHA = "15b31d8cb90f2ee70c824596b1f93382c847a9adaac246ee6ff4dfe0c534bf57"
N = len(v1.BASE)
C = len(v1.COFACTOR_STATES)
VES = v1.STATES.index("Vesicular")
EXTRA = v1.STATES.index("Extracellular")
PRIMED = N+C


def require(predicate, label):
    if not predicate:
        raise RuntimeError(label)


def evoked_area(count, initial_pulse, method):
    synapse = v1.Synapse()
    cofactors = v1.Cofactors()
    initial = np.r_[v1.BASE, cofactors.initial(), synapse.initial(), 0]
    state = initial.copy()
    gain = v1.PARAMETERS["release_gain"][0]

    def rhs(seconds, y):
        terminal = np.maximum(y[:N], 0)
        flux = np.asarray(v1.FLUX(*terminal, *v1.KINETICS, 1, 1, 1, 1))
        c = cofactors.adjust_fluxes(y[N:N+C], flux)
        syn = synapse.adjust_fluxes(seconds / 3600, terminal, y[N+C:-1], flux)
        return np.r_[(v1.STOICH @ flux)/3600, np.asarray(c)/3600,
                     np.asarray(syn)/3600, y[EXTRA]-v1.E0]

    for n in range(count):
        onset = n / 20
        stop = (n+1) / 20 if n+1 < count else onset + 5
        ext = state[EXTRA]
        feedback = (1 + gain/2) / (1 + gain*ext/(v1.E0 + ext))
        amount = initial_pulse * state[PRIMED] / v1.PRIMED_REST * feedback
        require(0 <= amount <= min(state[PRIMED], state[VES]), "Pulse exceeds available vesicular dopamine")
        state[PRIMED] -= amount
        state[VES] -= amount
        state[EXTRA] += amount
        sol = solve_ivp(rhs, (onset, stop), state, method=method, rtol=1e-9, atol=1e-12)
        require(sol.success and np.isfinite(sol.y).all(), "Pulse integration failed")
        state = sol.y[:, -1]
        expected = initial[:N].sum() + v1.TH_REFERENCE*stop/3600
        require(abs(state[:N].sum()-expected) < 1e-8, "Pulse material balance failed")
    return float(state[-1])


def main():
    require(sha256((ROOT/"model/full_model.py").read_bytes()).hexdigest() == FROZEN_SHA, "V1 script hash changed")
    concentrations = np.array([0, 20, 55, 100, 200])
    basal = v1.influx_index(concentrations, 1)
    higher = v1.influx_index(concentrations, 2)
    require(basal[0] == 0 and np.all(np.diff(basal) > 0) and np.all(higher[1:] < basal[1:]),
            "LAT1 limiting behaviors failed")

    flux = np.asarray(v1.FLUX(*v1.BASE, *v1.KINETICS, 1, 1, 1, 1))
    v1.Synapse(fusion_fraction=0).adjust_fluxes(0, v1.BASE, v1.Synapse().initial(), flux)
    require(flux[v1.RELEASE] == 0, "Fusion-disabled limit still releases vesicles")
    fresh = v1.simulate_integrated(0, 1, "BDF", v1.Cofactors(), v1.Synapse())
    require(np.isfinite(fresh[0]).all(), "Resting trajectory contains nonfinite values")

    rows = []
    for amount in (0.01, 0.02, 0.04):
        ratios = []
        for method in ("BDF", "Radau"):
            one = evoked_area(1, amount, method)
            five = evoked_area(5, amount, method)
            require(one > 0 and five > 0, "Evoked AUC must be positive")
            ratios.append(100*five/one)
        require(abs(ratios[0]-ratios[1]) < 0.001, "Pulse AUC ratios disagree between solvers")
        rows.append({"initial_pulse_uM_equivalent": amount, "v1_percent": ratios[0],
                     "solver_difference_percentage_points": abs(ratios[0]-ratios[1])})

    print(json.dumps({"v1_sha256": FROZEN_SHA, "limiting_checks": "passed",
          "pet_basal_nmol_per_g_per_min": v1.BASE_PET, "zhang_control_reported_mean_percent": 140,
          "zhang_control_reported_sem_percent": 6, "pulse_sensitivity": rows}, indent=2))


if __name__ == "__main__":
    main()
