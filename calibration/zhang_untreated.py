"""Calibrate V1 release feedback to the relative shape of Zhang Fig. 4b."""

import argparse
import csv
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import uniform

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))
from v1_literature_checks import C, EXTRA, N, PRIMED, VES, evoked_area, v1

FREQUENCIES = np.array([5, 10, 20, 80])
PLOTTED = np.array([0.68, 0.71, 0.81, 0.71])
REFERENCE = 2
TARGET = PLOTTED / PLOTTED[REFERENCE]
FIT_ROWS = np.array([0, 1, 3])
# Working residual scale in normalized units, not experimental SEM.
SIGMA = 0.10
INITIAL_PULSE = 0.02
GAIN_INDEX = tuple(v1.PARAMETERS).index("release_gain")
ORIGINAL_GAIN = 0.5
DEFAULT_GAIN = v1.KINETICS[GAIN_INDEX]
LOG_BOUNDS = (-2.0, 1.0)


def area(frequency, gain):
    cofactors, synapse = v1.Cofactors(), v1.Synapse()
    state = np.r_[v1.BASE, cofactors.initial(), synapse.initial(), 0]
    kinetics = v1.KINETICS.copy()
    kinetics[GAIN_INDEX] = gain

    def rhs(seconds, y):
        terminal = np.maximum(y[:N], 0)
        flux = np.asarray(v1.FLUX(*terminal, *kinetics, 1, 1, 1, 1))
        cofactor_rhs = cofactors.adjust_fluxes(y[N:N+C], flux)
        synapse_rhs = synapse.adjust_fluxes(seconds / 3600, terminal, y[N+C:-1], flux)
        return np.r_[np.r_[v1.STOICH @ flux, cofactor_rhs, synapse_rhs] / 3600,
                     y[EXTRA] - v1.E0]

    for pulse in range(5):
        onset = pulse / frequency
        stop = (pulse + 1) / frequency if pulse < 4 else onset + 5
        extra = state[EXTRA]
        feedback = (1 + gain/2) / (1 + gain*extra/(v1.E0 + extra))
        amount = INITIAL_PULSE * state[PRIMED] / v1.PRIMED_REST * feedback
        if not 0 <= amount <= min(state[PRIMED], state[VES]):
            raise RuntimeError("Pulse exceeds available vesicular dopamine")
        state[PRIMED] -= amount
        state[VES] -= amount
        state[EXTRA] += amount
        result = solve_ivp(rhs, (onset, stop), state, rtol=1e-7, atol=1e-10)
        if not result.success or not np.isfinite(result.y).all():
            raise RuntimeError("Pulse integration failed")
        state = result.y[:, -1]
    return float(state[-1])


def predict(gain):
    areas = np.array([area(frequency, gain) for frequency in FREQUENCIES])
    return areas / areas[REFERENCE]


def log_likelihood(theta):
    try:
        predicted = predict(10 ** np.asarray(theta).item())
    except RuntimeError:
        return -np.inf
    residuals = (predicted[FIT_ROWS] - TARGET[FIT_ROWS]) / SIGMA
    return float(-0.5 * residuals @ residuals)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--iterations", type=int, default=500)
    parser.add_argument("--output", type=Path, default=ROOT / "local-results" / "zhang-calibration")
    args = parser.parse_args()
    if args.iterations < 20:
        parser.error("--iterations must be at least 20")

    from pydream.convergence import Gelman_Rubin
    from pydream.core import run_dream
    from pydream.parameters import SampledParam

    reference = evoked_area(5, INITIAL_PULSE, "BDF")
    np.testing.assert_allclose(area(20, DEFAULT_GAIN), reference, rtol=1e-5)
    args.output.mkdir(parents=True, exist_ok=True)
    low, high = LOG_BOUNDS
    prior = SampledParam(uniform, loc=low, scale=high - low)
    # PyDREAM writes its restart files into the current directory.
    previous = Path.cwd()
    try:
        os.chdir(args.output)
        chains, logps = run_dream(
            [prior], log_likelihood, nchains=3, niterations=args.iterations,
            nCR=1, DEpairs=1, multitry=False, model_name="zhang_untreated",
            verbose=False, adapt_crossover=False,
        )
    finally:
        os.chdir(previous)

    logps = np.asarray(logps)
    np.savez_compressed(args.output / "chains.npz", log10_gain=chains, log_probability=logps)
    burn = args.iterations // 2
    retained = np.asarray(chains)[:, burn:, :]
    retained_logps = logps[:, burn:].reshape(-1)
    if not np.isfinite(retained_logps).any():
        raise RuntimeError("Every retained likelihood evaluation failed")
    gains = 10 ** retained.reshape(-1)
    best_gain = float(gains[np.nanargmax(retained_logps)])
    baseline = predict(ORIGINAL_GAIN)
    fitted = predict(best_gain)
    with (args.output / "predictions.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["frequency_hz", "figure_y_approx", "target_relative_to_20hz",
                         "v1_relative_to_20hz", "fit_relative_to_20hz"])
        writer.writerows(zip(FREQUENCIES, PLOTTED, TARGET, baseline, fitted))

    rhat = float(Gelman_Rubin(list(retained))[0])
    summary = {
        "target_source": "Zhang et al. (2009), Figure 4b, untreated black squares",
        "residual_scale_assumed": SIGMA,
        "log10_uniform_prior_bounds": LOG_BOUNDS,
        "iterations_per_chain": args.iterations,
        "burn_in": burn,
        "gelman_rubin": rhat if np.isfinite(rhat) else None,
        "v1_release_gain": ORIGINAL_GAIN,
        "best_sampled_release_gain": best_gain,
        "gain_quantiles_025_50_975": np.quantile(gains, [0.025, 0.5, 0.975]).tolist(),
        "v1_rmse": float(np.sqrt(np.mean((baseline[FIT_ROWS] - TARGET[FIT_ROWS]) ** 2))),
        "fit_rmse": float(np.sqrt(np.mean((fitted[FIT_ROWS] - TARGET[FIT_ROWS]) ** 2))),
    }
    report = json.dumps(summary, indent=2)
    (args.output / "summary.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
