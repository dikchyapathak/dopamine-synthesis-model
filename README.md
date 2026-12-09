# Dopamine Synthesis Model V1

V1 follows dietary tyrosine through digestion, circulation, and LAT1-mediated brain delivery, then simulates neuronal dopamine synthesis, cofactor effects, vesicle priming and fusion, release, reuptake, DOPAC and HVA turnover, and D₂ feedback. The default run covers four scenario groups. Model parameters and scenario inputs are defined in [the script](model/full_model.py).

## Run V1

Use Python 3.12. From the repository root in PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe model/full_model.py --output-dir local-results/reproduction
.\.venv\Scripts\python.exe validation/v1_literature_checks.py
```

On macOS or Linux, use `python3.12 -m venv .venv` and replace the PowerShell Python path with `.venv/bin/python`.

For a representative run, add `--mode synapse` to the model command. This runs the complete V1 pathway and writes trajectories, parameters, a scenario summary, and a figure under `local-results/reproduction/synapse/`. See the [saved summary](results/tables/synapse/scenario_summary.csv) and [figure](results/Figures/synapse/fusion_and_metabolites.png). Saved outputs for the terminal, integrated, and cofactor scenarios are also included.

## Release feedback calibration

V1 uses a D₂ release-feedback gain of 0.010051624243435336 from a PyDREAM pilot. The pilot fits the untreated Zhang et al. (2009) Figure 4b frequency response using approximate plot readings, with both data and predictions scaled to their respective 20 Hz values. The 80 Hz prediction worsened, and the separate five-to-one AUC discrepancy remains. See the [summary](calibration/summary.json) and [predictions](calibration/predictions.csv).

Use a separate Python 3.12 environment for the tested calibration dependencies. From the repository root in PowerShell:

```powershell
py -3.12 -m venv .venv-calibration
.\.venv-calibration\Scripts\python.exe -m pip install -r calibration/requirements.txt
.\.venv-calibration\Scripts\python.exe calibration/zhang_untreated.py
```

The script writes new runs to `local-results/zhang-calibration/`. Sampling results vary between runs. The reference CSVs and figures under `results/` document the original gain of 0.5.

## Limitations

- **Several parameters are illustrative.** Digestion, uptake, transit, LAT1 competition, cofactor handling, and synaptic rates lack calibration across conditions. Treat changes across scenarios as model behavior. Absolute magnitudes and timing remain uncertain.
- **Meal digestion and brain delivery are simplified.** The gut pools represent amounts per kg lean mass. The model omits explicit endogenous intestinal tyrosine exchange and uses an effective brain delivery index. Comparisons with measured luminal concentrations or time to neuronal uptake require additional data and assumptions.
- **Vesicle fusion and D₂ feedback use effective rates.** V1 represents a primed vesicle pool and folds fusion into a release rate. Individual SNARE steps, pulse-by-pulse release dynamics, and detailed autoreceptor signaling are unresolved.
- **V1 overpredicts the relative dopamine response in a 20 Hz pulse comparison.** Before calibration, a separate pulse adapter produced a five-pulse response of about 475–498% of the one-pulse response. The published slice experiment reported 140 ± 6%. The simulated pulse transfer and five-second integration window are analysis assumptions. This discrepancy limits quantitative use of V1 for burst release. [Literature checks](reports/V1_LITERATURE_CHECKS.md)
- **Numerical checks cover a limited scope.** Pool bounds, material balances, and BDF–Radau agreement test the equations and integration. The basal PET comparison uses a coefficient derived from the same source. Independent predictive validation across physiological conditions remains open. [Literature checks](reports/V1_LITERATURE_CHECKS.md)

## Reference outputs

The saved CSVs and figures are under `results/`. The separate validation runner checks limiting cases and prints a JSON pulse comparison. The [historical validation output](results/validation/v1_literature_results.json) retains the checksum recorded when it was generated.

Original release model SHA-256: `a91840ce3972ab84a353a7916698e8582886cec3741cb962b41fb44b07cd0be3`.

## Reproduction check

For the original release, a fresh Python 3.12.10 environment on Windows installed the pinned requirements and passed the dependency check. All 19 regenerated CSVs and figures across the four scenario groups matched the saved reference files byte for byte. The literature checks also reproduced the archived results with the release copy's checksum.
