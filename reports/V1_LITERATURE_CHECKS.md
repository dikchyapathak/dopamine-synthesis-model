# V1 literature checks

The five papers were checked against the frozen V1 equations and output definitions. The [script](../model/full_model.py) is the release copy. The archived JSON records the historical script checksum. The release runner checks the checksum of the bundled script. The [separate runner](../validation/v1_literature_checks.py) and [archived results](../results/validation/v1_literature_results.json) leave its equations and reference CSVs untouched.

| Paper | Check against V1 | Interpretation |
| --- | --- | --- |
| [Adibi and Mercer (1973)](https://doi.org/10.1172/JCI107335), Tables I–II | Jejunal free tyrosine increased from 0.27 to 1.69 mM in the albumin meal experiment. The V1 gut pool is an amount per kg lean mass derived from an illustrative meal. | The direction and compartments are supported. Direct concentration error is undefined without a matching meal, sampling location and effective luminal volume. |
| [Nixon and Mawer (1970)](https://doi.org/10.1079/BJN19700025), Tables 4–6 | Intestinal profiles are expressed relative to the PEG marker. The paper also reports net secretion of tyrosine in some meal conditions. | V1 simulates dietary input and an effective loss. The measured profiles cannot independently establish digestion, uptake and transit coefficients. Endogenous exchange is a structural limitation under some conditions. |
| [Wiesel et al. (1991)](https://pubmed.ncbi.nlm.nih.gov/1941137/), control PET measurements | V1 uses the reported mean coefficient 0.052 mL/g/min. Applying it to V1's 55 µM plasma anchor gives 2.86 nmol/g/min. The reported control mean influx is 2.97 nmol/g/min. | Useful scale check. This is not independent validation because V1 uses the measured coefficient. The V1 limiting checks also confirm zero influx at zero tyrosine and reduced influx under greater competitor load. The strength of the competition and time to neuronal uptake remain uncalibrated. |
| [Banerjee et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8859508/), Figs. 1–5 | The mouse striatal experiments support a priming requirement. With V1's effective fusion capacity set to zero, the computed vesicular release flux is zero. | The biological result supports including a primed pool. The zero-fusion check is an equation check, not a numerical estimate of a knockout effect. Priming and unpriming rates remain illustrative. |
| [Zhang et al. (2009)](https://doi.org/10.1124/mol.109.056317), Fig. 4b and Results | Untreated dorsolateral slices showed a five-pulse normalized dopamine signal of 140 ± 6% near 20 Hz (n=19). A separate pulse adapter using the frozen V1 terminal, primed pool, cofactors and feedback gives 475–498% across a fourfold range of illustrative initial pulse sizes. | The discrepancy persists with the fusion-ready pool. The 5-second post-last-pulse model AUC window and instantaneous pulse transfer are analysis assumptions. This is a screening comparison, not a fit to measured traces. |

## How the pulse comparison was run

The runner starts the terminal at the V1 resting state with fasting precursor supply. Each stimulus transfers dopamine from the primed subset of vesicles into the extracellular space. The amount scales with the current primed pool and the existing D₂ multiplier. Five stimuli are spaced 50 ms apart. Between pulses the same V1 rate expressions run. The runner integrates extracellular dopamine above its fasting baseline over the stimulus and a five-second recovery, then normalizes the five-pulse area to the one-pulse area. It checks that transferred dopamine stays within vesicle bounds and that material balance holds. BDF and Radau agreed within 0.000014 percentage points across the three pulse sizes tested.

The model comparison identifies where V1 is weak. The existing priming and release law does not give the amount of suppression or clearance needed to match these measurements under the diagnostic assumptions. Full trace data with stimulus metadata are needed to separate changing release per pulse, reuptake, and the measurement window. The papers do not identify a unique mechanism to add. V1 should be described as a reproducible mechanistic model with literature-supported structure and a documented release mismatch.

Run from the model folder with:

```powershell
.\.venv\Scripts\python.exe validation/v1_literature_checks.py
```
