# Heartbeat-evoked potentials, vagal tone and neuroticism (TDBRAIN V3.2)

A secondary analysis of the TDBRAIN database (van Dijk et al., 2022).

**Question.** Does resting vagal tone (RMSSD) change the association between the heartbeat-evoked potential (HEP) and neuroticism in adults?

## Status

| Step | State |
|---|---|
| Analysis plan | [Preregistered on OSF](https://osf.io/9x5vj) on 30 December 2026 |
| Extraction and analysis code | Tested on synthetic data, then run on TDBRAIN (30 and 31 December 2026) |
| External review | No external human review |
| Results | Preregistered H1 and H2 run. DASS-42 sensitivity analysis not yet run |

## Results

Final sample: 623 of 733 eligible participants.

**H1 (confirmatory).** HEP x lnRMSSD on neuroticism: standardised beta = 0.016, p = .74, 90% CI [-0.064, 0.096]. The interval lies within the preregistered bounds of -0.10 to 0.10, so the registered conclusion is: no practically meaningful interaction.

**H2 (exploratory).** Three-way interaction with conscientiousness: beta = -0.050, p = .35, 95% CI [-0.154, 0.054].

Read these with the following limits:

- HEP split-half reliability was .67 (odd/even), but the first-half versus second-half estimate was only .33. The HEP may not be stable over the recording, and noise would shrink an interaction towards zero.
- A cardiac ICA component was removed in only 25 of 623 recordings, so cardiac field artefact is likely to remain.
- The 74 participants with usable ECG but not included had a higher mean heart rate (94 vs 70), lower lnRMSSD (2.39 vs 3.23) and higher neuroticism (43.3 vs 40.5). The result may not apply to people with fast heart rates.
- Small effects below the 0.10 bound are not ruled out.

Full output: `h1_results.txt` and `validation_summary.txt`.

## Contents

| File in `preregistration/` | Purpose |
|---|---|
| `analysis_plan.md` | Hypotheses, processing rules, statistical models and limitations |
| `power_simulation.py` | Power and equivalence simulation (no participant data) |
| `hep_extract.py` | ECG and EEG processing, HEP extraction and validation checks |
| `h1_analysis.py` | Confirmatory and exploratory models; to be run only after registration |

The DASS-42 sensitivity analysis described in the plan is not yet in the code.

## Running

Requires Python with `mne`, `numpy`, `scipy`, `pandas`, `openpyxl`, `scikit-learn` and `matplotlib`. Set `DATA_ROOT` in `hep_extract.py` to the local TDBRAIN folder, then run `hep_extract.py` followed by `h1_analysis.py`.

## Data

The data are not included. Access is requested from the Brainclinics Foundation (brainclinics.com/resources) under a Data Use Agreement. No participant data, identifiers or participant-level figures are stored in this repository.

## Assistance

The plan and code were drafted with AI assistance (Claude, Anthropic).

## Reference

van Dijk, H., van Wingen, G., Denys, D., Olbrich, S., van Ruth, R., and Arns, M. (2022). The two decades brainclinics research archive for insights in neurophysiology (TDBRAIN) database. Scientific Data, 9, 333. https://doi.org/10.1038/s41597-022-01409-z
