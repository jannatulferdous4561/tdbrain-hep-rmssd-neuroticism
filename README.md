# Heartbeat-evoked potentials, vagal tone and neuroticism (TDBRAIN V3.2)

A secondary analysis of the TDBRAIN database (van Dijk et al., 2022).

**Question.** Does resting vagal tone (RMSSD) change the association between the heartbeat-evoked potential (HEP) and neuroticism in adults?

## Status

| Step | State |
|---|---|
| Analysis plan | [Preregistered on OSF](https://osf.io/9x5vj) on 30 December 2026 |
| Extraction and analysis code | Written, tested on synthetic data only |
| External review | No external human review |
| Results | None. No hypothesis test has been run |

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
