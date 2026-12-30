# Analysis plan: heartbeat-evoked potentials, vagal tone and neuroticism (TDBRAIN V3.2)

**Status: version prepared for OSF preregistration. No hypothesis test had been run when it was written.**

## 1. What had been seen before writing this plan

| Seen | Not done |
|---|---|
| Sample counts from the participant sheet | Any association between HEP, RMSSD and questionnaire scores |
| Channel lists for 1,285 eyes-closed recordings | Any HEP extraction |
| ECG signal quality and RMSSD in 20 random recordings (seed 1) | NEO-FFI scale scores related to any other variable |

On 2026-12-28, correlations between NEO-FFI items (869 first-session participants with all 60 items) were inspected to check reverse coding. No item was related to EEG or ECG.

The ECG rules in section 4 were chosen after this 20-recording signal check.

The extraction and analysis code (`hep_extract.py`, `h1_analysis.py`) was written on 2026-12-29 and tested on synthetic data only. An earlier draft used the phase-statistics method (`ctps`) to select cardiac components. In synthetic data with a known heartbeat-locked signal it removed over 90% of that signal, so it was replaced by the correlation method, which kept most of it while reducing the simulated cardiac field artefact.

No external human researcher has reviewed this plan. AI systems commented on an earlier draft, and then on the plan with the code. Changes made after these comments were tested on synthetic data only.

## 2. Question and hypotheses

**H1 (confirmatory).** In adults from a heterogeneous clinical dataset, the association between HEP amplitude and neuroticism is more negative at higher resting RMSSD.

The predicted direction rests on weak, preliminary evidence.

**H2 (exploratory).** The HEP x RMSSD association with neuroticism differs by level of Conscientiousness.

## 3. Sample

- Age 18 or older, complete NEO-FFI, first session only.
- Upper bound before signal exclusions: 742 (393 also have DASS-42).
- 21 of the 742 are marked HEALTHY and 411 have UNKNOWN formal status. The sample is not described as a community or subclinical sample.
- One session per participant keeps observations independent; the first is used by rule.
- A participant flow reports numbers removed and reasons: eligibility, ECG quality, EEG quality, minimum epochs, complete model variables, final sample.

## 4. ECG processing (eyes-closed rest, about 2 minutes, 500 Hz)

1. **Polarity.** The `Erbs` channel is inverted in every recording, with no per-recording switching. The number of recordings in which the R peaks are detected on a negative deflection after inversion is reported.
2. **R peaks.** Band-pass 5 to 25 Hz (Butterworth, order 3, zero phase); peak height at least half the median 2-second maximum; minimum distance 0.4 s. Detection is run on the signal and on its negative; the negative is used only if the median height of its peaks is more than 1.5 times that of the positive peaks. This affects where R peaks are placed, not the stored ECG, which keeps the uniform inversion.
3. **Recording quality.** Exclude a recording if the median correlation between each QRS complex (100 ms each side) and the median complex is below 0.90.
4. **Interval artefacts.** Flag an RR interval if it is below 300 ms, above 2,000 ms, or differs by more than 30% from the median of the 11 intervals centred on it (all intervals enter the median; the window is shortened at the start and end of the recording).
5. Exclude a recording if more than 5% of intervals are flagged or fewer than 60 valid intervals remain.
6. **RMSSD.** A successive difference is used only if both intervals are valid and consecutive in the original sequence. Intervals on either side of a flagged interval are never joined. The result is natural-log transformed.

## 5. EEG and HEP processing

- **Reference:** linked mastoids, as recorded.
- **Filter:** 0.1 to 30 Hz (MNE default zero-phase FIR). ICA is fitted on a copy high-passed at 1 Hz.
- **ICA:** remove ocular components (MNE `find_bads_eog`) and cardiac components (MNE `find_bads_ecg`, method `correlation`: absolute Pearson correlation between the component and `Erbs` above 0.5, both band-passed 8 to 16 Hz by the MNE default). Default threshold for ocular components; at most 2 cardiac components (highest scores). ICA algorithm FastICA on the 26 EEG channels, default number of components, random seed 1, at most 1,000 iterations. A recording whose processing fails with an error is excluded and counted in the participant flow. The ocular reference signals are the bipolar derivations `VPVA` minus `VNVB` and `HPHL` minus `HNHR`.
- **Epochs:** -200 to 600 ms around the R peak, no baseline correction. Reject epochs exceeding 150 microvolts peak to peak at the analysis channels.
- **HEP measure:** signed mean amplitude, 400 to 500 ms, averaged over Fz, FCz, Cz, F4 and FC4.
- **Overlap rule:** keep a beat only if the following RR interval is at least 700 ms. This criterion is intended to reduce potential contamination from the subsequent cardiac cycle, including the next P wave. It does not guarantee complete elimination of such overlap.
- **Minimum data:** at least 50 retained epochs per participant.
- **Reliability:** retained epochs of each participant are split into odd and even by temporal order, dropping the last epoch when the count is odd so that both halves have equal length; the ROI mean at 400 to 500 ms is computed for each half; the Pearson correlation across participants is Spearman-Brown corrected. A 95% CI comes from 5,000 bootstrap resamples of participants. The .60 rule applies to the point estimate. Reliability is computed in the same final analytic sample as H1. It describes consistency of differences between participants, not the absolute accuracy of one participant's HEP. Neighbouring beats share slow noise, so the odd/even estimate may be too high; the Spearman-Brown corrected correlation between the first and second half of the retained epochs is also reported, descriptively. It does not change the .60 rule.
- **ECG_R_amplitude:** median over retained beats of the `Erbs` value at the R-peak sample, after inversion and the same 0.1 to 30 Hz filter as the EEG, no baseline correction, in microvolts.

## 6. Statistical models

Ordinary least squares with HC3 robust standard errors. Continuous variables are standardised.

    H1: Neuroticism ~ HEP * lnRMSSD + age + sex + ECG_R_amplitude
    H2: Neuroticism ~ HEP * lnRMSSD * Conscientiousness + age + sex + ECG_R_amplitude

**Scaling.** Neuroticism, HEP, lnRMSSD, Conscientiousness, age and ECG amplitudes are z-scored in the final analytic sample. Sex is a dummy variable. Interaction terms are products of z-scores, and the 0.10 bound refers to this scale.

**Smallest effect size of interest (0.10).** The bound is a judgement made before the analysis, not a value derived from earlier HEP studies.

- Meaning: per standard deviation of lnRMSSD, the HEP slope changes by 0.10. People one SD below and one SD above the mean lnRMSSD therefore differ in slope by 0.20, which is a typical correlation size in individual-differences research (Gignac and Szodorai, 2016: 0.10, 0.20 and 0.30 as small, typical and large). That benchmark concerns correlations, not interactions.
- Moderation effects are usually smaller than this: Aguinis et al. (2005) found a median f squared of 0.002 for categorical moderators. A conclusion of equivalence does not exclude effects of that size.
- The bound applies to the observed coefficient. Measurement error shrinks it: in the simulation a true value of 0.10 is observed as about 0.06 to 0.07.

**Scores.** NEO-FFI Neuroticism: items 1, 6, 11, 16, 21, 26, 31, 36, 41, 46, 51, 56, with 1, 16, 31 and 46 reverse-scored. Conscientiousness: items 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, with 15, 30, 45 and 55 reverse-scored. Responses are coded 1 to 5 and reverse-scored items are not yet reversed in TDBRAIN (all of them correlated negatively with the direct items of their scale, and all direct items positively), so they are recoded as 6 minus the response. Scale membership and reverse keying match the item numbers published by Saucier (1998) for both scales (checked 2026-12-29); the publisher's manual has not been consulted. It is assumed that the questionnaire version used in TDBRAIN keeps the standard item order, which the item correlations are consistent with.

**Missing data.** Complete cases only; all 60 NEO-FFI items are required.

**Diagnostics.** Residual plots, variance inflation factors and Cook's distance. H1 is also refitted without observations with Cook's distance above 4/N, as a sensitivity analysis.

**Multiple testing.** There is one confirmatory test (H1). All other results are exploratory, reported as estimates with confidence intervals, and cannot change the H1 conclusion.

The test of H1 is the HEP x lnRMSSD coefficient (beta).

| Result | Conclusion |
|---|---|
| beta < 0 and p < .05 | Supports H1 |
| beta > 0 and p < .05 | Opposite to H1 |
| 90% CI entirely within -0.10 to +0.10 | No practically meaningful interaction |
| Otherwise | Inconclusive |

If a result is significant and its 90% CI is also inside the bounds, both facts are reported and the effect is described as smaller than the smallest effect of interest.

If split-half reliability of the HEP is below .60, the H1 result is reported as inconclusive whatever the p value.

## 7. HEP measurement validation

These checks assess measurement validity and artefact sensitivity. They do not replace or modify the primary H1 test. Checks 1 to 3 use no questionnaire data and are run before H1.

1. **ICA effect.** Compare grand-average HEP waveforms and 400 to 500 ms topographies before and after ICA component removal. Report the distribution across participants of the change in ROI amplitude and of the number of components removed, so that opposite changes are not hidden by averaging. Before and after are computed on the same retained beats.
2. **Surrogate R peaks.** In each recording, shift the whole R-peak series, with its beat-retention flags, circularly by a random offset of at least 10 s. Redraw offsets for which the median distance from surrogate to nearest true R peak (measured circularly) is below 100 ms. Discard events whose epoch crosses the recording boundary and apply the same amplitude rejection. In replicate k, average each participant's surrogate epochs, then average across participants. Use 1,000 replicates (seed 1), the same participant set in every replicate, and the same epoch rejection criteria as the observed analysis. Report where the observed group-mean ROI amplitude at 400 to 500 ms falls in this distribution, with a two-sided Monte Carlo p value: (1 + number of replicates at least as far from the surrogate mean as the observed value) divided by (1 + number of replicates). Participants are weighted equally. A participant with no accepted surrogate epoch in a replicate is left out of that replicate only. This is a diagnostic of time-locking; it cannot separate neural activity from cardiac field artefact.
3. **ECG and HEP waveform-shape similarity (descriptive only; not a measure of artefact).** Pearson correlation between each participant's mean HEP (ROI average) and mean ECG waveform: over -200 to 600 ms (primary descriptive measure) and over 400 to 500 ms (secondary). Report median and interquartile range. Scalp EEG and the `Erbs` ECG are not the same spatial signal, so neither low nor high similarity proves or excludes cardiac contamination. No participant is excluded on it.
4. **ECG window covariate.** Repeat the H1 model adding ECG_window_amplitude: the signed mean `Erbs` amplitude at 400 to 500 ms (same inversion and filter, averaged over retained beats, in microvolts). It is added to ECG_R_amplitude, not substituted for it. Report the correlation between the two and their variance inflation factors.
5. **Interpretation rule.** If adding this covariate changes the conclusion category in the table in section 6, H1 is reported as sensitive to cardiac artefact. The covariate may also carry real cardiac physiology, so it is not treated as a definitive artefact correction.

## 8. Sensitivity analyses (do not change the primary conclusion)

1. Window 350 to 450 ms, beats with following RR of at least 650 ms.
2. Windows 200 to 300 ms and 350 to 500 ms.
3. Baseline-corrected epochs.
4. Average reference.
5. Excluding participants marked HEALTHY.
6. DASS-42 subsample, adding depression and anxiety scores as covariates. This analysis is not yet in `h1_analysis.py`; the depression and anxiety items will follow the published DASS-42 key, and the code will be added before this analysis is run.
7. HEP computed without removing any ICA component, on the same beats.
8. After registration (exploratory): relation of retained epoch count and proportion to heart rate, lnRMSSD, HEP amplitude and neuroticism. It cannot change the exclusion rules. The percentage of beats with following RR below 700 ms is also reported.

## 9. Power (simulation, `power_simulation.py`)

No participant data are used. 5,000 samples per scenario, HC3 inference. Assumed reliability: lnRMSSD .80, neuroticism .85. "True beta" is the effect between error-free scores.

A plausible final N is about 550 (range 450 to 650), based on the upper bound of 742 and losses seen in the small ECG check. EEG losses are not yet known.

| N | HEP reliability | Supports H1, true -0.10 | Supports H1, true -0.15 | Equivalence, true 0 |
|---|---|---|---|---|
| 450 | .60 | 26% | 52% | 33% |
| 450 | .80 | 34% | 64% | 33% |
| 550 | .60 | 30% | 59% | 49% |
| 550 | .80 | 40% | 72% | 50% |
| 650 | .60 | 36% | 68% | 62% |
| 650 | .80 | 46% | 80% | 62% |
| 742 | .60 | 41% | 73% | 70% |
| 742 | .80 | 49% | 84% | 72% |

**Interpretation.** The study is not well powered for a true interaction of 0.10. It has reasonable power only for effects of about 0.15 or larger, and an inconclusive result is likely if the true effect is small or zero. The bound is not changed to improve these figures.

## 10. Known limitations

- The 700 ms rule removes people with fast heart rates. In the 20-recording check, 3 of 19 usable recordings had 69% or more of beats below 700 ms. This can narrow the RMSSD range and bias the moderator. After registration, excluded and included participants will be compared on age, sex, heart rate, lnRMSSD and neuroticism.
- 26 EEG channels limit ICA separation of the cardiac field artefact.
- Cardiac components that correlate weakly with `Erbs` are not removed, so some cardiac field artefact is likely to remain.
- RMSSD comes from a recording of about 2 minutes.
- Cross-sectional data do not support causal claims.
- Medication and diagnosis information is incomplete.

## 11. Data statement

TDBRAIN data are used under a Data Use Agreement. No data, participant identifiers or participant-level figures are stored in this repository.

## 12. Basis for thresholds and references

Most numerical rules in this plan are decisions of this study. No validated standard was found for them in a brief, non-systematic search (2026-12-29).

| Choice | Basis |
|---|---|
| RR limits 300 and 2,000 ms, 30% deviation from a median of 11, 5% flagged, 60 valid intervals | Study decision |
| Negative detection only if its peaks are 1.5 times higher | Study decision, tested on synthetic data |
| QRS similarity 0.90 | Study decision. Template matching as a signal quality measure follows the general approach of Orphanidou et al. (2015); the value is not taken from it |
| RMSSD from about 2 minutes | Munoz et al. (2015) reported near-perfect agreement of 120 s RMSSD with 4 to 5 minute recordings (finger pressure device, not ECG) |
| HEP window 400 to 500 ms | Study decision. Reviews report no consensus window; most analyses fall between 200 and 600 ms (Steinfath et al., 2025; Virjee et al., 2026) |
| Following RR of at least 700 ms | Study decision |
| 150 microvolt rejection limit | Study decision. Reported limits range from 30 to 300 microvolts, most often 100 (Virjee et al., 2026) |
| At least 50 epochs | Study decision. No consensus minimum exists (Virjee et al., 2026) |
| Removal of cardiac ICA components | Common practice with known limits (Virjee et al., 2026; Steinfath et al., 2025). The correlation method and the 0.5 threshold are study decisions, based on synthetic data |
| At most 2 cardiac components | Study decision; within the 1 to 3 reported by Steinfath et al. (2025) |
| Surrogate R peaks | Used in part of the literature (Steinfath et al., 2025); 1,000 replicates and the 10 s offset are study decisions |
| Split-half reliability of .60 | Study decision |

### References

- Aguinis, H., Beaty, J. C., Boik, R. J., and Pierce, C. A. (2005). Effect size and power in assessing moderating effects of categorical variables using multiple regression: a 30-year review. Journal of Applied Psychology, 90, 94-107.
- Gignac, G. E., and Szodorai, E. T. (2016). Effect size guidelines for individual differences researchers. Personality and Individual Differences, 102, 74-78.
- Munoz, M. L., van Roon, A., Riese, H., et al. (2015). Validity of (ultra-)short recordings for heart rate variability measurements. PLoS ONE, 10, e0138921.
- Orphanidou, C., Bonnici, T., Charlton, P., et al. (2015). Signal-quality indices for the electrocardiogram and photoplethysmogram. IEEE Journal of Biomedical and Health Informatics, 19, 832-838.
- Saucier, G. (1998). Replicable item-cluster subcomponents in the NEO Five-Factor Inventory. Journal of Personality Assessment, 70, 263-276.
- Steinfath, P., et al. (2025). Heartbeat-evoked responses in M/EEG: a systematic review of methods with suggestions for analysis and reporting. bioRxiv, 10.1101/2025.08.08.668923 (preprint).
- Virjee, R.-I., Kandasamy, R., Garfinkel, S. N., Carmichael, D. W., and Yogarajah, M. (2026). Review of methods to derive the heartbeat-evoked potential: past practices and future directions. Social Cognitive and Affective Neuroscience, 21, nsag057.
