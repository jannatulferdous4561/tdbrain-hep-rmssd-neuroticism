# Notes and deviations from the preregistration

Preregistration: https://osf.io/9x5vj

## 2026-12-30: eligible sample is 733, not 742

Recorded after extraction had started and before any hypothesis test.

The preregistration gives an upper bound of 742 before signal exclusions. The registered code finds 733 eligible participants (age 18 or older, all 60 NEO-FFI items, first session).

A count-only check, which reads no EEG or ECG and relates no scores to anything, showed:

| Group | Count |
|---|---|
| Adults with a complete NEO-FFI in any row | 752 |
| Eligible by the registered rule | 733 |
| Not eligible: no session 1 row | 9 |
| Not eligible: session 1 row incomplete or under 18 | 10 |

The figure of 742 came from an earlier count that appears not to have been restricted to session 1. The eligibility rule and the code are unchanged. The power estimates assumed a final sample of 450 to 650.

## 2026-12-31: notes after the preregistered analysis

- Some recordings produced a FastICA convergence warning during extraction. The registered rule excludes only processing errors, so these recordings were kept.
- The DASS-42 sensitivity analysis has not been run yet. Its code will be written and published before it is run.
