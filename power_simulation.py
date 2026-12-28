"""Simulation-based power for the HEP x lnRMSSD interaction (H1).

Uses no participant data. All inputs are assumptions, listed below.
Output: power to support H1 and power to conclude equivalence, per scenario.
"""
import numpy as np
from scipy.stats import t as student_t

SEED = 1
N_SIM = 5000
BOUND = 0.10
SAMPLE_SIZES = [450, 550, 650, 742]
TRUE_BETAS = [0.0, -0.05, -0.10, -0.15]
HEP_RELIABILITY = [0.60, 0.80]
RMSSD_RELIABILITY = 0.80   # assumption
TRAIT_RELIABILITY = 0.85   # assumption


def observed(true, reliability, rng):
    """Add measurement error to a unit-variance true score."""
    error = rng.standard_normal(len(true))
    return np.sqrt(reliability) * true + np.sqrt(1 - reliability) * error


def z(v):
    return (v - v.mean()) / v.std(ddof=1)


def one_sample(n, beta, hep_rel, rng):
    # Latent HEP, lnRMSSD, age and ECG amplitude with assumed correlations
    corr = np.array([[1.0, 0.1, 0.0, 0.3],
                     [0.1, 1.0, -0.3, 0.0],
                     [0.0, -0.3, 1.0, 0.0],
                     [0.3, 0.0, 0.0, 1.0]])
    hep, rmssd, age, ecg = rng.multivariate_normal(np.zeros(4), corr, size=n,
                                                   method="cholesky").T
    sex = rng.integers(0, 2, n)
    signal = beta * hep * rmssd - 0.10 * rmssd + 0.15 * sex - 0.05 * age
    trait = signal + rng.standard_normal(n) * np.sqrt(max(0.05, 1 - signal.var()))

    h = z(observed(hep, hep_rel, rng))
    r = z(observed(rmssd, RMSSD_RELIABILITY, rng))
    y = z(observed(trait, TRAIT_RELIABILITY, rng))
    x = np.column_stack([np.ones(n), h, r, h * r, z(age), sex, z(ecg)])
    return x, y


def fit_hc3(x, y, column=3):
    """OLS estimate and HC3 standard error for one coefficient."""
    q, rr = np.linalg.qr(x)
    r_inv = np.linalg.inv(rr)
    coef = r_inv @ (q.T @ y)
    resid = y - x @ coef
    leverage = np.sum(q ** 2, axis=1)
    weights = (r_inv[column] @ q.T) * resid / (1 - leverage)
    return coef[column], np.sqrt(np.sum(weights ** 2))


def main():
    rng = np.random.default_rng(SEED)
    print(f"{'N':>4} {'HEP_rel':>7} {'true_beta':>9} {'mean_obs':>8} "
          f"{'support_H1':>10} {'equivalent':>10}")
    for n in SAMPLE_SIZES:
        df = n - 7
        t95, t975 = student_t.ppf(0.95, df), student_t.ppf(0.975, df)
        for hep_rel in HEP_RELIABILITY:
            for beta in TRUE_BETAS:
                estimates = np.empty(N_SIM)
                support = equivalent = 0
                for i in range(N_SIM):
                    b, se = fit_hc3(*one_sample(n, beta, hep_rel, rng))
                    estimates[i] = b
                    support += (b < 0) and (abs(b / se) > t975)
                    equivalent += (b - t95 * se > -BOUND) and (b + t95 * se < BOUND)
                print(f"{n:>4} {hep_rel:>7.2f} {beta:>9.2f} {estimates.mean():>8.3f} "
                      f"{support / N_SIM:>10.2f} {equivalent / N_SIM:>10.2f}")


if __name__ == "__main__":
    main()
