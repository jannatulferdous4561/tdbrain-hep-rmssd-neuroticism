"""Step 2: the registered models (analysis_plan.md, sections 6 and 8).

Run only AFTER the plan is registered on OSF:  python h1_analysis.py
It asks for the registration link first.
DASS-42 (sensitivity 6) is not included in this script yet.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from hep_extract import MIN_EPOCHS, OUT_DIR, VARIANTS, column, eligible_table, number

N_ITEMS = ([1, 6, 11, 16, 21, 26, 31, 36, 41, 46, 51, 56], [1, 16, 31, 46])
C_ITEMS = ([5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60], [15, 30, 45, 55])


def score(data, key):
    items, reverse = key
    values = {i: number(data[f"neoFFI_q{i}"]) for i in items}
    return sum(6 - values[i] if i in reverse else values[i] for i in items)


def z(x):
    return (x - x.mean()) / x.std(ddof=1)


def fit(y, X):
    """Ordinary least squares with HC3 standard errors."""
    A = X.to_numpy(float)
    if np.linalg.matrix_rank(A) < A.shape[1]:
        raise SystemExit(f"Stopped: predictors are collinear or constant: {list(X.columns)}")
    inverse = np.linalg.inv(A.T @ A)
    beta = inverse @ A.T @ y
    residual = y - A @ beta
    leverage = np.einsum("ij,jk,ik->i", A, inverse, A)
    meat = (A * (residual / (1 - leverage))[:, None] ** 2).T @ A
    se = np.sqrt(np.diag(inverse @ meat @ inverse))
    df = len(y) - A.shape[1]
    mse = residual @ residual / df
    cooks = residual ** 2 / (A.shape[1] * mse) * leverage / (1 - leverage) ** 2
    return pd.DataFrame({"beta": beta, "se": se}, index=X.columns), df, residual, cooks


def design(data, hep, moderator=False, extra=()):
    """z-scores within the sample used; interaction terms are products of z-scores."""
    d = data.dropna(subset=["neuroticism", hep, "ln_rmssd", "age", "sex", "ecg_r_amplitude",
                            *(["conscientiousness"] if moderator else []), *extra])
    X = pd.DataFrame(index=d.index)
    X["intercept"] = 1.0
    X["hep"], X["rmssd"] = z(d[hep]), z(d["ln_rmssd"])
    X["hep_x_rmssd"] = X["hep"] * X["rmssd"]
    if moderator:
        X["consc"] = z(d["conscientiousness"])
        X["hep_x_consc"] = X["hep"] * X["consc"]
        X["rmssd_x_consc"] = X["rmssd"] * X["consc"]
        X["hep_x_rmssd_x_consc"] = X["hep_x_rmssd"] * X["consc"]
    X["age"] = z(d["age"])
    X["sex"] = (d["sex"] == d["sex"].max()).astype(float)
    X["ecg_r"] = z(d["ecg_r_amplitude"])
    for name in extra:
        X[name] = z(d[name])
    return z(d["neuroticism"]).to_numpy(), X


def estimate(data, hep="hep_primary", term="hep_x_rmssd", **options):
    y, X = design(data, hep, **options)
    table, df, residual, cooks = fit(y, X)
    b, se = table.loc[term, "beta"], table.loc[term, "se"]
    p = 2 * stats.t.sf(abs(b / se), df)
    half90, half95 = stats.t.ppf(0.95, df) * se, stats.t.ppf(0.975, df) * se
    return {"n": len(y), "beta": b, "p": p, "ci90": (b - half90, b + half90),
            "ci95": (b - half95, b + half95), "X": X, "residual": residual, "cooks": cooks, "y": y}


def vif_line(label, X):
    X = X.drop(columns="intercept")
    values = np.diag(np.linalg.inv(X.corr().to_numpy()))
    return f"VIF {label}: " + ", ".join(f"{c}={v:.2f}" for c, v in zip(X.columns, values))


def category(r):
    inside = r["ci90"][0] > -0.10 and r["ci90"][1] < 0.10
    if r["p"] < 0.05:
        text = "Supports H1" if r["beta"] < 0 else "Opposite to H1"
        return text + " (smaller than the smallest effect of interest)" if inside else text
    return "No practically meaningful interaction" if inside else "Inconclusive"


def show(label, r):
    return (f"{label}: n={r['n']} beta={r['beta']:+.3f} p={r['p']:.4f} "
            f"90% CI [{r['ci90'][0]:+.3f}, {r['ci90'][1]:+.3f}] "
            f"95% CI [{r['ci95'][0]:+.3f}, {r['ci95'][1]:+.3f}]")


def reliability(data, first="hep_odd", second="hep_even"):
    odd, even = data[first].to_numpy(), data[second].to_numpy()
    def spearman_brown(i):
        r = np.corrcoef(odd[i], even[i])[0, 1]
        return 2 * r / (1 + r)
    rng = np.random.default_rng(1)
    boot = [spearman_brown(rng.integers(0, len(odd), len(odd))) for _ in range(5000)]
    return spearman_brown(np.arange(len(odd))), np.percentile(boot, [2.5, 97.5])


def load():
    features = pd.read_csv(OUT_DIR / "features.csv")
    features["TDBRAIN_ID"] = features["TDBRAIN_ID"].astype(str)
    people = eligible_table()
    sheet = pd.DataFrame({
        "TDBRAIN_ID": people[column(people, "tdbrain_id")].astype(str),
        "age": number(people[column(people, "age")]),
        "sex": people[column(people, "gender", "sex")],
        "neuroticism": score(people, N_ITEMS),
        "conscientiousness": score(people, C_ITEMS),
        "healthy": people.astype(str).apply(lambda c: c.str.upper().eq("HEALTHY")).any(axis=1),
    })
    if sheet["sex"].dropna().nunique() != 2:
        raise SystemExit(f"Stopped: expected two sex codes, found {sheet['sex'].value_counts().to_dict()}")
    return features.merge(sheet, on="TDBRAIN_ID", how="inner")


def main():
    link = input("Paste the OSF registration link: ").strip()
    if "osf.io/" not in link:
        raise SystemExit("Stopped: register the analysis plan on OSF first.")
    data = load()
    usable = data["status"] == "ok"
    main_set = data[usable].dropna(subset=["age", "sex", "neuroticism"])
    out = [f"Registration: {link}", f"Eligible: {len(data)}, final sample: {len(main_set)}"]

    value, interval = reliability(main_set)
    h1 = estimate(main_set)
    verdict = category(h1)
    if value < 0.60:
        verdict = "Inconclusive (HEP reliability below .60)"
    out += [f"HEP split-half reliability: {value:.2f} [{interval[0]:.2f}, {interval[1]:.2f}]",
            "First/second half reliability (descriptive): "
            f"{reliability(main_set, 'hep_first', 'hep_second')[0]:.2f}",
            "", "CONFIRMATORY", show("H1", h1), "H1 conclusion: " + verdict]

    h2 = estimate(main_set, term="hep_x_rmssd_x_consc", moderator=True)
    out += [vif_line("H1", h1["X"]), "", "EXPLORATORY", show("H2 (three-way)", h2), vif_line("H2", h2["X"])]
    covariate = estimate(main_set, extra=("ecg_window_amplitude",))
    out.append(show("H1 + ECG window covariate", covariate))
    out.append("Cardiac artefact sensitivity: "
               + ("conclusion category CHANGES" if category(covariate) != category(h1)
                  else "conclusion category unchanged"))
    r = main_set[["ecg_r_amplitude", "ecg_window_amplitude"]].corr().iloc[0, 1]
    out.append(f"Correlation between the two ECG covariates: {r:+.2f}")
    out.append(vif_line("H1 + ECG window covariate", covariate["X"]))
    for name in VARIANTS:
        if name != "primary":
            subset = data[(data[f"n_{name}"] >= MIN_EPOCHS) & data["ln_rmssd"].notna()]
            subset = subset[subset["status"].isin(["ok", "eeg: fewer than 50 epochs"])].copy()
            subset["ecg_r_amplitude"] = subset[f"ecg_r_{name}"]  # from this variant's beats
            out.append(show(f"Sensitivity {name}", estimate(subset, hep=f"hep_{name}")))
    out.append(show("Sensitivity without any ICA removal", estimate(main_set, hep="hep_before_ica")))
    out.append(show("Sensitivity without HEALTHY", estimate(main_set[~main_set["healthy"]])))
    keep = h1["cooks"] <= 4 / h1["n"]
    used = main_set.loc[h1["X"].index]
    out.append(show("Sensitivity without high Cook's distance", estimate(used[keep])))

    known = data[data["ln_rmssd"].notna()].copy()
    known["included"] = known["status"] == "ok"
    out += ["", "Excluded and included participants with usable ECG (means):",
            known.groupby("included")[["age", "heart_rate", "ln_rmssd", "neuroticism"]].mean().round(2).to_string(),
            known.groupby("included")["sex"].value_counts().to_string()]
    out += ["", "Retained epochs, Spearman correlations:"]
    for name in ["heart_rate", "ln_rmssd", "hep_primary", "neuroticism"]:
        out.append(f"  n_primary with {name}: {main_set['n_primary'].corr(main_set[name], method='spearman'):+.2f}")

    text = "\n".join(out)
    (OUT_DIR / "h1_results.txt").write_text(text, encoding="utf-8")
    print(text)
    fitted = h1["y"] - h1["residual"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].scatter(fitted, h1["residual"], s=8)
    axes[0].set(xlabel="fitted", ylabel="residual")
    stats.probplot(h1["residual"], plot=axes[1])
    fig.tight_layout()
    fig.savefig(OUT_DIR / "h1_residuals.png", dpi=120)


if __name__ == "__main__":
    main()
