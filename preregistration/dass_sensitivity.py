"""Sensitivity analysis 6 (analysis_plan.md, section 8): DASS-42 subsample.

H1 refitted adding DASS-42 depression and anxiety scores as covariates.
Written after the H1 result was known; the model follows the preregistered description.
The spreadsheet provides scale scores, not items, so those scores are used (see DEVIATIONS.md).
It does not change the H1 conclusion.

Run:  python dass_sensitivity.py   (after hep_extract.py; h1_analysis.py is not modified)
"""
import h1_analysis as h1
from hep_extract import OUT_DIR, column, number

SCORES = {"dass_depression": "DASS42_Depression", "dass_anxiety": "DASS42_Anxiety"}


def main():
    data = h1.load()
    main_set = data[data["status"] == "ok"].dropna(subset=["age", "sex", "neuroticism"])

    people = h1.eligible_table()
    ids = people[column(people, "tdbrain_id")].astype(str)
    scores = {}
    for name, source in SCORES.items():
        values = number(people[column(people, source.lower())])
        if ((values < 0) | (values > 42)).any():
            raise SystemExit(f"Stopped: {source} has values outside 0 to 42.")
        scores[name] = dict(zip(ids, values))

    subset = main_set.copy()
    for name in SCORES:
        subset[name] = subset["TDBRAIN_ID"].map(scores[name])
    subset = subset.dropna(subset=list(SCORES))

    adjusted = h1.estimate(subset, extra=tuple(SCORES))
    plain = h1.estimate(subset)
    text = "\n".join([
        f"DASS-42 subsample: {len(subset)} of {len(main_set)} participants",
        h1.show("Sensitivity 6, H1 + depression and anxiety", adjusted),
        "Category by the H1 rule (does not change the H1 conclusion): " + h1.category(adjusted),
        h1.vif_line("sensitivity 6", adjusted["X"]),
        h1.show("Same subsample without DASS covariates (comparison, not preregistered)", plain),
    ])
    (OUT_DIR / "dass_results.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
