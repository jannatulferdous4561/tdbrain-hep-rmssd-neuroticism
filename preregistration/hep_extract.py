"""Step 1: extract RMSSD, HEP and validation measures (analysis_plan.md, sections 4, 5, 7).

No questionnaire score is read or computed here. The participant sheet is used only
to find eligible people (adult, all 60 NEO-FFI items present, first session).

Run:  python hep_extract.py
The run can be stopped and started again; finished recordings are skipped.
Outputs contain participant IDs. They stay on this computer and never go to GitHub.
"""
import csv
import hashlib
import zlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d, minimum_filter1d
from scipy.signal import butter, find_peaks, sosfiltfilt

DATA_ROOT = Path(r"C:\Users\Jannat\OneDrive\Desktop\Work\Complete Research\TRBn\TDBRAIN_Dataset_V3_2_Encr\TDBRAIN_Dataset_V3_2")
OUT_DIR = Path.home() / "TDBRAIN_results"  # deliberately outside OneDrive

EEG = ["Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8", "FC3", "FCz", "FC4", "T7", "C3", "Cz",
       "C4", "T8", "CP3", "CPz", "CP4", "P7", "P3", "Pz", "P4", "P8", "O1", "Oz", "O2"]
ROI = ["Fz", "FCz", "Cz", "F4", "FC4"]
# name: (window start ms, window end ms, minimum following RR ms, baseline, average reference)
VARIANTS = {
    "primary": (400, 500, 700, False, False),
    "w350_450": (350, 450, 650, False, False),
    "w200_300": (200, 300, 700, False, False),
    "w350_500": (350, 500, 700, False, False),
    "baseline": (400, 500, 700, True, False),
    "avgref": (400, 500, 700, False, True),
}
MIN_EPOCHS, REJECT_UV, N_SURROGATE, SEED = 50, 150.0, 1000, 1
NEGATIVE_RATIO = 1.5
# changes whenever this file is edited, so old and new results are never mixed
CODE_VERSION = hashlib.sha1(Path(__file__).read_text(encoding="utf-8").encode()).hexdigest()[:10]


class Excluded(Exception):
    pass


def find_sheet():
    for place in [Path.home() / "Downloads", Path.home() / "OneDrive" / "Desktop",
                  Path.home() / "Desktop", DATA_ROOT.parent.parent]:
        if place.exists():
            found = sorted(place.rglob("TDBRAIN_participants_V3*.xlsx"))
            if found:
                return found[0]
    raise SystemExit("Participants spreadsheet not found.")


def column(data, *names):
    lookup = {str(c).strip().lower(): c for c in data.columns}
    for name in names:
        if name in lookup:
            return lookup[name]
    raise SystemExit(f"Column {names} not found. Columns are: {list(data.columns)[:40]}")


def number(series):
    return pd.to_numeric(series.astype(str).str.replace(",", "."), errors="coerce")


def eligible_table():
    data = pd.read_excel(find_sheet(), sheet_name="TDBRAIN-V3.2")
    data = data[number(data[column(data, "sessid")]) == 1].drop_duplicates(column(data, "tdbrain_id"))
    items = data[[f"neoFFI_q{i}" for i in range(1, 61)]].apply(number)
    keep = (number(data[column(data, "age")]) >= 18) & items.notna().all(axis=1)
    return data[keep]


def folder_name(participant_id):
    text = str(participant_id).strip()
    return text if text.startswith("sub-") else "sub-" + text


def find_r_peaks(ecg, fs):
    """Return the band-passed ECG, the R-peak samples and the detection polarity."""
    sos = butter(3, [5, 25], btype="bandpass", fs=fs, output="sos")
    y = sosfiltfilt(sos, ecg)
    step = int(2 * fs)

    def detect(signal):
        typical = np.median([signal[i:i + step].max() for i in range(0, len(signal) - step, step)])
        peaks, found = find_peaks(signal, height=0.5 * typical, distance=int(0.4 * fs))
        return peaks, np.median(found["peak_heights"]) if len(peaks) else 0.0

    up, up_height = detect(y)
    down, down_height = detect(-y)
    # detection only; the stored ECG keeps the uniform inversion
    if down_height > NEGATIVE_RATIO * up_height:
        return y, down, -1
    return y, up, 1


def ecg_measures(y, peaks, fs, polarity):
    if len(peaks) < 10:
        raise Excluded("ecg: too few R peaks")
    half = int(0.1 * fs)
    qrs = np.array([y[p - half:p + half] for p in peaks if p >= half and p + half <= len(y)])
    template = np.median(qrs, axis=0)
    similarity = float(np.median([np.corrcoef(b, template)[0, 1] for b in qrs]))
    if not similarity >= 0.90:  # also excludes an undefined (NaN) value
        raise Excluded("ecg: QRS similarity below 0.90")
    rr = np.diff(peaks) / fs * 1000
    local = np.array([np.median(rr[max(0, i - 5):i + 6]) for i in range(len(rr))])
    valid = (rr >= 300) & (rr <= 2000) & (np.abs(rr - local) <= 0.30 * local)
    if np.mean(~valid) > 0.05:
        raise Excluded("ecg: more than 5% of intervals flagged")
    if valid.sum() < 60:
        raise Excluded("ecg: fewer than 60 valid intervals")
    pairs = valid[1:] & valid[:-1]
    rmssd = float(np.sqrt(np.mean(np.diff(rr)[pairs] ** 2)))
    return {"ln_rmssd": np.log(rmssd), "heart_rate": 60000 / np.median(rr[valid]),
            "qrs_similarity": similarity, "negative_after_inversion": int(polarity < 0),
            "percent_rr_below_700": 100 * np.mean(rr < 700)}


def load_recording(path):
    raw = mne.io.read_raw_bdf(path, preload=True, verbose="error")
    missing = [c for c in EEG + ["Erbs", "VPVA", "VNVB", "HPHL", "HNHR"] if c not in raw.ch_names]
    if missing:
        raise Excluded("eeg: missing channels " + " ".join(missing))
    raw.pick(EEG + ["VPVA", "VNVB", "HPHL", "HNHR", "Erbs"])
    raw.set_channel_types({c: "eog" for c in ["VPVA", "VNVB", "HPHL", "HNHR"]}, verbose="error")
    raw.set_channel_types({"Erbs": "ecg"}, verbose="error")
    raw = mne.set_bipolar_reference(raw, ["VPVA", "HPHL"], ["VNVB", "HNHR"],
                                    ch_name=["VEOG", "HEOG"], verbose="error")
    raw.apply_function(lambda x: -x, picks=["Erbs"])  # uniform inversion
    return raw


def clean_with_ica(raw):
    """Return (filtered before ICA, filtered after ICA, n ocular, n cardiac)."""
    filtered = raw.copy().filter(0.1, 30, picks=EEG + ["VEOG", "HEOG", "Erbs"], verbose="error")
    fit_copy = raw.copy().filter(1.0, 30, picks=EEG + ["VEOG", "HEOG", "Erbs"], verbose="error")
    ica = mne.preprocessing.ICA(method="fastica", random_state=SEED, max_iter=1000, verbose="error")
    ica.fit(fit_copy, picks=EEG, verbose="error")
    eog, _ = ica.find_bads_eog(fit_copy, ch_name=["VEOG", "HEOG"], verbose="error")
    ecg, scores = ica.find_bads_ecg(fit_copy, ch_name="Erbs", method="correlation",
                                    measure="correlation", threshold=0.5, verbose="error")
    ecg = sorted(ecg, key=lambda i: -abs(scores[i]))[:2]
    after = ica.apply(filtered.copy(), exclude=sorted(set(eog) | set(ecg)), verbose="error")
    return filtered, after, len(set(eog)), len(ecg)


def cut(signal, events, pre, post):
    return np.stack([signal[:, p - pre:p + post] for p in events])


def following_rr(peaks, fs):
    return np.append(np.diff(peaks) / fs * 1000, 0.0)  # the last beat has no following interval


def surrogate_means(eeg_roi, peaks, retained, fs, rng):
    """Mean ROI amplitude at 400-500 ms for circularly shifted R-peak series."""
    n = eeg_roi.shape[1]
    pre, post = int(round(0.2 * fs)), int(round(0.6 * fs))
    length = pre + post
    # peak-to-peak of every possible epoch, indexed by epoch start
    bad = np.zeros(n, bool)
    for channel in eeg_roi:
        high = maximum_filter1d(channel, length, origin=-(length // 2), mode="nearest")
        low = minimum_filter1d(channel, length, origin=-(length // 2), mode="nearest")
        bad |= (high - low) > REJECT_UV
    total = np.concatenate([[0.0], np.cumsum(eeg_roi.mean(axis=0))])
    a, b = int(round(0.4 * fs)), int(round(0.5 * fs))
    ordered = np.sort(peaks)
    true = np.concatenate([ordered - n, ordered, ordered + n])  # circular distances
    flagged = peaks[retained]
    means = np.full(N_SURROGATE, np.nan)
    k, tries = 0, 0
    while k < N_SURROGATE and tries < 20 * N_SURROGATE:
        tries += 1
        offset = int(rng.integers(int(10 * fs), n - int(10 * fs)))
        shifted = (peaks + offset) % n
        right = np.searchsorted(true, shifted)
        distance = np.minimum(np.abs(shifted - true[right - 1]), np.abs(true[right] - shifted))
        if np.median(distance) < 0.1 * fs:
            continue
        events = (flagged + offset) % n
        events = events[(events >= pre) & (events + post <= n)]
        events = events[~bad[events - pre]]
        if len(events):
            means[k] = np.mean((total[events + b] - total[events + a]) / (b - a))
        k += 1
    return means


def process(path, participant_id):
    raw = load_recording(path)
    fs = raw.info["sfreq"]
    y, peaks, polarity = find_r_peaks(raw.get_data(picks=["Erbs"])[0] * 1e6, fs)
    row = ecg_measures(y, peaks, fs, polarity)
    before, after, row["n_eog_components"], row["n_ecg_components"] = clean_with_ica(raw)
    ecg = after.get_data(picks=["Erbs"])[0] * 1e6
    data = {False: after.get_data(picks=EEG) * 1e6}
    data[True] = data[False] - data[False].mean(axis=0)  # average reference
    unclean = before.get_data(picks=EEG) * 1e6
    roi = [EEG.index(c) for c in ROI]
    pre, post = int(round(0.2 * fs)), int(round(0.6 * fs))
    inside = (peaks >= pre) & (peaks + post <= len(ecg))
    rr_next = following_rr(peaks, fs)
    times = np.arange(-pre, post) / fs * 1000
    store = {}

    for name, (start, end, min_rr, baseline, average) in VARIANTS.items():
        events = peaks[inside & (rr_next >= min_rr)]
        if len(events) == 0:
            row[f"n_{name}"], row[f"hep_{name}"] = 0, np.nan
            continue
        epochs = cut(data[average], events, pre, post)
        good = np.ptp(epochs[:, roi], axis=2).max(axis=1) <= REJECT_UV
        epochs, events = epochs[good], events[good]
        row[f"n_{name}"] = len(events)
        if len(events) < MIN_EPOCHS:
            row[f"hep_{name}"] = np.nan
            continue
        if baseline:
            epochs = epochs - epochs[:, :, times < 0].mean(axis=2, keepdims=True)
        window = (times >= start) & (times < end)
        amplitude = epochs[:, roi][:, :, window].mean(axis=(1, 2))
        row[f"hep_{name}"] = amplitude.mean()
        row[f"ecg_r_{name}"] = float(np.median(ecg[events]))
        if name != "primary":
            continue
        even = amplitude[:len(amplitude) // 2 * 2]
        row["hep_odd"], row["hep_even"] = even[0::2].mean(), even[1::2].mean()
        half = len(amplitude) // 2
        row["hep_first"], row["hep_second"] = amplitude[:half].mean(), amplitude[-half:].mean()
        beats = cut(ecg[None, :], events, pre, post)[:, 0]
        row["ecg_r_amplitude"] = float(np.median(ecg[events]))
        row["ecg_window_amplitude"] = float(beats[:, window].mean())
        evoked_after = epochs.mean(axis=0)
        evoked_before = cut(unclean, events, pre, post).mean(axis=0)  # same beats
        row["hep_before_ica"] = evoked_before[roi][:, window].mean()
        mean_hep, mean_ecg = evoked_after[roi].mean(axis=0), beats.mean(axis=0)
        row["shape_r_full"] = np.corrcoef(mean_hep, mean_ecg)[0, 1]
        row["shape_r_window"] = np.corrcoef(mean_hep[window], mean_ecg[window])[0, 1]
        rng = np.random.default_rng([SEED, zlib.crc32(str(participant_id).encode())])
        retained = rr_next >= min_rr
        store = {"surrogate": surrogate_means(data[False][roi], peaks, retained, fs, rng),
                 "after": evoked_after, "before": evoked_before, "times": times,
                 "observed": row["hep_primary"]}
    row["status"] = "ok" if row["n_primary"] >= MIN_EPOCHS else "eeg: fewer than 50 epochs"
    return row, store


def validation_summary(table):
    """Section 7, checks 1 to 3, for participants who passed all signal criteria."""
    ok = table[table["status"] == "ok"]
    if len(ok) < 2:
        print("Too few usable recordings for the validation summary.")
        return
    stores = [np.load(OUT_DIR / "per_participant" / f"{i}.npz") for i in ok["TDBRAIN_ID"]]
    replicate = np.nanmean(np.stack([s["surrogate"] for s in stores]), axis=0)
    replicate = replicate[~np.isnan(replicate)]
    observed = ok["hep_primary"].mean()
    centre = replicate.mean()
    p = (1 + np.sum(np.abs(replicate - centre) >= abs(observed - centre))) / (len(replicate) + 1)
    change = ok["hep_primary"] - ok["hep_before_ica"]
    lines = [f"Usable recordings: {len(ok)}",
             f"Observed group mean, 400-500 ms (uV): {observed:.3f}",
             f"Surrogate mean and 95% range (uV): {centre:.3f} [{np.percentile(replicate, 2.5):.3f}, "
             f"{np.percentile(replicate, 97.5):.3f}], replicates: {len(replicate)}",
             f"Two-sided Monte Carlo p: {p:.4f}",
             "ICA change in ROI amplitude (uV), quartiles: "
             + " ".join(f"{v:.3f}" for v in change.quantile([0.25, 0.5, 0.75]))]
    lines.append("Percent of beats with following RR below 700 ms, quartiles: "
                 + " ".join(f"{v:.1f}" for v in ok["percent_rr_below_700"].quantile([0.25, 0.5, 0.75])))
    for name in ["n_eog_components", "n_ecg_components"]:
        lines.append(f"{name} (number: participants): {ok[name].value_counts().sort_index().to_dict()}")
    for name in ["shape_r_full", "shape_r_window"]:
        lines.append(f"{name}, quartiles: "
                     + " ".join(f"{v:.2f}" for v in ok[name].quantile([0.25, 0.5, 0.75])))
    lines.append("Recordings with R peaks detected on a negative deflection: "
                 f"{int(ok['negative_after_inversion'].sum())}")
    (OUT_DIR / "validation_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))

    times = stores[0]["times"]
    window = (times >= 400) & (times < 500)
    roi = [EEG.index(c) for c in ROI]
    before = np.mean([s["before"] for s in stores], axis=0)
    after = np.mean([s["after"] for s in stores], axis=0)
    info = mne.create_info(EEG, 500.0, "eeg")
    info.set_montage("standard_1005", match_case=False)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    axes[0].plot(times, before[roi].mean(axis=0), label="before ICA")
    axes[0].plot(times, after[roi].mean(axis=0), label="after ICA")
    axes[0].axvspan(400, 500, alpha=0.15)
    axes[0].set(xlabel="ms from R peak", ylabel="uV", title="Grand average, ROI")
    axes[0].legend()
    limit = max(np.abs(before[:, window].mean(1)).max(), np.abs(after[:, window].mean(1)).max())
    for ax, values, title in [(axes[1], before, "before ICA"), (axes[2], after, "after ICA")]:
        mne.viz.plot_topomap(values[:, window].mean(1), info, axes=ax, show=False,
                             vlim=(-limit, limit))
        ax.set_title(f"400-500 ms, {title}")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "validation_ica.png", dpi=120)


def main():
    if not DATA_ROOT.exists():
        raise SystemExit("Data folder not found. Check DATA_ROOT.")
    folder = OUT_DIR / "per_participant"
    folder.mkdir(parents=True, exist_ok=True)
    people = eligible_table()
    ids = people[column(people, "tdbrain_id")].astype(str).tolist()
    print("Eligible participants:", len(ids))
    table_path = OUT_DIR / "features.csv"
    done = pd.read_csv(table_path).to_dict("records") if table_path.exists() else []
    if any(str(r.get("code_version")) != CODE_VERSION for r in done):
        raise SystemExit(f"Stopped: results in {OUT_DIR} were made by a different version of this code. "
                         "Rename that folder and run again.")
    finished = {str(r["TDBRAIN_ID"]) for r in done if not str(r["status"]).startswith("error")}
    rows = [r for r in done if str(r["TDBRAIN_ID"]) in finished]
    fields = None

    for count, participant_id in enumerate(ids, start=1):
        if participant_id in finished:
            continue
        name = folder_name(participant_id)
        path = DATA_ROOT / name / "ses-1" / "eeg" / f"{name}_ses-1_task-restEC_eeg.bdf"
        row, store = {"TDBRAIN_ID": participant_id, "code_version": CODE_VERSION}, {}
        try:
            if not path.exists():
                raise Excluded("no eyes-closed recording")
            values, store = process(path, participant_id)
            row.update(values)
        except Excluded as reason:
            row["status"] = str(reason)
        except Exception as error:  # keep going; the reason is stored
            row["status"] = f"error: {type(error).__name__}: {error}"[:150]
        if store:
            np.savez_compressed(folder / f"{participant_id}.npz", **store)
        rows.append(row)
        fields = list(dict.fromkeys(k for r in rows for k in r))
        with open(table_path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        print(f"{count}/{len(ids)} {row['status'][:60]}")

    table = pd.read_csv(table_path)
    print("\nParticipant flow:")
    print(table["status"].str.slice(0, 60).value_counts().to_string())
    validation_summary(table)
    print("\nSaved in:", OUT_DIR)


if __name__ == "__main__":
    mne.set_log_level("ERROR")
    main()
