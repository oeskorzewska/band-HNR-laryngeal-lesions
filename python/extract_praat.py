"""extract_praat.py - F0 and formant tracks from Praat (parselmouth) for every /a/ segment.

Input : input_data/manifest.csv + input_data/audio/*.wav
        input_data/clinical.csv (sex, for the formant ceiling and reference values)
Output: data/interim/f0_praat.csv          (patient_id, segment_index, t, f0; NaN = unvoiced)
        data/interim/f0_praat_ranges.csv   (F0 search range of each patient)
        data/interim/formants_praat.csv    (patient_id, segment_index, t, F1..F4; NaN = missing)

Run (from the repository root):  python python/extract_praat.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import parselmouth
from parselmouth.praat import call

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "input_data"
AUDIO_DIR = INPUT / "audio"
MANIFEST = INPUT / "manifest.csv"
CLINICAL = INPUT / "clinical.csv"
OUT_DIR = ROOT / "data" / "interim"

# --- F0 ---
TIME_STEP = 0.01                        # s
PASS1_FLOOR, PASS1_CEILING = 60.0, 700.0
FLOOR_LIMITS = (50.0, 300.0)            # clipping of the per-patient floor
CEILING_LIMITS = (150.0, 800.0)         # clipping of the per-patient ceiling
FALLBACK = (60.0, 500.0)                # range used when the first pass finds < 10 voiced frames

# --- formants ---
FORMANT_WINDOW = 0.025                  # s
FORMANT_STEP = 0.010                    # s
N_FORMANTS = 5
MAX_FORMANT = {"M": 5000.0, "F": 5500.0}
MAX_FORMANT_DEFAULT = 5500.0
PREEMPHASIS = 50.0                      # Hz
N_TRACKS = 4
# reference F1..F5 for /a/ [Hz] (rounded medians of the range-assignment method in this dataset)
TRACK_REF = {"M": (750, 1250, 2550, 3750, 4950), "F": (850, 1450, 2850, 4000, 4950)}
TRACK_REF_DEFAULT = TRACK_REF["F"]
TRACK_COSTS = (1.0, 1.0, 1.0)           # frequency, bandwidth, transition (Praat defaults)
# rejection of erroneous frames (F1..F4 set to NaN)
MIN_F2_F1 = 250.0                       # Hz
F1_MAX = {"M": 1000.0, "F": 1150.0}     # Hz
F1_MAX_DEFAULT = 1150.0
MEDIAN_WIN = 11                         # frames (11 x 10 ms = 110 ms), centred, NaN ignored
# range assignment (fallback when a frame has fewer than 4 formants)
MAX_BANDWIDTH = 500.0                   # Hz
MIN_FORMANT = 90.0                      # Hz
MIN_GAP = 100.0                         # Hz, minimum distance between consecutive formants
RANGES = [(400, 1300), (800, 2300), (1900, 3400), (3000, 4900)]   # F1..F4 for /a/


def pitch_track(snd, floor, ceiling):
    p = snd.to_pitch_cc(time_step=TIME_STEP, pitch_floor=floor, pitch_ceiling=ceiling)
    f0 = p.selected_array["frequency"].astype(float)
    f0[f0 == 0] = np.nan
    return p.xs(), f0


def assign_formants(freqs, bws):
    """Assign F1..F4 to the /a/ ranges, preserving their order."""
    ok = (~np.isnan(freqs)) & (freqs > MIN_FORMANT) & (bws < MAX_BANDWIDTH)
    cand = np.sort(freqs[ok])
    out, prev = [np.nan] * 4, 0.0
    for k, (lo, hi) in enumerate(RANGES):
        c = cand[(cand >= lo) & (cand <= hi) & (cand > prev + MIN_GAP)]
        if c.size:
            out[k] = float(c[0])
            prev = out[k]
    return out


def ranges_frames(fo):
    """Range assignment of F1..F4 in every frame."""
    rows = []
    for i in range(1, fo.get_number_of_frames() + 1):
        t = fo.get_time_from_frame_number(i)
        f = np.array([fo.get_value_at_time(n, t) for n in range(1, N_FORMANTS + 1)], float)
        b = np.array([fo.get_bandwidth_at_time(n, t) for n in range(1, N_FORMANTS + 1)], float)
        rows.append([t] + assign_formants(f, b))
    return pd.DataFrame(rows, columns=["t", "F1", "F2", "F3", "F4"])


def tracked_frames(fo, n_tracks, ref):
    """Praat Formant: Track... -> F1..F_n_tracks in every frame."""
    tr = call(fo, "Track...", n_tracks, *ref, *TRACK_COSTS)
    t = [tr.get_time_from_frame_number(i) for i in range(1, tr.get_number_of_frames() + 1)]
    out = pd.DataFrame({"t": t})
    for k in range(1, n_tracks + 1):
        out[f"F{k}"] = [tr.get_value_at_time(k, x) for x in t]
    return out


def formant_track(snd, max_formant, ref):
    fo = snd.to_formant_burg(time_step=FORMANT_STEP, max_number_of_formants=N_FORMANTS,
                             maximum_formant=max_formant, window_length=FORMANT_WINDOW,
                             pre_emphasis_from=PREEMPHASIS)
    rng = ranges_frames(fo)
    nmin = min(call(fo, "Get number of formants", i)
               for i in range(1, fo.get_number_of_frames() + 1))
    if nmin >= N_TRACKS:
        out = tracked_frames(fo, N_TRACKS, ref)
        out["method"] = "track"
    elif nmin >= 3:
        out = tracked_frames(fo, 3, ref)
        out["F4"] = rng["F4"].values        
        out["method"] = "track3+ranges"
    else:
        out = rng
        out["method"] = "ranges"
    return out[["t", "F1", "F2", "F3", "F4", "method"]]


def main():
    man = pd.read_csv(MANIFEST)
    man["pid"] = man["patient_id"].str.strip()
    man["file"] = man["file"].map(lambda s: AUDIO_DIR / str(s))
    missing = [str(f) for f in man["file"] if not f.exists()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} files missing, e.g. {missing[0]}")

    clin = pd.read_csv(CLINICAL, dtype=str, keep_default_na=False)
    sex = dict(zip(clin["patient_id"].str.strip(), clin["sex"].str.strip().str.upper()))

    f0_rows, ranges, fm_rows = [], [], []
    for pid, g in man.groupby("pid", sort=True):
        sounds = {int(r.segment_index): parselmouth.Sound(str(r.file)).convert_to_mono()
                  for r in g.itertuples()}

        # F0, pass 1: wide range, all segments of the patient
        f1 = np.concatenate([pitch_track(s, PASS1_FLOOR, PASS1_CEILING)[1] for s in sounds.values()])
        f1 = f1[~np.isnan(f1)]
        if f1.size >= 10:
            q1, q3 = np.percentile(f1, [25, 75])
            floor = float(np.clip(0.75 * q1, *FLOOR_LIMITS))
            ceiling = float(np.clip(1.5 * q3, *CEILING_LIMITS))
        else:
            q1 = q3 = np.nan
            floor, ceiling = FALLBACK

        sx = sex.get(pid, "")                      
        maxf = MAX_FORMANT.get(sx, MAX_FORMANT_DEFAULT)
        ref = TRACK_REF.get(sx, TRACK_REF_DEFAULT)
        f1max = F1_MAX.get(sx, F1_MAX_DEFAULT)
        ranges.append(dict(patient_id=pid, n_voiced_pass1=int(f1.size), q1_pass1=q1, q3_pass1=q3,
                           pitch_floor=floor, pitch_ceiling=ceiling, sex=sx, max_formant=maxf))

        for seg, s in sounds.items():
            t, f0 = pitch_track(s, floor, ceiling)                       # F0, pass 2
            f0_rows.append(pd.DataFrame(dict(patient_id=pid, segment_index=seg, t=t, f0=f0)))

            fm = formant_track(s, maxf, ref)
            bad = ((fm["F2"] - fm["F1"]) < MIN_F2_F1) | (fm["F1"] > f1max)
            fm.loc[bad, ["F1", "F2", "F3", "F4"]] = np.nan
            fm["rejected"] = bad
            for c in ["F1", "F2", "F3", "F4"]:
                fm[c + "_raw"] = fm[c]
                fm[c] = fm[c].rolling(MEDIAN_WIN, center=True, min_periods=1).median()
            fm.insert(0, "segment_index", seg)
            fm.insert(0, "patient_id", pid)
            fm_rows.append(fm)
        print(f"{pid}: F0 {floor:.0f}-{ceiling:.0f} Hz, formant ceiling {maxf:.0f} Hz ({len(sounds)} segm.)")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    f0 = pd.concat(f0_rows, ignore_index=True)
    fm = pd.concat(fm_rows, ignore_index=True)
    f0.to_csv(OUT_DIR / "f0_praat.csv", index=False, float_format="%.4f")
    fm.to_csv(OUT_DIR / "formants_praat.csv", index=False, float_format="%.2f")
    pd.DataFrame(ranges).to_csv(OUT_DIR / "f0_praat_ranges.csv", index=False, float_format="%.2f")

    seg = f0.groupby(["patient_id", "segment_index"]).f0.agg(["median", lambda v: v.notna().mean()])
    seg.columns = ["f0_median", "voiced_frac"]
    print(f"\nSegments: {len(seg)} | median F0: {seg.f0_median.median():.0f} Hz | "
          f"median fraction of voiced frames: {seg.voiced_frac.median():.0%}")
    print("Frames with a formant value: " +
          ", ".join(f"{c} {fm[c].notna().mean():.0%}" for c in ["F1", "F2", "F3", "F4"]))
    rej = fm.groupby(["patient_id", "segment_index"])["rejected"].mean()
    print(f"Rejected frames: {fm['rejected'].mean():.1%}; "
          f"segments with > 50% rejected: {(rej > 0.5).sum()}, with 100%: {(rej == 1).sum()}")
    met = fm.groupby(["patient_id", "segment_index"])["method"].first().value_counts()
    print("Formant method (segments): " + ", ".join(f"{k} {v}" for k, v in met.items()))
    print(f"Saved: {OUT_DIR / 'f0_praat.csv'}, {OUT_DIR / 'formants_praat.csv'}")


if __name__ == "__main__":
    main()
