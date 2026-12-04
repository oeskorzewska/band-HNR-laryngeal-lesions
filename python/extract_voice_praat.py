"""extract_voice_praat.py - standard voice measures from Praat (parselmouth) for every /a/ segment.

Input : input_data/manifest.csv + input_data/audio/*.wav
        data/interim/f0_praat_ranges.csv  (per-patient F0 range, from python/extract_praat.py)
Output: data/features/praat_voice.csv

Run (from the repository root):  python python/extract_voice_praat.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import parselmouth
from parselmouth.praat import call

ROOT = Path(__file__).resolve().parents[1]
AUDIO_DIR = ROOT / "input_data" / "audio"
MANIFEST = ROOT / "input_data" / "manifest.csv"
RANGES = ROOT / "data" / "interim" / "f0_praat_ranges.csv"
OUT = ROOT / "data" / "features" / "praat_voice.csv"

PER_MIN, PER_MAX, MAX_PER_FACTOR, MAX_AMP_FACTOR = 0.0001, 0.02, 1.3, 1.6


def safe(f):
    try:
        v = float(f())
        return v if np.isfinite(v) else np.nan
    except Exception:
        return np.nan


def measures(snd, floor, ceiling):
    out = {}
    pp = call(snd, "To PointProcess (periodic, cc)", floor, ceiling)
    jp = (0, 0, PER_MIN, PER_MAX, MAX_PER_FACTOR)
    out["jitter_local"] = safe(lambda: call(pp, "Get jitter (local)", *jp))
    out["jitter_rap"] = safe(lambda: call(pp, "Get jitter (rap)", *jp))
    out["jitter_ppq5"] = safe(lambda: call(pp, "Get jitter (ppq5)", *jp))
    sp = jp + (MAX_AMP_FACTOR,)
    for name, cmd in [("shimmer_local", "local"), ("shimmer_localdB", "local_dB"),
                      ("shimmer_apq3", "apq3"), ("shimmer_apq5", "apq5")]:
        out[name] = safe(lambda c=cmd: call([snd, pp], f"Get shimmer ({c})", *sp))

    pcg = call(snd, "To PowerCepstrogram", 60, 0.002, 5000, 50)
    out["CPPS"] = safe(lambda: call(pcg, "Get CPPS", False, 0.02, 0.0005, 60, 330, 0.05,
                                    "Parabolic", 0.001, 0, "Exponential decay", "Robust"))
    return out


def main():
    man = pd.read_csv(MANIFEST)
    man["pid"] = man["patient_id"].str.strip()
    man["patient_num"] = man["pid"].str[1:].astype(int)
    man["file"] = man["file"].map(lambda s: AUDIO_DIR / str(s))
    rng = pd.read_csv(RANGES).set_index("patient_id")

    rows = []
    for r in man.itertuples():
        floor, ceiling = rng.loc[r.pid, "pitch_floor"], rng.loc[r.pid, "pitch_ceiling"]
        snd = parselmouth.Sound(str(r.file)).convert_to_mono()
        snd = snd - snd.values.mean()                       # remove DC
        rows.append(dict(patient_num=r.patient_num, patient_id=r.pid,
                         segment_index=int(r.segment_index), **measures(snd, floor, ceiling)))
    out = pd.DataFrame(rows).sort_values(["patient_num", "segment_index"])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, index=False, float_format="%.6g")

    print(f"Segments: {len(out)}")
    print("Missing (NaN): " + ", ".join(f"{c} {out[c].isna().sum()}" for c in out.columns[3:]))
    print(out.iloc[:, 3:].median().round(4).to_string())
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
