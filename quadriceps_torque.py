#!/usr/bin/env python3
# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = [
#     "numpy==2.5.3",
#     "scipy==1.18.1",
#     "pandas==3.0.5",
#     "matplotlib==3.11.2",
#     "openpyxl==3.1.5",
# ]
# ///
"""
Quadriceps isometric torque analysis
====================================

Finds the stimulation trains in each recording, baseline-corrects the force
channel around each one, and reports the peak torque of each contraction.
Two analyses: maximum isometric torque (3 contractions per file) or
force-frequency (one contraction per stimulation frequency you list).

HOW TO RUN
    Easiest:  Windows: double-click "Quad Torque Analysis.pyw" (needs Python from python.org).
              Mac: double-click run_mac.command (sets up Python and the exact package
              versions above automatically; nothing else needs to be installed).
    Or:       python quad_torque_analysis.py                 -> opens the window
              python quad_torque_analysis.py IN_DIR OUT_DIR   -> no window
              python quad_torque_analysis.py --help           -> all options

INPUT   LabChart text exports (.txt): header lines, then columns
        time / force (V) / stim (V). File names follow a pattern you set, e.g.
        "{subject}{side} train.txt" matches "121L train.txt" (mouse 121, left).
OUTPUT  <input folder name>_processed.xlsx  one row per file ("Check" rows orange, "Failed" red)
        <input folder name>_settings.json   the settings used for this run
        qc_plots/<file>_QC.png              one check figure per file
        (force-frequency: <input folder name>_force_frequency.xlsx, ..._force_frequency_settings.json
         and qc_plots/<file>_FF_QC.png)

Every analysis setting lives in the Settings block just below.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import re
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt, savgol_filter

__version__ = "2.4"

GRAMS_TO_NEWTONS = 0.0098  # N per gram-force (value used by the original notebook)
MAX_TORQUE, FORCE_FREQUENCY = "max_torque", "force_frequency"


# --------------------------------------------------------------------------- #
#  SETTINGS  (defaults reproduce the original notebook's numbers)
# --------------------------------------------------------------------------- #
@dataclass
class Settings:
    # --- rig calibration: volts -> torque ---------------------------------- #
    calibration_g_per_v: float = 170.0   # force transducer calibration (grams per volt)
    lever_arm_m: float = 0.02            # default moment arm (metres)
    moment_arms: dict = field(default_factory=dict)   # measured moment arm per subject, e.g. {"121": 0.021}

    # --- which analysis ----------------------------------------------------- #
    analysis: str = MAX_TORQUE           # MAX_TORQUE or FORCE_FREQUENCY
    frequencies_hz: list = field(default_factory=list)   # force-frequency: frequencies in the order tested
    freq_check_tolerance: float = 0.15   # flag a train whose pulse rate is >15% off the entered frequency

    # --- stimulation detection --------------------------------------------- #
    stim_threshold_v: float = 0.3        # stim channel above this = stimulating
    n_trains: int = 3                    # contractions expected per file (force-frequency: set from the list)
    min_train_gap_s: float = 1.0         # pulses closer than this belong to one train

    # --- analysis window around each train onset --------------------------- #
    pre_stim_s: float = 0.2              # baseline = mean of this window before onset
    window_after_onset_s: float = 0.5    # peak is searched up to this long after onset

    # --- signal conditioning ----------------------------------------------- #
    lowpass_cutoff_hz: float = 55.0     # 4th-order zero-phase Butterworth (see README note)
    lowpass_order: int = 4
    smooth_window_ms: float = 10.1       # Savitzky-Golay window (101 samples at 10 kHz)
    smooth_polyorder: int = 3

    # --- file format -------------------------------------------------------- #
    sampling_rate_hz: float = 0.0        # 0 = read "Interval=" from each file's header
    fallback_sampling_rate_hz: float = 10000.0   # used if the header has no "Interval="
    force_column: int = 1                # 0-based column numbers (column 0 is time)
    stim_column: int = 2
    filename_template: str = "{subject}{side} train.txt"   # see filename_regex(): {subject}, {side}, *
    all_txt_files: bool = False          # True = analyse every .txt, whatever its name

    # --- output ------------------------------------------------------------- #
    save_plots: bool = True

    def volts_to_torque(self, moment_arm_m: float | None = None) -> float:
        """mN*m per volt, for the given moment arm (default moment arm if None)."""
        arm = self.lever_arm_m if moment_arm_m is None else moment_arm_m
        return self.calibration_g_per_v * GRAMS_TO_NEWTONS * arm

    @property
    def is_ff(self) -> bool:
        return self.analysis == FORCE_FREQUENCY


def parse_frequencies(text: str) -> list[float]:
    """'10, 50, 80, 100, 150, 175, 250' -> [10.0, 50.0, 80.0, 100.0, 150.0, 175.0, 250.0]  (commas, semicolons or spaces between)."""
    parts = [p for p in re.split(r"[,;\s]+", text.strip()) if p]
    if not parts:
        raise ValueError("Enter the stimulation frequencies, in the order they were tested, e.g. 10, 50, 80, 100, 150, 175, 250")
    freqs = []
    for part in parts:
        if not _is_number(part.lower().removesuffix("hz")) or float(part.lower().removesuffix("hz")) <= 0:
            raise ValueError(f"'{part}' is not a stimulation frequency - use positive numbers in Hz, separated by commas.")
        freqs.append(float(part.lower().removesuffix("hz")))
    return freqs


DEFAULT_TEMPLATE = "{subject}{side} train.txt"


def filename_regex(template: str) -> re.Pattern:
    """Turn a file-name pattern into a regular expression.
    {subject} = the mouse ID (letters, digits, '-'), {side} = L or R, * = any text.
    Everything else must match exactly (case-insensitive). ".txt" is added if missing."""
    template = template.strip()
    if not template:
        raise ValueError("Enter the file-name pattern, e.g. {subject}{side} train.txt")
    unknown = sorted(set(re.findall(r"\{([^}]*)\}", template)) - {"subject", "side"})
    if unknown:
        raise ValueError(f"Unknown placeholder {{{unknown[0]}}} in the file-name pattern - "
                         "use {subject} for the mouse ID, {side} for L/R and * for any text.")
    for name in ("subject", "side"):
        if template.count("{" + name + "}") > 1:
            raise ValueError(f"{{{name}}} can appear only once in the file-name pattern.")
    if "{subject}" not in template:
        raise ValueError("The file-name pattern needs {subject} where the mouse ID goes, e.g. {subject}{side} train.txt")
    if not template.lower().endswith(".txt"):
        template += ".txt"
    parts = re.split(r"(\{subject\}|\{side\}|\*)", template)
    regex = "".join({"{subject}": r"(?P<subject>[A-Za-z0-9-]+?)", "{side}": r"(?P<side>[LR])",
                     "*": r".*?"}.get(part, re.escape(part)) for part in parts)
    return re.compile(f"^{regex}$", re.IGNORECASE)


def train_labels(s: Settings) -> list[tuple[str, str, str]]:
    """(max column, onset column, plot label) for each analysed train."""
    if not s.is_ff:
        return [(f"Max{i}", f"Onset{i}_s", f"Train {i}") for i in range(1, s.n_trains + 1)]
    out, seen = [], {}
    for f in s.frequencies_hz:
        base = f"{f:g}Hz"
        seen[base] = seen.get(base, 0) + 1
        name = base if seen[base] == 1 else f"{base}_rep{seen[base]}"   # a frequency tested twice
        out.append((f"Max_{name}", f"Onset_{name}_s", f"{f:g} Hz" + ("" if seen[base] == 1 else f" (#{seen[base]})")))
    return out


def subject_key(subject) -> str:
    """'0121' and '121' are the same mouse; other names are matched case-insensitively."""
    text = str(subject).strip()
    return str(int(text)) if text.isdigit() else text.lower()


def parse_moment_arms(text: str) -> dict[str, float]:
    """One mouse per line, 'ID  moment arm in metres' (tab, comma, space or = between)."""
    arms: dict[str, float] = {}
    for n, line in enumerate(text.splitlines(), start=1):
        m = re.match(r"^(.*?)[\t,;=\s]+([^\t,;=\s]+)$", line.strip())
        if not line.strip():
            continue
        if not m or not _is_number(m.group(2)):
            if not arms:      # a heading row such as "Subject, Moment arm"
                continue
            raise ValueError(f"Line {n}: expected 'mouse ID, moment arm in metres' but got '{line.strip()}'.")
        value = float(m.group(2))
        if not 0 < value < 1:
            raise ValueError(f"Line {n}: moment arm {value:g} is not plausible - enter it in metres (e.g. 0.02).")
        arms[subject_key(m.group(1))] = value
    return arms


SERIES_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
INK, INK_2, GRID = "#191919", "#666666", "#e6e6e6"

def csv_columns(s: Settings) -> list[str]:
    """Max torque: first seven columns are the same as the original notebook's summary table.
    Force-frequency: one Max column per frequency, no Mean/CV (they mean nothing across frequencies)."""
    labels = train_labels(s)
    stats = [] if s.is_ff else ["Mean", "CV_pct"]
    return (["Subject", "Side"] + [m for m, _o, _l in labels] + ["Status", "ErrorMessage"] + stats
            + ["Units", "MomentArm_m"] + [o for _m, o, _l in labels]
            + ["TrainsDetected", "SamplingRate_Hz", "Notes", "File"])


# --------------------------------------------------------------------------- #
#  READING A RECORDING
# --------------------------------------------------------------------------- #
def _is_number(text: str) -> bool:
    try:
        float(text)
        return True
    except ValueError:
        return False


def sniff_header(path: Path, s: Settings, max_lines: int = 60) -> tuple[int, float | None, int]:
    """Return (header lines, sampling rate from an 'Interval=' line or None,
    number of tab-separated data columns or 0 if the file is not tab-delimited)."""
    need = max(s.force_column, s.stim_column) + 1
    fs = None
    with open(path, "r", errors="replace") as fh:
        for i in range(max_lines):
            line = fh.readline()
            if not line:
                break
            m = re.match(r"\s*Interval\s*=\s*([0-9.eE+-]+)\s*(ms|us|s)?", line, re.I)
            if m and _is_number(m.group(1)) and float(m.group(1)) > 0:
                scale = {"ms": 1e-3, "us": 1e-6}.get((m.group(2) or "s").lower(), 1.0)
                fs = round(1.0 / (float(m.group(1)) * scale), 6)
            parts = line.split()
            if (len(parts) >= need and not parts[0].endswith("=")
                    and _is_number(parts[s.force_column]) and _is_number(parts[s.stim_column])):
                n_numeric = next((j for j, tok in enumerate(parts) if not _is_number(tok)), len(parts))
                return i, fs, (n_numeric if "\t" in line else 0)
    raise ValueError(f"No numeric data found in the first {max_lines} lines - "
                     "is this a LabChart text export with time/force/stim columns?")


def read_recording(path: Path, s: Settings) -> tuple[np.ndarray, np.ndarray, float, list[str]]:
    """Load force and stim (volts). Tolerates comment columns and repeated block headers."""
    notes: list[str] = []
    n_header, fs_header, n_cols = sniff_header(path, s)
    cols = [s.force_column, s.stim_column]
    common = dict(header=None, skiprows=n_header, engine="c", encoding_errors="replace")
    if n_cols:  # tab-delimited (LabChart): one extra column, which holds any user comments
        common.update(sep="\t", names=list(range(n_cols + 1)))
        dtypes = {c: np.float64 for c in cols} | {n_cols: str}
    else:
        common.update(sep=r"\s+", usecols=cols)
        dtypes = np.float64
    try:  # fast path: straight to float64
        df = pd.read_csv(path, dtype=dtypes, **common)
    except (ValueError, TypeError):  # text in the middle of the file (e.g. a 2nd block header)
        df = pd.read_csv(path, dtype=str, **common)
        df[cols] = df[cols].apply(pd.to_numeric, errors="coerce")
    force = df[s.force_column].to_numpy()
    stim = df[s.stim_column].to_numpy()
    ok = np.isfinite(force) & np.isfinite(stim)
    comments = df[n_cols][ok & df[n_cols].notna().to_numpy()] if n_cols else {}
    if not ok.all():
        notes.append(f"{int((~ok).sum())} non-numeric rows ignored")
        force, stim = force[ok], stim[ok]

    if s.sampling_rate_hz > 0:
        fs = float(s.sampling_rate_hz)
        if fs_header and abs(fs_header - fs) > 1e-6 * fs:
            notes.append(f"file header says {fs_header:g} Hz but {fs:g} Hz was set")
    elif fs_header:
        fs = fs_header
    else:
        fs = float(s.fallback_sampling_rate_hz)
        notes.append(f"no sampling rate in header; assumed {fs:g} Hz")
    for row, text in comments.items():  # user comments typed into LabChart
        if str(text).strip():
            notes.append(f"comment at {row / fs:.1f} s: {str(text).strip()}")
    return force, stim, fs, notes


# --------------------------------------------------------------------------- #
#  ANALYSIS
# --------------------------------------------------------------------------- #
def detect_train_onsets(stim: np.ndarray, threshold: float, min_gap_samples: float) -> list[int]:
    """Sample index of the start of every stimulation train (all of them)."""
    above = stim > threshold
    rising = np.flatnonzero(above[1:] & ~above[:-1])
    onsets: list[int] = []
    last = -np.inf
    for idx in rising:
        if idx - last >= min_gap_samples:
            onsets.append(int(idx))
            last = idx
    return onsets


def analyze_recording(force: np.ndarray, stim: np.ndarray, fs: float, s: Settings,
                      moment_arm_m: float | None = None) -> dict:
    """Peak baseline-corrected torque (mN*m) for each of the first `n_trains` stimulation trains."""
    notes: list[str] = []
    check = False
    n = len(force)
    all_onsets = detect_train_onsets(stim, s.stim_threshold_v, s.min_train_gap_s * fs)
    if len(all_onsets) < s.n_trains:
        raise ValueError(f"Found {len(all_onsets)} stimulation train(s), expected {s.n_trains} "
                         f"(stim threshold {s.stim_threshold_v:g} V)")
    if len(all_onsets) > s.n_trains:
        notes.append(f"{len(all_onsets)} trains detected, first {s.n_trains} analysed")
        check = True
    onsets = all_onsets[:s.n_trains]

    pre = int(round(s.pre_stim_s * fs))
    post = int(round(s.window_after_onset_s * fs))
    win = int(round(s.smooth_window_ms * 1e-3 * fs))
    win = max(win + (win % 2 == 0), s.smooth_polyorder + 1 + (s.smooth_polyorder % 2))  # odd, > polyorder

    nyquist = 0.5 * fs
    use_lowpass = 0 < s.lowpass_cutoff_hz < 0.95 * nyquist
    if use_lowpass:
        b, a = butter(s.lowpass_order, s.lowpass_cutoff_hz / nyquist, btype="low")
        # The filter only needs the samples near each window; this much padding makes the
        # result indistinguishable from filtering the whole recording.
        pad = int(max(0.5, 10.0 / s.lowpass_cutoff_hz) * fs)
    else:
        pad = 0
        notes.append("low-pass filter skipped (cutoff outside 0-Nyquist)")

    factor = s.volts_to_torque(moment_arm_m)
    traces, maxima, peak_times = [], [], []
    for k, onset in enumerate(onsets, start=1):
        start, end = max(0, onset - pre), min(n, onset + post)
        lo, hi = max(0, start - pad), min(n, end + pad)
        chunk = force[lo:hi]
        if use_lowpass:
            chunk = filtfilt(b, a, chunk)
        segment = chunk[start - lo:end - lo]
        if len(segment) < win:
            raise ValueError(f"Train {k} is too close to the end of the recording to analyse")
        smoothed = savgol_filter(segment, window_length=win, polyorder=s.smooth_polyorder)
        baseline = np.mean(smoothed[:pre])
        torque = (smoothed - baseline) * factor
        i_peak = int(np.argmax(torque))

        if onset - pre < 0:
            notes.append(f"train {k} starts <{s.pre_stim_s:g} s into the file: baseline unreliable")
            check = True
        if onset + post > n:
            notes.append(f"train {k} window cut short by end of file")
            check = True
        elif i_peak >= len(torque) - max(2, int(0.005 * fs)):
            notes.append(f"train {k} peak is at the end of the analysis window")

        traces.append(((np.arange(len(torque)) + start - onset) / fs, torque))
        maxima.append(float(torque[i_peak]))
        peak_times.append((i_peak + start - onset) / fs)

    pulse_rates: list[float | None] = []
    if s.is_ff:  # compare each train's pulse rate on the stim channel with the frequency entered for it
        above = stim > s.stim_threshold_v
        edges = np.flatnonzero(above[1:] & ~above[:-1])
        bounds = all_onsets[1:len(onsets) + 1] + [n] * (len(onsets) + 1 - len(all_onsets[1:len(onsets) + 1]))
        for k, (onset, stop, label) in enumerate(zip(onsets, bounds, train_labels(s)), start=1):
            pulses = edges[(edges >= onset) & (edges < stop)]
            rate = fs / float(np.median(np.diff(pulses))) if len(pulses) >= 2 else None
            pulse_rates.append(rate)
            expected = s.frequencies_hz[k - 1]
            if rate is None:
                if expected * s.window_after_onset_s >= 3:   # several pulses expected but only one seen
                    notes.append(f"train {k} ({label[2]}): only one stim pulse seen, entered {expected:g} Hz")
                    check = True
            elif abs(rate - expected) > s.freq_check_tolerance * expected:
                notes.append(f"train {k} ({label[2]}): stim pulses at ~{rate:.3g} Hz, entered {expected:g} Hz")
                check = True

    return {"maxima": maxima, "peak_times": peak_times, "traces": traces,
            "onsets": onsets, "n_detected": len(all_onsets), "fs": fs, "factor": factor,
            "pulse_rates": pulse_rates, "notes": notes, "check": check}


# --------------------------------------------------------------------------- #
#  QC FIGURE (one per file)
# --------------------------------------------------------------------------- #
def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#b3b3b3")
    ax.tick_params(colors=INK_2, labelsize=8.5, length=3)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _envelope(y: np.ndarray, fs: float, bins: int = 3000):
    """Min/max envelope so a multi-million-sample trace plots fast without losing pulses."""
    if len(y) <= 2 * bins:
        return np.arange(len(y)) / fs, y
    step = len(y) // bins
    trimmed = y[:step * bins].reshape(bins, step)
    t = (np.arange(bins) * step + step / 2) / fs
    return np.repeat(t, 2), np.column_stack((trimmed.min(1), trimmed.max(1))).ravel()


def save_qc_figure(png_path: Path, title: str, stim: np.ndarray, res: dict, s: Settings) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fs, onsets, k = res["fs"], res["onsets"], len(res["onsets"])
    colors = [SERIES_COLORS[i % len(SERIES_COLORS)] for i in range(k)]
    fig = Figure(figsize=(10, 9), dpi=110, facecolor="white")
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(3, k, height_ratios=[1, 1, 1.9], hspace=0.55, wspace=0.28,
                          left=0.08, right=0.97, top=0.89, bottom=0.08)
    fig.suptitle(title, x=0.08, y=0.975, ha="left", fontsize=13, fontweight="bold", color=INK)

    # 1. whole stim channel with detected onsets
    ax = fig.add_subplot(gs[0, :])
    _style(ax)
    t, y = _envelope(stim, fs)
    ax.plot(t, y, color=INK_2, linewidth=0.8)
    ax.axhline(s.stim_threshold_v, color="#b3b3b3", linewidth=0.8, linestyle=":")
    for i, onset in enumerate(onsets):
        ax.axvline(onset / fs, color=colors[i], linewidth=2, linestyle="--")
        ax.annotate(str(i + 1), (onset / fs, 1.0), xycoords=("data", "axes fraction"),
                    xytext=(0, 3), textcoords="offset points", ha="center", va="bottom",
                    fontsize=9, fontweight="bold", color=INK)
    ax.set_title(f"Stimulus channel - {res['n_detected']} train(s) detected "
                 f"(dotted line = {s.stim_threshold_v:g} V threshold)",
                 loc="left", fontsize=10, color=INK, pad=14)
    ax.set_xlabel("Time in recording (s)", fontsize=9, color=INK_2)
    ax.set_ylabel("Stim (V)", fontsize=9, color=INK_2)
    ax.set_xlim(0, len(stim) / fs)

    # 2. zoom on each onset; shaded band = the window the peak is taken from
    half = int(0.5 * fs)
    for i, onset in enumerate(onsets):
        ax = fig.add_subplot(gs[1, i])
        _style(ax)
        lo, hi = max(0, onset - half), min(len(stim), onset + half)
        ax.axvspan(0, s.window_after_onset_s, color="#f2f2f2", linewidth=0)
        ax.plot((np.arange(lo, hi) - onset) / fs, stim[lo:hi], color=INK_2, linewidth=0.8)
        ax.axvline(0, color=colors[i], linewidth=2, linestyle="--")
        ax.set_title(f"Train {i + 1} - onset at {onset / fs:.2f} s", loc="left", fontsize=9.5, color=INK)
        ax.set_xlabel("Time from onset (s)", fontsize=9, color=INK_2)
        if i == 0:
            ax.set_ylabel("Stim (V)", fontsize=9, color=INK_2)

    # 3. the contractions, overlaid
    ax = fig.add_subplot(gs[2, :])
    _style(ax)
    ax.axvspan(-s.pre_stim_s, 0, color="#f2f2f2", linewidth=0)
    ax.axvline(0, color="#b3b3b3", linewidth=1)
    for i, ((tt, torque), peak, t_peak) in enumerate(zip(res["traces"], res["maxima"], res["peak_times"])):
        ax.plot(tt, torque, color=colors[i], linewidth=2, label=f"Train {i + 1}:  {peak:.4g} mN·m")
        ax.plot([t_peak], [peak], marker="o", markersize=8, color=colors[i],
                markeredgecolor="white", markeredgewidth=2, linestyle="none")
    ax.annotate("baseline window", (-s.pre_stim_s / 2, 0.5), xycoords=("data", "axes fraction"),
                ha="center", fontsize=8.5, color=INK_2)
    ax.set_title("Baseline-corrected torque (dots = reported maxima)", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("Time from stimulation onset (s)", fontsize=9, color=INK_2)
    ax.set_ylabel("Torque (mN·m)", fontsize=9, color=INK_2)
    ax.set_xlim(-s.pre_stim_s, s.window_after_onset_s)
    legend = ax.legend(loc="upper left", frameon=False, fontsize=9.5)
    for text in legend.get_texts():
        text.set_color(INK)

    footer = (f"{fs:g} Hz  |  low-pass {s.lowpass_cutoff_hz:g} Hz  |  smoothing {s.smooth_window_ms:g} ms  |  "
              f"{res['factor']:.5g} mN·m per V  |  quad_torque_analysis v{__version__}")
    if res["notes"]:
        footer = "Notes: " + "; ".join(res["notes"]) + "\n" + footer
    fig.text(0.08, 0.012, footer, fontsize=7.5, color=INK_2, va="bottom")
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path)


def _frequency_colors(freqs: list[float]) -> list[str]:
    """Sequential blue ramp: low frequency = light, high frequency = dark (same frequency, same colour)."""
    stops = np.array([[0x8f, 0xbd, 0xf2], [0x25, 0x7d, 0xe0], [0x0a, 0x2c, 0x5e]], dtype=float)
    unique = sorted(set(freqs))
    pos = {f: (unique.index(f) / (len(unique) - 1) if len(unique) > 1 else 1.0) for f in unique}
    out = []
    for f in freqs:
        x = pos[f] * 2
        i = min(int(x), 1)
        rgb = stops[i] + (stops[i + 1] - stops[i]) * (x - i)
        out.append("#%02x%02x%02x" % tuple(int(round(v)) for v in rgb))
    return out


def save_ff_figure(png_path: Path, title: str, stim: np.ndarray, res: dict, s: Settings) -> None:
    """Force-frequency check figure: stim channel with every detected train, all torque curves
    overlaid, and peak torque against frequency."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fs, onsets = res["fs"], res["onsets"]
    labels = [lab for _m, _o, lab in train_labels(s)]
    freqs = s.frequencies_hz[:len(onsets)]
    colors = _frequency_colors(freqs)
    fig = Figure(figsize=(11, 8.5), dpi=110, facecolor="white")
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.9], hspace=0.42, wspace=0.32,
                          left=0.07, right=0.97, top=0.88, bottom=0.11)
    fig.suptitle(f"{title}  -  force-frequency", x=0.07, y=0.975, ha="left",
                 fontsize=13, fontweight="bold", color=INK)

    # 1. stim channel (channel 2) with each detected train labelled by its frequency
    ax = fig.add_subplot(gs[0, :])
    _style(ax)
    t, y = _envelope(stim, fs)
    ax.plot(t, y, color=INK_2, linewidth=0.8)
    ax.axhline(s.stim_threshold_v, color="#b3b3b3", linewidth=0.8, linestyle=":")
    for onset, color, f in zip(onsets, colors, freqs):
        ax.axvline(onset / fs, color=color, linewidth=2, linestyle="--")
        ax.annotate(f"{f:g}", (onset / fs, 1.0), xycoords=("data", "axes fraction"),
                    xytext=(0, 3), textcoords="offset points", ha="center", va="bottom",
                    fontsize=8.5, fontweight="bold", color=INK)
    ax.set_title(f"Stimulus channel - {res['n_detected']} train(s) detected, {len(onsets)} expected; "
                 f"numbers = frequency entered (Hz); dotted line = {s.stim_threshold_v:g} V threshold",
                 loc="left", fontsize=10, color=INK, pad=16)
    ax.set_xlabel("Time in recording (s)", fontsize=9, color=INK_2)
    ax.set_ylabel("Stim (V)", fontsize=9, color=INK_2)
    ax.set_xlim(0, len(stim) / fs)

    # 2. every torque curve (channel 1), overlaid
    ax = fig.add_subplot(gs[1, :2])
    _style(ax)
    ax.axvspan(-s.pre_stim_s, 0, color="#f2f2f2", linewidth=0)
    ax.axvline(0, color="#b3b3b3", linewidth=1)
    for (tt, torque), peak, t_peak, color, label in zip(res["traces"], res["maxima"], res["peak_times"], colors, labels):
        ax.plot(tt, torque, color=color, linewidth=2, label=f"{label}:  {peak:.4g}")
        ax.plot([t_peak], [peak], marker="o", markersize=8, color=color,
                markeredgecolor="white", markeredgewidth=2, linestyle="none")
    ax.annotate("baseline\nwindow", (-s.pre_stim_s / 2, 0.5), xycoords=("data", "axes fraction"),
                ha="center", fontsize=8.5, color=INK_2)
    ax.set_title("Baseline-corrected torque (dots = reported maxima)", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("Time from stimulation onset (s)", fontsize=9, color=INK_2)
    ax.set_ylabel("Torque (mN·m)", fontsize=9, color=INK_2)
    ax.set_xlim(-s.pre_stim_s, s.window_after_onset_s)
    lo_y, hi_y = ax.get_ylim()
    rows = -(-len(labels) // 4)
    ax.set_ylim(lo_y, hi_y + (hi_y - lo_y) * (0.12 + 0.09 * rows))   # headroom for the legend
    legend = ax.legend(loc="upper right", frameon=False, fontsize=8.5,
                       ncol=min(4, len(labels)), columnspacing=1.0, handlelength=1.4,
                       title="Peak torque (mN·m)", title_fontsize=8.5, alignment="left")
    for text in legend.get_texts():
        text.set_color(INK)

    # 3. force-frequency curve
    ax = fig.add_subplot(gs[1, 2])
    _style(ax)
    order = np.argsort(freqs, kind="stable")
    ax.plot(np.array(freqs)[order], np.array(res["maxima"])[order], color="#b3b3b3", linewidth=2, zorder=1)
    ax.scatter(freqs, res["maxima"], s=64, c=colors, edgecolors="white", linewidths=2, zorder=2)
    ax.set_title("Peak torque vs frequency", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("Stimulation frequency (Hz)", fontsize=9, color=INK_2)
    ax.set_ylabel("Peak torque (mN·m)", fontsize=9, color=INK_2)
    ax.set_ylim(bottom=min(0.0, min(res["maxima"]) * 1.1))

    footer = (f"{fs:g} Hz  |  low-pass {s.lowpass_cutoff_hz:g} Hz  |  smoothing {s.smooth_window_ms:g} ms  |  "
              f"{res['factor']:.5g} mN·m per V  |  quad_torque_analysis v{__version__}")
    if res["notes"]:
        footer = "Notes: " + "; ".join(res["notes"]) + "\n" + footer
    fig.text(0.07, 0.012, footer, fontsize=7.5, color=INK_2, va="bottom", wrap=True)
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path)


# --------------------------------------------------------------------------- #
#  BATCH RUN
# --------------------------------------------------------------------------- #
def find_recordings(input_dir: Path, s: Settings) -> tuple[list[tuple[Path, str, str]], list[Path]]:
    """Return ([(path, subject, side)], [.txt files skipped because of their name])."""
    pattern = filename_regex(s.filename_template)
    matched, skipped = [], []
    for root, _dirs, files in os.walk(input_dir):
        for name in files:
            if not name.lower().endswith(".txt"):
                continue
            path = Path(root) / name
            m = pattern.match(name)
            if m:
                matched.append((path, m.group("subject"), (m.groupdict().get("side") or "").upper()))
            elif s.all_txt_files:
                matched.append((path, path.stem, ""))
            else:
                skipped.append(path)

    def sort_key(item):
        path, subject, side = item
        return (0, int(subject), side, str(path)) if subject.isdigit() else (1, 0, subject.lower(), str(path))

    return sorted(matched, key=sort_key), sorted(skipped)


def process_one(path: Path, subject: str, side: str, input_dir: Path, output_dir: Path, s: Settings) -> dict:
    """Analyse one file; never raises - problems are reported in the returned row."""
    rel = path.relative_to(input_dir)
    row = {c: "" for c in csv_columns(s)}
    arm = {subject_key(k): v for k, v in s.moment_arms.items()}.get(subject_key(subject), s.lever_arm_m)
    row.update(Subject=subject, Side=side, File=str(rel), Units="mN*m", MomentArm_m=arm)
    try:
        force, stim, fs, read_notes = read_recording(path, s)
        res = analyze_recording(force, stim, fs, s, arm)
        res["notes"] = read_notes + res["notes"]
        mx = res["maxima"]
        for (max_col, onset_col, _label), value, onset in zip(train_labels(s), mx, res["onsets"]):
            row[max_col] = value
            row[onset_col] = round((onset + 1) / fs, 4)
        if not s.is_ff:
            mean = float(np.mean(mx))
            row.update(Mean=mean, CV_pct=round(100 * float(np.std(mx, ddof=1)) / mean, 2) if len(mx) > 1 and mean else "")
        row.update(TrainsDetected=res["n_detected"], SamplingRate_Hz=fs,
                   Notes="; ".join(res["notes"]), Status="Check" if res["check"] else "Success")
        if s.save_plots:
            plots = output_dir / "qc_plots" / rel.parent
            if s.is_ff:
                save_ff_figure(plots / f"{path.stem}_FF_QC.png", str(rel), stim, res, s)
            else:
                save_qc_figure(plots / f"{path.stem}_QC.png", str(rel), stim, res, s)
    except Exception as exc:  # keep going with the other files
        row.update(Status="Failed", ErrorMessage=" ".join(str(exc).split()) or type(exc).__name__)
    return row


def write_summary(path: Path, rows: list[dict]) -> Path:
    """Write the table as .xlsx with 'Check' rows light orange and 'Failed' rows light red (.csv if openpyxl
    is missing). If the file is open in Excel (Windows locks it), save under a new name."""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        Workbook = None
        path = path.with_suffix(".csv")
    cols = list(rows[0])
    for candidate in (path, path.with_name(f"{path.stem}_{datetime.now():%Y%m%d_%H%M%S}{path.suffix}")):
        try:
            if Workbook is None:
                with open(candidate, "w", newline="", encoding="utf-8-sig") as fh:
                    writer = csv.DictWriter(fh, fieldnames=cols)
                    writer.writeheader()
                    writer.writerows(rows)
                return candidate
            wb = Workbook()
            ws = wb.active
            ws.title = "Summary"
            ws.append(cols)
            fills = {"Check": PatternFill("solid", fgColor="FFD9B3"),    # light orange
                     "Failed": PatternFill("solid", fgColor="FFC7CE")}   # light red
            for row in rows:
                ws.append([int(v) if c == "Subject" and str(v).isdigit() else (None if v == "" else v)
                           for c, v in row.items()])
                if row["Status"] in fills:
                    for i in range(1, len(cols) + 1):
                        ws.cell(ws.max_row, i).fill = fills[row["Status"]]
            for cell in ws[1]:
                cell.font = Font(bold=True)
            ws.freeze_panes = "A2"
            for name, width in (("ErrorMessage", 40), ("Notes", 70), ("File", 28)):
                ws.column_dimensions[ws.cell(1, cols.index(name) + 1).column_letter].width = width
            wb.save(candidate)
            return candidate
        except PermissionError:
            continue
    raise PermissionError(f"Could not write {path} - is it open in another program?")


def run_batch(input_dir, output_dir, settings: Settings | None = None,
              log=print, progress=None, should_stop=None) -> dict:
    """Analyse every recording under input_dir. Returns {'rows', 'summary_path', ...}."""
    s = settings or Settings()
    if s.is_ff:
        if not s.frequencies_hz:
            raise ValueError("Force-frequency analysis needs the list of stimulation frequencies.")
        s = replace(s, n_trains=len(s.frequencies_hz))
    input_dir, output_dir = Path(input_dir).expanduser().resolve(), Path(output_dir).expanduser().resolve()
    if not input_dir.is_dir():
        raise FileNotFoundError(f"Input folder not found: {input_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)

    recordings, skipped = find_recordings(input_dir, s)
    log(f"Input:  {input_dir}")
    log(f"Output: {output_dir}")
    if s.is_ff:
        log(f"Analysis: force-frequency, {s.n_trains} stimulations per file at "
            f"{', '.join(f'{f:g}' for f in s.frequencies_hz)} Hz (in that order)")
    else:
        log(f"Analysis: maximum isometric torque, {s.n_trains} contractions per file")
    log(f"Volts -> torque: {s.calibration_g_per_v:g} g/V x {GRAMS_TO_NEWTONS} N/g x moment arm "
        f"= {s.volts_to_torque():.5g} mN*m per V at the default moment arm ({s.lever_arm_m:g} m)")
    if s.moment_arms:
        found = {subject_key(subject) for _p, subject, _s in recordings}
        unused = sorted(k for k in map(subject_key, s.moment_arms) if k not in found)
        log(f"Measured moment arms entered for {len(s.moment_arms)} mouse/mice; all others use the default."
            + (f" No recording found for: {', '.join(unused)}" if unused else ""))
    if skipped:
        log(f"Skipped {len(skipped)} .txt file(s) whose names don't match '{s.filename_template}': "
            + ", ".join(p.name for p in skipped[:8]) + (" ..." if len(skipped) > 8 else ""))
    if not recordings:
        log(f"No recordings found. Expected names matching '{s.filename_template}' "
            "(or tick 'Analyse every .txt file').")
        return {"rows": [], "summary_path": None, "n_ok": 0, "n_check": 0, "n_failed": 0}
    log(f"File-name pattern: {s.filename_template}")
    log(f"Found {len(recordings)} recording(s).\n")

    rows: list[dict] = []
    t0 = time.perf_counter()
    stem = f"{input_dir.name}_force_frequency" if s.is_ff else input_dir.name
    summary_path = output_dir / f"{input_dir.name}_{'force_frequency' if s.is_ff else 'processed'}.xlsx"
    try:
        for i, (path, subject, side) in enumerate(recordings, start=1):
            if should_stop and should_stop():
                log("Stopped by user.")
                break
            row = process_one(path, subject, side, input_dir, output_dir, s)
            rows.append(row)
            if row["Status"] == "Failed":
                log(f"[{i}/{len(recordings)}] {row['File']}:  FAILED - {row['ErrorMessage']}")
            else:
                values = "  ".join(f"{row[m]:.4g}" for m, _o, _l in train_labels(s))
                flag = "  <- CHECK" if row["Status"] == "Check" else ""
                note = f"   ({row['Notes']})" if row["Notes"] else ""
                arm = "" if row["MomentArm_m"] == s.lever_arm_m else f"  [moment arm {row['MomentArm_m']:g} m]"
                log(f"[{i}/{len(recordings)}] {row['File']}:  {values} mN*m{arm}{flag}{note}")
            if progress:
                progress(i, len(recordings))
    finally:
        if rows:
            summary_path = write_summary(summary_path, rows)
            meta = {"script_version": __version__, "run_at": datetime.now().isoformat(timespec="seconds"),
                    "input_folder": str(input_dir), "settings": asdict(s),
                    "volts_to_torque_mNm_per_V_at_default_moment_arm": s.volts_to_torque(),
                    "python": platform.python_version(), "numpy": np.__version__,
                    "pandas": pd.__version__, "scipy": __import__("scipy").__version__}
            (output_dir / f"{stem}_settings.json").write_text(json.dumps(meta, indent=2))

    n_failed = sum(r["Status"] == "Failed" for r in rows)
    n_check = sum(r["Status"] == "Check" for r in rows)
    n_ok = len(rows) - n_failed - n_check
    log(f"\nDone in {time.perf_counter() - t0:.1f} s:  {n_ok} OK,  {n_check} to check,  {n_failed} failed.")
    log(f"Summary table: {summary_path}")
    if s.save_plots:
        log(f"Check figures: {output_dir / 'qc_plots'}")
    return {"rows": rows, "summary_path": summary_path, "n_ok": n_ok, "n_check": n_check, "n_failed": n_failed}


# --------------------------------------------------------------------------- #
#  WINDOW (GUI)
# --------------------------------------------------------------------------- #
PREFS_FILE = Path.home() / ".quad_torque_analysis.json"


def _load_prefs() -> dict:
    try:
        return json.loads(PREFS_FILE.read_text())
    except Exception:
        return {}


def _open_folder(path: Path) -> None:
    try:
        if sys.platform.startswith("win"):
            os.startfile(path)  # type: ignore[attr-defined]
        else:
            subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(path)])
    except Exception:
        pass


def launch_gui() -> None:
    import queue
    import threading
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk

    prefs, defaults = _load_prefs(), Settings()
    root = tk.Tk()
    root.title(f"Quadriceps isometric torque analysis  (v{__version__})")
    root.minsize(760, 700)
    frame = ttk.Frame(root, padding=14)
    frame.pack(fill="both", expand=True)
    frame.columnconfigure(1, weight=1)

    name_var = tk.StringVar(value=prefs.get("filename_template", DEFAULT_TEMPLATE))
    in_var = tk.StringVar(value=prefs.get("input_dir", ""))
    out_var = tk.StringVar(value=prefs.get("output_dir", ""))
    cal_var = tk.StringVar(value=str(prefs.get("calibration_g_per_v", defaults.calibration_g_per_v)))
    arm_var = tk.StringVar(value=str(prefs.get("lever_arm_m", defaults.lever_arm_m)))
    thr_var = tk.StringVar(value=str(prefs.get("stim_threshold_v", defaults.stim_threshold_v)))
    fs_var = tk.StringVar(value=str(prefs.get("sampling_rate", "auto")))
    all_var = tk.BooleanVar(value=bool(prefs.get("all_txt_files", False)))
    mode_var = tk.StringVar(value=prefs.get("analysis", MAX_TORQUE))
    freqs_var = tk.StringVar(value=prefs.get("frequencies", "10, 50, 80, 100, 150, 175, 250"))
    # measured moment arms belong to one set of mice, so they are only remembered for that folder
    arms = {"folder": prefs.get("moment_arms_folder", ""), "values": dict(prefs.get("moment_arms", {}))}
    arms_var = tk.StringVar()

    def current_arms() -> dict:
        return arms["values"] if arms["folder"] == in_var.get() else {}

    def refresh_arms_label(*_):
        n = len(current_arms())
        arms_var.set(f"{n} mouse/mice with a measured moment arm" if n else "all mice use the default moment arm")

    def edit_arms():
        try:
            default = float(arm_var.get())
        except ValueError:
            messagebox.showerror("Check the settings", "Default moment arm must be a number.")
            return
        if not os.path.isdir(in_var.get()):
            messagebox.showerror("Choose a folder first", "Choose the folder with the recordings first, "
                                 "so the mice in it can be listed.")
            return
        try:
            found, _skipped = find_recordings(Path(in_var.get()), Settings(
                all_txt_files=all_var.get(), filename_template=name_var.get()))
        except ValueError as exc:
            messagebox.showerror("Check the file-name pattern", str(exc))
            return
        subjects = list(dict.fromkeys(subject for _p, subject, _s in found))
        known = current_arms()
        win = tk.Toplevel(root)
        win.title("Moment arm for each mouse")
        win.transient(root)
        ttk.Label(win, padding=10, justify="left", text=(
            "One mouse per line:  ID, then its measured moment arm in metres.\n"
            "Edit the numbers, or paste two columns copied from Excel.\n"
            f"Mice left at {default:g} (or not listed) use the default.")).pack(anchor="w")
        box_ = tk.Text(win, width=36, height=min(max(len(subjects), 6), 24), font=("Courier", 11))
        box_.pack(fill="both", expand=True, padx=10)
        box_.insert("1.0", "\n".join(f"{sub}\t{known.get(subject_key(sub), default):g}" for sub in subjects))

        def save():
            try:
                entered = parse_moment_arms(box_.get("1.0", "end"))
            except ValueError as exc:
                messagebox.showerror("Check the moment arms", str(exc), parent=win)
                return
            arms["folder"] = in_var.get()
            arms["values"] = {k: v for k, v in entered.items() if v != default}
            refresh_arms_label()
            win.destroy()

        row_ = ttk.Frame(win, padding=10)
        row_.pack(fill="x")
        ttk.Button(row_, text="Save", command=save).pack(side="right")
        ttk.Button(row_, text="Cancel", command=win.destroy).pack(side="right", padx=8)

    in_var.trace_add("write", refresh_arms_label)
    refresh_arms_label()

    def browse(var, title, suggest_output=False):
        start = var.get() if os.path.isdir(var.get()) else (os.path.dirname(var.get()) or None)
        chosen = filedialog.askdirectory(title=title, initialdir=start)
        if chosen:
            var.set(chosen)
            if suggest_output and not out_var.get():
                out_var.set(os.path.join(chosen, "torque_analysis_results"))

    name_box = ttk.LabelFrame(frame, text="1.  File names", padding=10)
    name_box.grid(row=0, column=0, columnspan=3, sticky="ew", pady=(0, 10))
    name_box.columnconfigure(1, weight=1)
    ttk.Label(name_box, text="Recording files are named like:").grid(row=0, column=0, sticky="w", padx=(0, 8))
    ttk.Entry(name_box, textvariable=name_var).grid(row=0, column=1, sticky="ew")
    ttk.Button(name_box, text="Default", command=lambda: name_var.set(DEFAULT_TEMPLATE)
               ).grid(row=0, column=2, padx=(8, 0))
    ttk.Label(name_box, foreground="#666666", text=(
        "{subject} = mouse ID     {side} = L or R (optional)     * = any text     "
        "e.g.  {subject}{side} train.txt   or   FF_{subject}_{side}_*.txt")
              ).grid(row=1, column=0, columnspan=3, sticky="w", pady=(4, 0))
    name_status = ttk.Label(name_box)
    name_status.grid(row=2, column=0, columnspan=3, sticky="w", pady=(4, 0))

    def refresh_names(*_):
        """Live check of the pattern against the chosen recordings folder."""
        try:
            filename_regex(name_var.get())
        except ValueError as exc:
            name_status.configure(text=str(exc), foreground="#c0392b")
            return
        folder = in_var.get()
        if not os.path.isdir(folder):
            name_status.configure(text="Choose the recordings folder to see which files match.", foreground="#666666")
            return
        found, skipped = find_recordings(Path(folder), Settings(filename_template=name_var.get()))
        if not found:
            name_status.configure(foreground="#c0392b", text=(
                f"No files in the folder match this pattern ({len(skipped)} other .txt file(s))."
                + (f"  e.g. '{skipped[0].name}'" if skipped else "")))
            return
        path, subject, side = found[0]
        example = f"e.g. '{path.name}' -> mouse {subject}" + (f", side {side}" if side else "")
        name_status.configure(foreground="#1e7b34", text=(
            f"{len(found)} file(s) match, {len(skipped)} other .txt file(s) skipped.   {example}"))

    name_var.trace_add("write", refresh_names)
    in_var.trace_add("write", refresh_names)

    ttk.Label(frame, text="2.  Folder with the recordings (.txt)").grid(row=1, column=0, sticky="w", pady=3)
    ttk.Entry(frame, textvariable=in_var).grid(row=1, column=1, sticky="ew", padx=8)
    ttk.Button(frame, text="Browse...", command=lambda: browse(in_var, "Folder with the recordings", True)
               ).grid(row=1, column=2)
    ttk.Label(frame, text="3.  Folder to save results in").grid(row=2, column=0, sticky="w", pady=3)
    ttk.Entry(frame, textvariable=out_var).grid(row=2, column=1, sticky="ew", padx=8)
    ttk.Button(frame, text="Browse...", command=lambda: browse(out_var, "Folder to save results in")
               ).grid(row=2, column=2)

    mode_box = ttk.LabelFrame(frame, text="4.  Analysis", padding=10)
    mode_box.grid(row=3, column=0, columnspan=3, sticky="ew", pady=(12, 0))
    mode_box.columnconfigure(2, weight=1)
    ttk.Radiobutton(mode_box, text="Maximum isometric torque (3 contractions per file)",
                    variable=mode_var, value=MAX_TORQUE).grid(row=0, column=0, columnspan=3, sticky="w")
    ttk.Radiobutton(mode_box, text="Force-frequency", variable=mode_var, value=FORCE_FREQUENCY
                    ).grid(row=1, column=0, sticky="w", pady=(4, 0))
    freqs_label = ttk.Label(mode_box, text="Frequencies tested, in order (Hz, comma-separated):")
    freqs_label.grid(row=1, column=1, sticky="w", padx=(14, 6), pady=(4, 0))
    freqs_entry = ttk.Entry(mode_box, textvariable=freqs_var)
    freqs_entry.grid(row=1, column=2, sticky="ew", pady=(4, 0))
    freqs_count = ttk.Label(mode_box, foreground="#666666")
    freqs_count.grid(row=2, column=1, columnspan=2, sticky="w", padx=(14, 0))

    def refresh_mode(*_):
        ff = mode_var.get() == FORCE_FREQUENCY
        freqs_entry.configure(state="normal" if ff else "disabled")
        freqs_label.configure(foreground="" if ff else "#999999")
        try:
            n = len(parse_frequencies(freqs_var.get()))
            freqs_count.configure(text=f"{n} stimulations expected per file" if ff else "")
        except ValueError:
            freqs_count.configure(text="enter numbers separated by commas" if ff else "")

    mode_var.trace_add("write", refresh_mode)
    freqs_var.trace_add("write", refresh_mode)
    refresh_mode()

    box = ttk.LabelFrame(frame, text="5.  Check these match your rig", padding=10)
    box.grid(row=4, column=0, columnspan=3, sticky="ew", pady=(10, 6))
    for col, (label, var, hint) in enumerate([
            ("Transducer calibration (g per V)", cal_var, ""),
            ("Default moment arm (m)", arm_var, ""),
            ("Stim threshold (V)", thr_var, ""),
            ("Sampling rate (Hz)", fs_var, "auto = read from file")]):
        ttk.Label(box, text=label).grid(row=0, column=col, sticky="w", padx=(0, 18))
        ttk.Entry(box, textvariable=var, width=12).grid(row=1, column=col, sticky="w", padx=(0, 18))
        ttk.Label(box, text=hint, foreground="#666666").grid(row=2, column=col, sticky="w")
    ttk.Checkbutton(box, text="Analyse every .txt file (ignore the file-name pattern)",
                    variable=all_var).grid(row=4, column=0, columnspan=4, sticky="w", pady=(8, 0))
    ttk.Button(box, text="Moment arm for each mouse...", command=edit_arms
               ).grid(row=3, column=0, columnspan=2, sticky="w", pady=(10, 0))
    ttk.Label(box, textvariable=arms_var, foreground="#666666").grid(row=3, column=2, columnspan=2, sticky="w", pady=(10, 0))

    buttons = ttk.Frame(frame)
    buttons.grid(row=5, column=0, columnspan=3, sticky="ew", pady=8)
    run_btn = ttk.Button(buttons, text="Run analysis")
    stop_btn = ttk.Button(buttons, text="Stop", state="disabled")
    open_btn = ttk.Button(buttons, text="Open results folder", state="disabled",
                          command=lambda: _open_folder(Path(out_var.get())))
    run_btn.pack(side="left")
    stop_btn.pack(side="left", padx=8)
    open_btn.pack(side="left")
    bar = ttk.Progressbar(buttons, mode="determinate")
    bar.pack(side="left", fill="x", expand=True, padx=(12, 0))

    log_box = tk.Text(frame, height=16, wrap="word", state="disabled", font=("Courier", 10))
    scroll = ttk.Scrollbar(frame, command=log_box.yview)
    log_box.configure(yscrollcommand=scroll.set)
    log_box.grid(row=6, column=0, columnspan=3, sticky="nsew")
    scroll.grid(row=6, column=3, sticky="ns")
    frame.rowconfigure(6, weight=1)
    refresh_names()

    events: queue.Queue = queue.Queue()
    stop_flag = threading.Event()

    def collect_settings() -> Settings:
        filename_regex(name_var.get())   # raises a readable error if the pattern is wrong
        s = Settings(all_txt_files=all_var.get(), moment_arms=dict(current_arms()),
                     filename_template=name_var.get().strip())
        for label, var, attr in [("Transducer calibration", cal_var, "calibration_g_per_v"),
                                 ("Default moment arm", arm_var, "lever_arm_m"),
                                 ("Stim threshold", thr_var, "stim_threshold_v")]:
            try:
                setattr(s, attr, float(var.get()))
            except ValueError:
                raise ValueError(f"{label} must be a number (got '{var.get()}').") from None
        text = fs_var.get().strip().lower()
        if text not in ("", "auto"):
            try:
                s.sampling_rate_hz = float(text)
            except ValueError:
                raise ValueError("Sampling rate must be a number or 'auto'.") from None
        if mode_var.get() == FORCE_FREQUENCY:
            s.analysis = FORCE_FREQUENCY
            s.frequencies_hz = parse_frequencies(freqs_var.get())
        return s

    def start():
        try:
            s = collect_settings()
            if not os.path.isdir(in_var.get()):
                raise ValueError("Choose the folder that contains the recordings.")
            if not out_var.get().strip():
                raise ValueError("Choose a folder to save the results in.")
        except ValueError as exc:
            messagebox.showerror("Check the settings", str(exc))
            return
        try:
            PREFS_FILE.write_text(json.dumps({
                "input_dir": in_var.get(), "output_dir": out_var.get(),
                "calibration_g_per_v": s.calibration_g_per_v, "lever_arm_m": s.lever_arm_m,
                "stim_threshold_v": s.stim_threshold_v, "sampling_rate": fs_var.get().strip() or "auto",
                "all_txt_files": s.all_txt_files,
                "moment_arms_folder": in_var.get(), "moment_arms": s.moment_arms,
                "analysis": mode_var.get(), "frequencies": freqs_var.get(),
                "filename_template": s.filename_template}, indent=2))
        except OSError:
            pass
        stop_flag.clear()
        run_btn.configure(state="disabled")
        stop_btn.configure(state="normal")
        open_btn.configure(state="disabled")
        bar.configure(value=0)
        log_box.configure(state="normal")
        log_box.delete("1.0", "end")
        log_box.configure(state="disabled")

        def work():
            try:
                run_batch(in_var.get(), out_var.get(), s,
                          log=lambda msg: events.put(("log", msg)),
                          progress=lambda i, n: events.put(("progress", (i, n))),
                          should_stop=stop_flag.is_set)
            except Exception as exc:
                events.put(("log", f"\nERROR: {exc}"))
            events.put(("done", None))

        threading.Thread(target=work, daemon=True).start()

    def pump():
        try:
            while True:
                kind, payload = events.get_nowait()
                if kind == "log":
                    log_box.configure(state="normal")
                    log_box.insert("end", payload + "\n")
                    log_box.see("end")
                    log_box.configure(state="disabled")
                elif kind == "progress":
                    bar.configure(maximum=payload[1], value=payload[0])
                elif kind == "done":
                    run_btn.configure(state="normal")
                    stop_btn.configure(state="disabled")
                    if os.path.isdir(out_var.get()):
                        open_btn.configure(state="normal")
        except queue.Empty:
            pass
        root.after(100, pump)

    run_btn.configure(command=start)
    stop_btn.configure(command=stop_flag.set)
    root.protocol("WM_DELETE_WINDOW", lambda: (stop_flag.set(), root.destroy()))
    pump()
    root.mainloop()


# --------------------------------------------------------------------------- #
#  COMMAND LINE
# --------------------------------------------------------------------------- #
def main(argv=None) -> int:
    d = Settings()
    p = argparse.ArgumentParser(
        description="Peak isometric torque from stimulated-contraction recordings (LabChart .txt exports). "
                    "Run with no folders to open the window.")
    p.add_argument("input_folder", nargs="?", help="folder containing the recordings")
    p.add_argument("output_folder", nargs="?", help="where to save results (default: <input>/torque_analysis_results)")
    p.add_argument("--calibration", type=float, default=d.calibration_g_per_v, metavar="G_PER_V",
                   help=f"transducer calibration in grams per volt (default {d.calibration_g_per_v:g})")
    p.add_argument("--lever-arm", type=float, default=d.lever_arm_m, metavar="M",
                   help=f"default moment arm in metres (default {d.lever_arm_m:g})")
    p.add_argument("--moment-arms", metavar="FILE",
                   help="text/CSV file with one 'mouse ID, moment arm in metres' per line")
    p.add_argument("--threshold", type=float, default=d.stim_threshold_v, metavar="V",
                   help=f"stim detection threshold in volts (default {d.stim_threshold_v:g})")
    p.add_argument("--sampling-rate", type=float, default=0.0, metavar="HZ",
                   help="sampling rate; default is to read it from each file's header")
    p.add_argument("--lowpass", type=float, default=d.lowpass_cutoff_hz, metavar="HZ",
                   help=f"low-pass cutoff (default {d.lowpass_cutoff_hz:g}; 0 = off)")
    p.add_argument("--trains", type=int, default=d.n_trains, help=f"contractions per file (default {d.n_trains})")
    p.add_argument("--force-frequency", metavar="FREQS",
                   help='force-frequency analysis; frequencies tested in order, e.g. "10,20,50,80,100,150, 175, 250"')
    p.add_argument("--names", default=DEFAULT_TEMPLATE, metavar="PATTERN",
                   help='file-name pattern: {subject} = mouse ID, {side} = L/R, * = any text '
                        f'(default "{DEFAULT_TEMPLATE}")')
    p.add_argument("--all-txt", action="store_true", help="analyse every .txt file regardless of its name")
    p.add_argument("--no-plots", action="store_true", help="skip the check figures (faster)")
    p.add_argument("--version", action="version", version=__version__)
    args = p.parse_args(argv)

    if not args.input_folder:
        try:
            launch_gui()
        except ImportError:
            p.error("This Python has no tkinter, so the window can't open. "
                    "Use the launcher, or pass folders: quad_torque_analysis.py IN_DIR OUT_DIR")
        return 0

    s = Settings(calibration_g_per_v=args.calibration, lever_arm_m=args.lever_arm,
                 stim_threshold_v=args.threshold, sampling_rate_hz=args.sampling_rate,
                 lowpass_cutoff_hz=args.lowpass, n_trains=args.trains,
                 all_txt_files=args.all_txt, save_plots=not args.no_plots, filename_template=args.names,
                 moment_arms=parse_moment_arms(Path(args.moment_arms).read_text()) if args.moment_arms else {})
    if args.force_frequency:
        s.analysis, s.frequencies_hz = FORCE_FREQUENCY, parse_frequencies(args.force_frequency)
    out = args.output_folder or os.path.join(args.input_folder, "torque_analysis_results")
    result = run_batch(args.input_folder, out, s)
    return 0 if result["rows"] else 1


if __name__ == "__main__":
    sys.exit(main())


