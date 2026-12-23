# quadriceps-torque

A Python tool (GUI and CLI) for batch-processing *in vivo* quadriceps isometric torque measurements exported from LabChart. It automatically detects stimulation trains, filters and baseline-corrects the force channel, computes peak torque, and generates Excel summaries and quality-control (QC) figures.

## Analysis Modes

The script supports two distinct experimental protocols:

### 1. Maximum Isometric Torque (`max_torque`, default)

Designed for repeated maximal contractions within a single recording (default: **3 contractions** per file).

* Detects the first $N$ stimulation trains (where $N$ is set by `--trains`, default `3`).

* Computes peak baseline-corrected torque ($\text{mN}\cdot\text{m}$) for each contraction, along with the **Mean** and **Coefficient of Variation (`CV_pct`)** across contractions to assess repeatability.

* Outputs `<folder>_processed.xlsx`, `<folder>_settings.json`, and `qc_plots/<file>_QC.png`.

### 2. Force-Frequency (`force_frequency`)

Designed for recordings containing a sequence of contractions stimulated at different frequencies (e.g., `10, 50, 80, 100, 150, 175, 250 Hz`).

* Maps each detected stimulation train in chronological order to the list of frequencies provided by the user.

* **Automatic Frequency Verification:** Measures the actual pulse rate on the stimulus channel for each train and flags the recording as `Check` if any train's measured pulse rate deviates by more than **15%** from the expected frequency (or if only a single pulse is detected when multiple are expected).

* Omits `Mean` and `CV_pct` (which are not meaningful across different frequencies) and instead plots a **Peak Torque vs. Frequency** curve on each QC figure.

* Outputs `<folder>_force_frequency.xlsx`, `<folder>_force_frequency_settings.json`, and `qc_plots/<file>_FF_QC.png`.

### Shared Signal Processing Pipeline

For both modes, each detected contraction is processed as follows:

1. **Low-Pass Filtering:** 4th-order zero-phase Butterworth filter (`55 Hz` cutoff by default).

2. **Smoothing:** Savitzky-Golay filter (`10.1 ms` window, 3rd-order polynomial).

3. **Baseline Correction:** Subtracts the mean force during the pre-stimulation window (`0.2 s` before train onset).

4. **Torque Conversion:** Converts voltage to torque ($\text{mN}\cdot\text{m}$) using:
   

   $$
   \text{Torque ($\text{mN}\cdot\text{m}$)} = \text{Force (V)} \times \text{Calibration (g/V)} \times 0.0098\text{ (N/g)} \times \text{Moment Arm (m)}
   $$

5. **Peak Detection:** Finds the maximum torque within the post-onset analysis window (`0.5 s` after onset).

## Requirements

* **Python:** `3.13` (`>=3.13, <3.14`)

* **Dependencies:**

  * `numpy==2.5.3`

  * `scipy==1.18.1`

  * `pandas==3.0.5`

  * `matplotlib==3.11.2`

  * `openpyxl==3.1.5`

Install dependencies with `pip`:

```
pip install numpy==2.5.3 scipy==1.18.1 pandas==3.0.5 matplotlib==3.11.2 openpyxl==3.1.5

```

*(The script also includes PEP 723 inline metadata, so it can be run directly with [`uv`](https://docs.astral.sh/uv/): `uv run quad_torque_freq_analysis_v2.py`.)*

## Usage

### Graphical Interface (GUI)

Run the script without arguments to launch the desktop window:

```
python quad_torque_freq_analysis_v2.py

```

The GUI remembers your previous settings, allows pasting per-mouse moment arms directly from Excel, and provides live filename pattern matching against your selected input folder.

<img width="1905" height="2062" alt="image" src="https://github.com/user-attachments/assets/731aa433-3617-44b4-8b92-100d7f0fa53b" />


### Command Line (CLI)

Pass an input folder (and an optional output folder) to run headlessly:

```
# Maximum isometric torque (default)
python quad_torque_freq_analysis_v2.py /path/to/recordings /path/to/output

# Force-frequency analysis
python quad_torque_freq_analysis_v2.py /path/to/recordings /path/to/output \
  --force-frequency "10, 50, 80, 100, 150, 175, 250" \
  --names "FF_{subject}_{side}_*.txt"

```

#### Common CLI Options

| Flag | Default | Description | 
| ----- | ----- | ----- | 
| `--calibration G_PER_V` | `170.0` | Force transducer calibration (grams per volt). | 
| `--lever-arm M` | `0.02` | Default moment arm in metres. | 
| `--moment-arms FILE` | *None* | Text/CSV file with `subject_id, moment_arm_m` per line. | 
| `--threshold V` | `0.3` | Stimulation detection threshold in volts. | 
| `--sampling-rate HZ` | `auto` | Override sampling rate (reads `Interval=` from header by default). | 
| `--lowpass HZ` | `55.0` | Butterworth low-pass cutoff frequency (`0` to disable). | 
| `--trains N` | `3` | Expected contractions per file (max torque mode). | 
| `--force-frequency FREQS` | *None* | Enable force-frequency mode with comma-separated Hz values. | 
| `--names PATTERN` | `{subject}{side} train.txt` | Filename pattern using `{subject}`, `{side}` (L/R), and `*`. | 
| `--all-txt` | `False` | Process all `.txt` files regardless of filename pattern. | 
| `--no-plots` | `False` | Skip generating QC figures for faster batch runs. | 

Run `python quad_torque_freq_analysis_v2.py --help` for the full list of options.

## Input Format

* **File Type:** LabChart `.txt` exports (tab- or whitespace-delimited).

* **Columns:** Column 0 = Time, Column 1 = Force (V), Column 2 = Stimulus (V). Header lines and inline LabChart comments are handled automatically.

* **Sampling Rate:** Automatically read from the `Interval=` header line (falls back to `10,000 Hz` if absent).

* **File Naming:** By default, files are matched against `{subject}{side} train.txt` (e.g., `121L train.txt` $\rightarrow$ Subject `121`, Side `L`).

## Output Files

Results are saved to the specified output directory (defaults to `<input_folder>/torque_analysis_results`):

1. **Summary Spreadsheet:** `<folder>_processed.xlsx` (max torque) or `<folder>_force_frequency.xlsx` (force-frequency). Falls back to `.csv` if `openpyxl` is not installed.

2. **Run Settings Log:** `<folder>_settings.json` (or `<folder>_force_frequency_settings.json`) recording all analysis parameters, calibration factors, and library versions for reproducibility.

3. **QC Figures:** Saved in `qc_plots/` mirroring the input folder structure.

### Output Excel Columns

| Column | Mode | Description | 
| ----- | ----- | ----- | 
| `Subject` | Both | Mouse/subject ID parsed from `{subject}` in the filename (or the filename stem if `--all-txt` is used). | 
| `Side` | Both | Limb side (`L` or `R`) parsed from `{side}` in the filename; blank if not present. | 
| `Max1`, `Max2`, `Max3` ... | Max Torque | Peak baseline-corrected torque ($\text{mN}\cdot\text{m}$) for each analyzed stimulation train. | 
| `Max_<freq>Hz` | Force-Freq | Peak baseline-corrected torque ($\text{mN}\cdot\text{m}$) for each listed frequency (repeated frequencies append `_rep2`, etc.). | 
| `Status` | Both | `Success` (no issues), `Check` (highlighted **orange** — completed with warnings), or `Failed` (highlighted **red** — could not be analyzed). | 
| `ErrorMessage` | Both | Reason the file failed (e.g., fewer trains detected than expected); blank unless `Status` is `Failed`. | 
| `Mean` | Max Torque | Mean peak torque across all analyzed trains ($\text{mN}\cdot\text{m}$). | 
| `CV_pct` | Max Torque | Coefficient of variation (%) across analyzed trains ($\text{SD}/\text{Mean} \times 100$). | 
| `Units` | Both | Torque units (`mN*m`). | 
| `MomentArm_m` | Both | Moment arm (m) used for this subject (measured value if supplied, otherwise the default). | 
| `Onset1_s`, `Onset2_s` ... | Max Torque | Start time (seconds from recording start) of each analyzed stimulation train. | 
| `Onset_<freq>Hz_s` | Force-Freq | Start time (seconds from recording start) of each frequency's stimulation train. | 
| `TrainsDetected` | Both | Total number of stimulation trains detected in the file (even if more than the expected number were found). | 
| `SamplingRate_Hz` | Both | Sampling rate (Hz) used to process the recording. | 
| `Notes` | Both | Warnings, LabChart inline comments, or review flags (e.g., extra trains detected, pulse rate mismatch, peak at edge of window). | 
| `File` | Both | Relative path to the source `.txt` file. | 

### Understanding the QC Plots

#### Maximum Isometric Torque (`<file>_QC.png`)

* **Top Panel — Stimulus Channel:** Displays the full recording's stimulus trace with the detection threshold (dotted horizontal line) and numbered vertical dashed lines marking each detected train onset. Use this to verify that all expected trains were detected and no noise spikes were misidentified.

* **Middle Panels — Zoomed Train Onsets:** One panel per analyzed train ($\pm 0.5\text{ s}$ around onset) showing the individual stimulus pulses. The **grey shaded region** indicates the post-onset window (`0.5 s`) searched for peak torque.

* **Bottom Panel — Baseline-Corrected Torque:** Overlays the filtered, smoothed torque traces for all trains aligned to stimulation onset ($t = 0$). The **grey shaded region** before $t = 0$ is the baseline window (`0.2 s`), and **circular markers** indicate the reported peak torque for each contraction.

* **Footer:** Summarizes sampling rate, filter settings, voltage-to-torque factor, script version, and any `Notes` flagged for that file.

<img width="1100" height="990" alt="121L train_QC" src="https://github.com/user-attachments/assets/6b1145c4-3b5a-4408-be49-6d70ee964752" />



#### Force-Frequency (`<file>_FF_QC.png`)

* **Top Panel — Stimulus Channel:** Full stimulus trace with the detection threshold (dotted line) and vertical dashed lines for each train, colour-coded from light blue (lowest frequency) to dark blue (highest frequency) and labelled with the entered frequency (Hz).

* **Bottom-Left Panel — Baseline-Corrected Torque:** Overlays all contraction curves aligned to stimulation onset ($t = 0$), with the pre-stimulation baseline window shaded in grey and circular markers at each peak.

* **Bottom-Right Panel — Peak Torque vs. Frequency:** Plots the resulting force-frequency curve ($\text{mN}\cdot\text{m}$ vs. Hz) so you can immediately spot non-monotonic points or frequency mismatches.

* **Footer:** Summarizes processing parameters, script version, and any `Notes` (including pulse-rate mismatch warnings).

<img width="1210" height="935" alt="image" src="https://github.com/user-attachments/assets/f6ebe8cf-eefc-4f35-8e73-6fa3b351f3f3" />
