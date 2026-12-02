# PARSIFAL User & Developer Guide

**PARSIFAL** (*PARameterized SImulation For micromegas/$\mu$-RWELL And triple-GEM Local detectors*) is a fast, modular C++/ROOT/OpenMP Monte Carlo framework for simulating micro-pattern gaseous detectors (MPGDs) — primarily **$\mu$-RWELL** detectors (with legacy support for triple-GEM and $\mu$-RTube geometries) — coupled to realistic frontend ASIC readout chains (**APV25**, **TIGER**, and **TORA**).

This document is structured to serve both:
- **First-time users** who need to compile, configure, run simulations, analyze outputs, and generate plots (Part I);
- **Physicists and expert developers** who need an exact end-to-end reference of the physics pipeline, every source file and function, OpenMP/ROOT invariants, and extension procedures (Parts II & III).

---

## Table of Contents

- [Part I — Getting Started & User Guide](#part-i--getting-started--user-guide)
  1. [Repository Layout](#1-repository-layout)
  2. [Environment Setup & Compilation](#2-environment-setup--compilation)
  3. [Quick Start: Running Your First Simulation & Analysis](#3-quick-start-running-your-first-simulation--analysis)
  4. [Configuring Runs: `run_list.txt` Reference](#4-configuring-runs-run_listtxt-reference)
  5. [Command-Line Reference (`Simulate`, `Analysis`, `PARSIFAL.sh`)](#5-command-line-reference-simulate-analysis-parsifalsh)
  6. [Outputs, ROOT NTuple Structure & Official Plotting](#6-outputs-root-ntuple-structure--official-plotting)
- [Part II — Physics & Signal-Processing Pipeline](#part-ii--physics--signal-processing-pipeline)
  7. [End-to-End Event Pipeline](#7-end-to-end-event-pipeline)
  8. [Physics Models & Readout Algorithms](#8-physics-models--readout-algorithms)
- [Part III — Expert Developer Reference](#part-iii--expert-developer-reference)
  9. [File-by-File & Function-by-Function Map (`src/`)](#9-file-by-file--function-by-function-map-src)
  10. [Engineering Invariants, Determinism & Extending PARSIFAL](#10-engineering-invariants-determinism--extending-parsifal)

---

# Part I — Getting Started & User Guide

## 1. Repository Layout

```text
Parsifal/
├── Makefile                 # Builds bin/Simulate and bin/Analysis (-O2 -Wall -fopenmp -MMD -MP)
├── bash_PARSIFAL            # Sets PARSIFAL / PARSIFAL_home / PARSIFAL_data environment variables
├── init_PARSIFAL.sh         # Interactive setup helper for environment paths
├── PARSIFAL.sh              # Convenience wrapper to launch Simulate + Analysis + cleanup
├── run_list.txt             # 27-column table of simulation run configurations
├── README.md / README       # Concise project overview and quick commands
├── PARSIFAL_GUIDE.md        # This complete user & developer reference
├── ChangeLog                # Chronological record of physics, bugfix, and performance changes
├── bin/                     # Compiled executables: Simulate, Analysis
├── lib/                     # Object files (.o) and auto-generated header dependencies (.d)
├── data/<runID>/            # Output ROOT files, summary.txt, and info_sim_angle<deg>.txt
├── pdf/                     # Generated PDF/PNG plots
├── tests/                   # Deterministic regression suite (regression_test.sh, baseline.json)
└── src/
    ├── Common/              # Global flags (Common.h), Waveform, ElectronicChannel, data structs
    ├── Geometry/            # Detector geometry definitions (Planar1D, Planar2D, RPhi)
    ├── Particle/            # Incident track generation (position, angle, particle ID)
    ├── Ionization/          # Primary & secondary gas ionization
    ├── ElectronDrift/       # Drift time, transverse/longitudinal diffusion, magnetic field
    ├── DetectorGain/        # Polya avalanche multiplication
    ├── Resistive/           # Exact Riegler (2016) multilayer resistive induction + M=8 sub-strip kernel
    ├── Readout/             # Ion tail, ASIC shaping (APV/TIGER/TORA), noise, FFT, saturation, Q/t extraction
    ├── Signal/              # Pipeline coordinator tying Gain -> Drift -> Resistive -> Readout
    ├── Reconstruction/      # Hit digitization, 1D strip clustering, CC and uTPC reconstruction
    ├── main/                # PARSIFAL orchestrator, main_sim.C (Simulate), main_ana.C (Analysis)
    └── Plot/                # Official HV-scan comparison macro (HVscan.C)
```

## 2. Environment Setup & Compilation

### Prerequisites
- **C++17** compiler (`g++`) with **OpenMP** (`-fopenmp`)
- **CERN ROOT 6** (`root-config` in `$PATH`, with `FFTW` enabled for `TVirtualFFT`)
- Python 3 (optional, for `tests/check_regression.py` and plotting helpers)

### Setup and Build
```bash
# 1. Source ROOT and PARSIFAL environment variables
source bash_PARSIFAL

# 2. Clean build with 8 parallel jobs (0 errors, 0 -Wall warnings)
PARSIFAL=$PWD make clean
PARSIFAL=$PWD make -j8 all
```

This produces two binaries:
- `bin/Simulate` — Monte Carlo event generator and detector/ASIC simulator
- `bin/Analysis` — Post-processing macro producing `summary.txt` and analysis histograms

> **Note:** The `Makefile` uses `-MMD -MP`, so modifying any `.h` file automatically recompiles only the affected `.C` translation units on subsequent `make -j8 all` runs. Run `make clean && make -j8 all` only when changing compiler flags in `Makefile`.

## 3. Quick Start: Running Your First Simulation & Analysis

```bash
# 1. Run a 200-event deterministic APV25 simulation at 0 deg (run 36 = 630 V)
OMP_NUM_THREADS=2 ./bin/Simulate 36 0 --seed 12345 --nevents 200

# 2. Run the statistical analysis on run 36 at 0 deg
./bin/Analysis 36 0

# 3. Inspect the human-readable run report and analysis summary
cat data/36/info_sim_angle0.txt
cat data/36/summary.txt
```

### Verify Your Installation with the Automated Regression Test
```bash
bash tests/regression_test.sh
```
This runs representative high-HV simulations for **APV (`36`)**, **TIGER (`21`)**, and **TORA (`56`)** inside an isolated temporary directory (`tests/tmp_data`, never touching `data/`) and verifies bit-for-bit agreement with `tests/baseline.json`.

## 4. Configuring Runs: `run_list.txt` Reference

Every simulation run ID is defined by one row in `run_list.txt` containing **27 whitespace-separated columns (`0..26`)**. Empty lines and section headers (`APV`, `TIGER`, `TORA`) are ignored by the parser.

| Col | Name | Units / Values | Description |
|---:|---|---|---|
| `0` | `Run` | integer | Unique run identifier (also used as `data/<Run>/` folder name) |
| `1` | `nEvt` | integer | Number of simulated events (overridable via `--nevents`) |
| `2` | `GainFctr` | float | Effective gain calibration factor applied to `DetGain` (overridable via `--gain-fctr`) |
| `3` | `SpaceDiffFctr` | float | Transverse spatial diffusion scale (`1.0` = physical Garfield++ default; `--space-diff`) |
| `4` | `TimeDiffFctr` | float | Longitudinal temporal diffusion scale (`1.0` = physical default) |
| `5` | `Resistive_sq_MOhm` | M$\Omega$/sq | DLC surface resistivity $R_\square$ (`75.0` default; `--resistive-sq`) |
| `6` | `Resistive_d1_mm` | mm | Insulator thickness $d_1$ between readout strips and DLC (`0.050` default; `--resistive-d1`) |
| `7` | `Resistive_eps_r1` | float | Relative permittivity $\varepsilon_{r1}$ of insulator (`3.5` default; `--resistive-eps`) |
| `8` | `Resistive_hq_mm` | mm | Effective avalanche height $h_q$ above DLC (`0.085` default; `--resistive-hq`) |
| `9` | `DetGain` | float | Nominal mean avalanche gain $G_0$ (HV-dependent) |
| `10` | `Noise_fC` | fC | White-noise ENC target (combined in quadrature with intrinsic electronics noise) |
| `11` | `Thr_fC` | fC | General charge threshold (used by APV) |
| `12` | `IT_Length` | ns | Ion tail time constant $\tau_{\text{ion}}$ (overridable via `--it-length`) |
| `13` | `IT_ratio` | `[0, 1]` | Slow (ion) fraction of induced charge $f_{\text{ion}} = Q_{\text{ion}} / (Q_e + Q_{\text{ion}})$ (`--it-ratio`) |
| `14` | `APV_ped` | ADC | APV25 pedestal noise standard deviation |
| `15` | `APV_thr` | $\sigma$ | APV25 zero-suppression threshold multiplier (in units of `APV_ped`) |
| `16` | `TIGER_E_fC_thr` | fC | TIGER Energy-branch discriminator threshold |
| `17` | `TIGER_T_fC_thr` | fC | TIGER Time-branch discriminator threshold |
| `18` | `TORA_thr_rise` | fC | TORA rising-edge discriminator threshold |
| `19` | `TORA_thr_trail` | fC | TORA trailing-edge discriminator threshold |
| `20` | `TORA_gain` | mV/fC | TORA preamplifier/shaper conversion gain |
| `21` | `TORA_tau` | ns | TORA shaper peaking time $\tau$ |
| `22` | `FFT_fmin` | Hz | FFT high-pass frequency cutoff |
| `23` | `FFT_fmax` | Hz | FFT low-pass frequency cutoff |
| `24` | `Electronics` | `0 / 1 / 2` | Frontend ASIC selector: **`0` = APV25**, **`1` = TIGER**, **`2` = TORA** |
| `25` | `Strip_Pitch` | mm | Readout strip pitch (typically `0.4 mm` for $\mu$-RWELL) |
| `26` | `Drift_Gap` | mm | Gas drift gap thickness $d_2$ (typically `6.0 mm` for $\mu$-RWELL; `--drift-gap`) |

### Standard Pre-Configured Run Blocks in `run_list.txt`

| Run Range | Label | ASIC | Events | Purpose |
|---|---|---|---:|---|
| `0–2` | base/debug | TORA / TIGER / APV | `1` | Single-event smoke / waveform debugging |
| `10–24` | `TIGER` | TIGER (`1`) | `1000` | Validated 15-point HV scan (`400–680 V`, Riegler-Exact standard; run `21` in regression test) |
| `30–39` | `APV` | APV25 (`0`) | `1000` | Validated 10-point HV scan (`520–670 V`, Riegler-Exact standard; run `36` in regression test) |
| `50–59` | `TORA` | TORA (`2`) | `1000` | Standard 10-point TORA HV scan (`SpaceDiffFctr = 1`; run `56` in regression test) |

## 5. Command-Line Reference (`Simulate`, `Analysis`, `PARSIFAL.sh`)

### `./bin/Simulate <runID> [angle_deg] [options]`
If `angle_deg` is omitted, `Simulate` launches 7 angles (`0, 5, 7, 10, 15, 20, 30` deg) in parallel. For controlled studies, always specify `angle_deg` explicitly.

| Option | Default | Description |
|---|---|---|
| `--seed <U>` | `0` (random) | Master RNG seed (`> 0` gives bit-for-bit reproducible runs across OpenMP thread counts) |
| `--nevents <N>` | `run_list.txt` | Override event count `nEvt` |
| `--bfield <0\|1>` | `0` | Disable/enable magnetic field (Lorentz drift angle) |
| `--no-noise <0\|1>` | `0` | Disable (`1`) or enable (`0`) electronics noise |
| `--no-sat <0\|1>` | `0` | Disable (`1`) or enable (`0`) ASIC saturation |
| `--no-fft <0\|1>` | `0` | Disable (`1`) or enable (`0`) FFT frequency filter |
| `--plot-hits <0\|1>` | `0` | Save individual waveform PDFs for hits above threshold (debug only; slow) |
| `--plot-apv-qt <0\|1>` | `0` | Fill and store average APV25 waveforms `apv_Qi_0..7` in `run_angle<deg>.root` |
| `--tora-shaper <1\|3>` | `3` | Select TORA 1st-order (`1`) or 3rd-order (`3`, default) shaper impulse response |
| `--gaussian-noise <0\|1>` | `0` | Enable calibrated i.i.d. Gaussian white noise on APV/TIGER (always ON for TORA) |
| `--recalib-noise <0\|1>` | `0` | Force noise recalibration ignoring `src/Electronics/noise_calib.txt` cache |
| `--resistive-sq <MOhm/sq>` | `run_list.txt` | Override DLC surface resistivity `Resistive_sq_MOhm` (alias `--riegler-rsq`) |
| `--resistive-d1 <mm>` | `run_list.txt` | Override insulator thickness `Resistive_d1_mm` (alias `--riegler-d1`) |
| `--resistive-eps <val>` | `run_list.txt` | Override insulator permittivity `Resistive_eps_r1` (alias `--riegler-eps`) |
| `--resistive-hq <mm>` | `run_list.txt` | Override avalanche height `Resistive_hq_mm` (alias `--riegler-hq`) |
| `--substrip-bins <N>` | `8` | Sub-strip quadrature bins $M \in [1, 32]$ for exact intra-strip offset induction |
| `--ion-tail-mode <0\|1>` | `1` | Ion tail shape: `1` = exponential (standard), `0` = uniform boxcar |
| `--it-length <ns>` | `run_list.txt` | Override ion tail length `IT_Length` |
| `--it-ratio <0..1>` | `run_list.txt` | Override slow/total charge ratio `IT_ratio` |
| `--gain-fctr <val>` | `run_list.txt` | Override `GainFctr` |
| `--space-diff <val>` | `run_list.txt` | Override `SpaceDiffFctr` |
| `--drift-slope <ns/cm>` | `100.0` | Override $\mu$-RWELL drift-time slope `TemporalShiftDrift[1]` |
| `--drift-gap <mm>` | `run_list.txt` | Override gas drift gap thickness $d_2$ (`> 0`) |
| `--apv-sat <ADC>` | `1970` | Override APV25 ADC saturation ceiling |
| `-h`, `--help` | — | Print usage summary and exit |

### `./bin/Analysis <runID> [angle_deg]`
Reads `data/<runID>/run_angle<deg>.root` (or `$PARSIFAL_data/<runID>/...`), fits charge/residual/time distributions, writes `data/<runID>/ana_angle<deg>.root`, and outputs summary metrics to `data/<runID>/summary.txt` (creating/overwriting the file when called on a single angle, or aggregating all 7 angles when `angle_deg` is omitted).

### `./PARSIFAL.sh <mode> <runID> [angle]`
Convenience shell script supporting modes: `0` (simulate), `1` (analyze), `2` (both), `3` (clean `data/<runID>`), `4` (print `run_list.txt` row for `<runID>`).

## 6. Outputs, ROOT NTuple Structure & Official Plotting

Each completed run writes into `data/<runID>/` (or `$PARSIFAL_data/<runID>/`):

1. **`run_angle<deg>.root`** — contains `TTree *tree` (1 entry per simulated event) with branch groups:
   - **Particle:** `event`, `particle_ID`, `particle_angleXZ/YZ`, `particle_pos_X0/Y0/Z0/T0`, `particle_pos_Xf/Yf/Zf/Tf`
   - **Ionization:** `ionio_primary`, `ionio_secondary`, `ionio_pos_X/Y/Z/T`, `ionio_primary_secondary`
   - **Signal / Channels:** `n_channels`, `channel_type`, `channel_ID`, `channel_Q`, `channel_T`, `channel_dT`, `channel_saturated`, `channel_Q_raw`
   - **Hits:** `nhit`, `hit_type`, `hit_ID`, `hit_Q`, `hit_T`, `hit_dT`, `hit_saturated`, `hit_posX/Y/Z` (X-strip hits have `hit_type == 1`)
   - **1D Clusters:** `ncluster1d`, `cluster1d_type` (`1` = X-view), `cluster1d_size`, `cluster1d_Q`, `cluster1d_positionCC_X/Y`, `cluster1d_positionTPC_X/Y`, `cluster1d_time0`, `cluster1d_hit_index`
   - **Optional APV waveforms (`--plot-apv-qt 1`):** `TH1D` histograms `apv_Qi_0` through `apv_Qi_7` (event-averaged strip waveforms sorted by strip charge rank, populated via `SetBinContent()`).
2. **`info_sim_angle<deg>.txt`** — complete human-readable provenance log (timestamps, runtime, `ms/evt`, OpenMP threads, every detector/Riegler/ASIC parameter, and active runtime flags).
3. **`summary.txt`** — single-row-per-angle tabular summary generated by `bin/Analysis`:
   `Angle | Qind (Landau MPV [fC]) | Qread (mean [fC]) | Ratio Q | Size | CCres [µm] | TPCres [µm] | T0res [ns] | Eff | ...`
4. **`ana_angle<deg>.root`** — fitted diagnostic histograms (`h_Qind`, `h_Qread`, `h_size`, `h_CC`, `h_TPC`, `h_T0`, etc.).

### Official HV-Scan Plotting (`src/Plot/HVscan.C`)
Compare simulated HV scans against experimental APV25 (`520–670 V`) or TIGER (`400–680 V`) datasets directly in ROOT:
```bash
# APV25 standard 10-HV scan (30-39)
root -l -b -q 'src/Plot/HVscan.C("APV", "30-39:Riegler Standard (30-39)", "APV_std")'

# TIGER standard 15-HV scan (10-24)
root -l -b -q 'src/Plot/HVscan.C("TIGER", "10-24:Riegler Standard (10-24)", "TIGER_std")'

# TORA standard 10-HV scan (50-59, simulation-only: plot_exp auto-disabled)
root -l -b -q 'src/Plot/HVscan.C("TORA", "50-59:TORA 3rd-order (50-59)", "TORA_std")'

# Overlay multiple scans with semicolon-separated entries
root -l -b -q 'src/Plot/HVscan.C("APV", "30-39:Run A;130-139:Run B", "APV_cmp")'
```
Generates an 11-page vector PDF in `pdf/HVscan_<ASIC>_<tag>.pdf` (`Q–Size/Eff/Res`, `Gain–Q/Size/Eff/Res`, `HV–Q/Size/Eff/Res`).

---

# Part II — Physics & Signal-Processing Pipeline

## 7. End-to-End Event Pipeline

For each event in `PARSIFAL::Run()`, the detector simulation executes the following deterministic chain:

```text
  Particle (x0, y0, z0, angleXZ, angleYZ)
       │
       ▼
  1. Ionization::PrimaryIonization() & SecondaryIonization()
       │  Generate primary ionization clusters along the track (Poisson)
       │  and secondary electrons per cluster (200-entry Garfield++ CDF)
       ▼
  2. Signal::Generate_Signal(primaries)
       ├──► ElectronDrift::Drift()
       │      Transport each electron across gas gap d2 to z = 0:
       │      drift delay t(z) + transverse/longitudinal Gaussian diffusion (+ B-field Lorentz shift)
       ├──► DetectorGain::Gain()
       │      Multiply each arriving electron by a Polya avalanche gain G_i
       ├──► Readout::Define_ChannelID()
       │      Map each avalanche to its hit strip (ich) AND intra-strip sub-bin m in [0, M-1]
       │      Deposit fast electron + exponential ion-tail current into ElectronicChannel::raw_sub[m]
       ├──► Resistive::Resist()
       │      Convolve each active sub-bin m (bitmask-gated) with exact pre-tabulated
       │      Riegler (2016) multilayer kernel K(Δstrip, m, Δt) -> ElectronicChannel::res -> cur_buffer
       └──► Readout::Simulate_Electronics()
              Add noise (Background) -> Shaper convolution (Integration) ->
              Optional FFT filter -> Saturation -> Charge & Time extraction (APV / TIGER / TORA)
       │
       ▼
  3. Reconstruction::Digitize() & Clusterize()
       │  Convert above-threshold channels to Hits -> group contiguous strips into Cluster1D
       │  Compute Charge Centroid (CC) and micro-TPC (TPC) positions + t0
       ▼
  4. PARSIFAL::Write_oFile() -> run_angle<deg>.root
       │
       ▼
  5. bin/Analysis (main_ana.C) -> ana_angle<deg>.root + summary.txt
```

## 8. Physics Models & Readout Algorithms

### 8.1 Primary & Secondary Ionization (`src/Ionization/`)
- Primary clusters are generated along the track path length $L = d_2 / \cos\theta$ with a Poisson distribution based on the Ar/CO$_2$/CF$_4$ or Ar/CO$_2$ primary ionization density (`Ionization::PrimaryIonization`).
- For each primary cluster, the number of secondary electrons (`1..200`) is drawn from a tabulated Garfield++/Heed cumulative distribution (`Ionization::SecondaryIonization`).
- *Current modeling scope:* secondary electrons are initialized at the primary cluster position `(x, y, z)` (no lateral $\delta$-electron range tracking yet).

### 8.2 Electron Drift & Diffusion (`src/ElectronDrift/`)
- Each electron at height $z \in [0, d_2]$ drifts to the amplification stage ($z = 0$) with parameterized Garfield++ drift velocity and diffusion polynomials (`TemporalShiftDrift`, `SpatialDiffusion`, `TemporalDiffusion`):
  - For $\mu$-RWELL, the drift time slope defaults to `Drift_Time_Slope = 100.0 ns/cm` (overridable via `--drift-slope`).
  - Transverse diffusion is scaled by `SpaceDiffFctr` (standard physical value `1.0`); longitudinal diffusion by `TimeDiffFctr` (`1.0`).
  - If `Bfield` is enabled (`--bfield 1`), Lorentz deflection along $x$ is applied.

### 8.3 Avalanche Gain (`src/DetectorGain/`)
- Each drifting electron entering the micro-well triggers an avalanche of $n_e$ electrons sampled from a Polya/exponential gain `TF1` with effective mean $G_{\text{eff}} = \texttt{DetGain} \times \texttt{GainFctr}$ (cached `TF1::GetRandom()` for speed).

### 8.4 Exact Riegler (2016) Multilayer Resistive Induction (`src/Resistive/`)
PARSIFAL implements the exact quasi-static multilayer electromagnetic solution of **W. Riegler, JINST 11 (2016) P11002** for a grounded strip readout plane ($z = 0$), dielectric insulator ($0 < z < d_1$, permittivity $\varepsilon_1 = \varepsilon_{r1}\varepsilon_0$), resistive DLC sheet ($z = d_1$, surface resistivity $R_\square$), and gas gap ($d_1 < z < d_1 + d_2$, permittivity $\varepsilon_2 = \varepsilon_0$), with an avalanche point charge at height $h_q$ above the DLC:

- **Mode relaxation rate** for spatial wavenumber $k$:
  $$\omega(k) = \frac{k}{R_\square \left[\varepsilon_1 \coth(k d_1) + \varepsilon_2 \coth(k d_2)\right]}$$
- **Normalized prompt weighting spectrum:**
  $$P(k) = \frac{\varepsilon_1 / \sinh(k d_1)}{\varepsilon_1 \coth(k d_1) + \varepsilon_2 \coth(k d_2)} \cdot \frac{e^{-k h_q}\left(1 - e^{-2k(d_2 - h_q)}\right)}{1 - e^{-2k d_2}}$$
- **Sub-strip strip-integrated kernel ($M = 8$ bins/strip):** For an avalanche offset by $\Delta x_m = \left(\frac{m + 0.5}{M} - 0.5\right) p$ inside the source strip (`m = 0..M-1`), the fraction of charge induced on neighbor strip $\Delta s \in [-7, +7]$ after delay $\Delta t \ge 0$ is:
  $$K(\Delta s, m, \Delta t) = \frac{1}{\pi P_0} \int_0^\infty P(k)\, e^{-\omega(k)\Delta t}\, \frac{\sin(k x_R) - \sin(k x_L)}{k}\, dk, \qquad x_{L,R} = \left(\Delta s \mp \tfrac{1}{2}\right) p - \Delta x_m$$
- **Computational optimization (`BuildRieglerKernelTable` + `Resistive::Resist`):**
  1. Evaluated once per run on a 3-segment 1,600-point non-uniform $k$-grid (`[1e-4, 2]`, `[2, 20]`, `[20, 250]` mm$^{-1}$) using exact multiplicative recurrence $e^{-\omega(k)\Delta t}$ and mirror symmetry $K(-\Delta s, M-1-m, \Delta t) = K(+\Delta s, m, \Delta t)$.
  2. Cached across all events in `cached_kernel_x` / `cached_kernel_y`.
  3. During event convolution, each channel maintains a 32-bit `sub_active_mask` so empty sub-bins are skipped in $O(1)$, and the outer loop parallelizes over **destination** strip `jch` via OpenMP.
- **Standard physical defaults (`Common.h`):** $d_1 = 0.050\text{ mm}$, $\varepsilon_{r1} = 3.5$, $h_q = 0.085\text{ mm}$, $R_\square = 75.0\text{ M}\Omega/\square$, $M = 8$.

### 8.5 Ion Tail & Frontend ASIC Readout (`src/Readout/`)
1. **Induced Current Deposition (`Induce_on_channel`):** Splits each avalanche charge into a prompt electron fraction $(1 - f_{\text{ion}})$ and a slow ion tail fraction $f_{\text{ion}} = \texttt{IT\_ratio}$ distributed over `IT_Length` using an **exponential** decay (`Ion_Tail_Mode = 1`, standard) or uniform boxcar (`0`).
2. **Electronic Noise (`Background`):** Per-channel thread-local `TRandom3` generates white/pink noise using an exact trigonometric recurrence (avoiding `sin()` inside inner loops).
3. **Shaper Convolution (`Integration`):** Precomputes the ASIC impulse response kernel once per call, truncates negligible tails (`< 1e-6 * k_max`), and convolves using `__restrict__` contiguous `Waveform` buffers:
   - **APV25 (`Electronics = 0`):** CR-RC shaper ($\tau = 50\text{ ns}$), 25 ns sampling (27 time bins), saturation at `saturation_APV = 1970 ADC` (`--apv-sat`), charge from peak sample (or 3-sample sum), time from rising-edge Fermi-Dirac fit (`Measure_Time_APV`, executed only on channels above threshold `APV_thr * APV_ped`).
   - **TIGER (`Electronics = 1`):** Dual-branch architecture — fast Time branch (`T_branch`, threshold `TIGER_T_fC_thr`) and slow Energy branch (`E_branch`, threshold `TIGER_E_fC_thr`), supporting Sample-and-Hold / ToT charge and leading-edge timestamp extraction.
   - **TORA (`Electronics = 2`):** Configurable 1st-order (`TORA_shaper`) or 3rd-order (`TORA_shaper_3ord`, `--tora-shaper 3`) shaper with gain `TORA_gain` [mV/fC], peaking time `TORA_tau` [ns], and dual rising/trailing thresholds (`TORA_thr_rise`, `TORA_thr_trail`) requiring both `AboveThr_E && AboveThr_T`.
4. **Optional Frequency Filter (`Filtering`):** Reuses cached `TVirtualFFT` forward/backward plans for band-pass filtering `[FFT_fmin, FFT_fmax]`.

### 8.6 Reconstruction & Analysis (`src/Reconstruction/`, `src/main/main_ana.C`)
- **`Digitize()`:** Converts every `ElectronicChannel` passing its ASIC threshold into a `Hit` (`type`, `channelID`, `Q`, `t`, `dt`, `pos`, `saturated`).
- **`Clusterize()`:** Groups adjacent fired strips (allowing defined dead/gap rules) into `Cluster1D` objects, calculating:
  - Total cluster charge $Q_{\text{cl}} = \sum_i Q_i$ and cluster size $N_{\text{strips}}$;
  - **Charge Centroid (`CC`):** $x_{\text{CC}} = \sum_i Q_i x_i / \sum_i Q_i$;
  - **micro-TPC (`TPC`):** linear fit to $(x_i, z_i(t_i))$ for inclined tracks (`Get_TPC`, optional `Correction_Iso`).
- **`main_ana.C`:** Fits `h_Qind` with a bounded Landau distribution (with peak fallback to prevent negative MPV), `h_CC` and `h_TPC` residuals via `FitBoundedGaussian` (omitting ROOT's `"M"` flag to avoid Minuit status `4000` false fallbacks), and writes `summary.txt`.
  - *Expert note on spatial resolution (`h_CC`):* `h_CC` uses 100 bins over `[-2, 5] mm` (`70 µm/bin`) with `cc_min_sigma = 0.5 * bin_width = 35 µm`, clamping `summary.txt` `CCres` at `35 µm` whenever the true simulated core is narrower (`~16–25 µm`). Measure true residual widths directly from `tree` with fine (`5 µm`) binning when studying intrinsic spatial resolution.

---

# Part III — Expert Developer Reference

## 9. File-by-File & Function-by-Function Map (`src/`)

### `src/Common/` — Core Data Structures & Global Parameters

| File | Classes / Scope | Key Symbols & Responsibilities |
|---|---|---|
| `Common.h` | `namespace PARSIFAL2` | Compile-time & runtime `inline` parameters: `SEED`, time window (`n_ns`, `n_ns_buffer`), view enums (`Xview=1`, `Yview=2`, `Phiview=3`), ASIC codes (`APV=0`, `TIGER=1`, `TORA=2`), physics toggles (`Bfield`, `NO_Noise`, `NO_Saturation`, `NO_FFT`, `NO_Ion_Tail`, `NO_Resistive`, `NO_Capacitive`), resistive defaults (`Resistive_sq_MOhm=75.0`, `Resistive_d1_mm=0.050`, `Resistive_eps_r1=3.5`, `Resistive_hq_mm=0.085`), `Resistive_SubStrip_Bins=8`, `TORA_shaper_order=3`, `Gaussian_Noise_APV_TIGER=false`, `Recalib_Noise=false`, `Ion_Tail_Mode=1`, `Drift_Time_Slope=100.0`, `saturation_APV=1970`, and validated getters `Get_Effective_SubStrip_Bins()`, `Get_Effective_Ion_Tail_Mode()`, `Get_Effective_Drift_Time_Slope()`. |
| `ElectronicChannel.h` | `Waveform`, `ElectronicChannel` | **`Waveform`:** lightweight contiguous `std::vector<double>` replacing heap `TH1D*` with 1-based ROOT-compatible indexing (`GetNbinsX`, `GetArray`, `Reset`, `Get/Set/AddBinContent`, `FindBin`, `Fill`, `GetMaximum/Minimum/MaximumBin`, `Add`, `ToTH1D`).<br>**`ElectronicChannel`:** stores 13 per-strip `Waveform` stages (`raw`, `res`, `cur_buffer`, `cur`, `int`, `apv`, `tigE`, `tigT`, `tora`, etc.) plus `M` sub-strip `raw_sub` buffers with 32-bit `sub_active_mask` (`Fill_Time`, `Fill_Time_Sub`, `Reset`, `Reset_Time`, `Print_Time`, `Print_Time_APV/TIGER/TORA`). |
| `Position.h` | `Position` | 4D spacetime point `(x, y, z, t)` with getters/setters and utility distance methods. |
| `Primary.h` | `Primary` | Primary ionization cluster (`Position`, cluster ID, number of secondary electrons). |
| `Secondary.h` | `Secondary` | Individual electron (`Position`, primary parent ID, avalanche weight). |
| `Hit.h` | `Hit` | Digitized above-threshold channel (`type`, `channelID`, `Q`, `T`, `dT`, `Position`, `saturated`). |
| `Cluster.h` | `Cluster1D` | 1D reconstructed strip cluster (`type`, `size`, `Q`, `Hit` indices, `position_CC`, `position_TPC`, `t0`). |
| `PrintNTuple.h` | `namespace PARSIFAL2` | Boolean switches (`PrintNTuple_Ionio`, etc.) controlling optional verbose NTuple branches. |

### `src/Geometry/` & `src/Particle/` — Setup & Kinematics

| File | Class | Key Functions & Responsibilities |
|---|---|---|
| `Geometry.h/.C` | `Geometry` | Stores detector dimensionality, strip pitch (`pitch1/2`), strip counts (`nstrip1/2`), `driftgap` ($d_2$), and total thickness. Factory helpers: `Planar1D(...)`, `Planar2D(...)`, `RPhi(...)`. |
| `Particle.h/.C` | `Particle` | Represents an incident charged particle track (`particleID`, entry `Position`, `angleXZ`, `angleYZ`). Factory helpers: `Particle1D(...)`, `Particle2D(...)`. |

### `src/Ionization/`, `src/ElectronDrift/`, `src/DetectorGain/` — Gas Physics

| File | Class | Key Functions & Responsibilities |
|---|---|---|
| `Ionization.h/.C` | `Ionization` | Persistent `TRandom3` (`SEED + 101`). `UpdatePosition(Particle*)`, `Measure_PositionFinal()`, `PrimaryIonization()` (Poisson cluster generation along track), `SecondaryIonization(vector<Primary*>)` (200-entry secondary electron multiplicity CDF). |
| `ElectronDrift.h/.C` | `ElectronDrift` | Persistent `TRandom3` (`SEED + 303`). `Drift(vector<Secondary*>)` applies `Get_FinalPosition()` -> `Get_X/Y/Z/T()` using Garfield++ polynomials (`Get_Drift_X/Y/T`, `TemporalShiftDrift[1] = Get_Effective_Drift_Time_Slope()`) and `SpaceDiffFctr`/`TimeDiffFctr`. |
| `DetectorGain.h/.C` | `DetectorGain` | Persistent `TRandom3` (`SEED + 202`) + cached `TF1 *f_gain_eff`. `Gain(vector<Secondary*>)` and `Get_Gain()` draw per-electron avalanche multiplication factors. |

### `src/Resistive/` — Exact Riegler (2016) Multilayer Resistive Layer

| File | Class | Key Functions & Responsibilities |
|---|---|---|
| `Resistive.h/.C` | `Resistive` | Persistent `TRandom3` (`SEED + 505`).<br>• `BuildRieglerKernelTable(pitch, n_strip_max, max_dt, n_sub)`: computes the exact multilayer Fourier integral table `K(signed_step, m, dt)` in parallel using mirror symmetry and multiplicative exponential decay.<br>• `Resist()`: caches `cached_kernel_x/y` once per run; parallelizes over destination channel `jch` (`#pragma omp parallel for schedule(dynamic)`) and convolves only bitmask-active sub-strip bins (`sub_active_mask`) into `h_res` and `h_cur_buffer`.<br>• `Diffusion()` / `Get_FinalPosition()` / `Get_Diff_X/Y/Z/T()`: legacy Gaussian-smearing helper methods (retained for API compatibility). |

### `src/Readout/` — Frontend Electronics (APV25, TIGER, TORA)

| File | Class | Key Functions & Responsibilities |
|---|---|---|
| `Readout.h/.C` | `Readout` | Persistent `TRandom3` (`SEED + 404/+405`).<br>• **Channel mapping & current deposition:** `Initialize()`, `Define_View()`, `Define_ChannelID()`, `Get_ChannelID()`, `Induce_on_channel()` (deposits prompt + exponential/boxcar ion tail into `Fill_Time_Sub`), `Read()`, `Integrate_Charge()`, `Clean()`.<br>• **ASIC orchestration:** `Simulate_Electronics()` dispatches to `Simulate_APV()`, `Simulate_TIGER()`, `Simulate_TORA()` (initialized by `Initialize_APV/TIGER/TORA()`, `Update_param_TORA()`).<br>• **Signal processing:** `Background()` / `Background_APV()` (OpenMP-safe pre-seeded noise with sin/cos recurrence), `Integration()` / `Integration_APV()` (precomputed truncated shaper kernels: `APV_shaper`, `T_branch`, `E_branch`, `TORA_shaper`, `TORA_shaper_3ord`), `Filtering()` (cached `TVirtualFFT` band-pass), `Capacitive_Induction()` (`Capacitive_Induction_1/2`, `Get_T/Q_induced_1/2`), `Injection_External_Signal()`.<br>• **Feature extraction:** `Extract_Charge_Time()`, `Get_Charge/Time/dTime_APV()`, `Measure_Time_APV()` (Fermi-Dirac fit above threshold), `Get_Charge/Time/dTime_TIGER()`, `Get_Charge/Time/dTime_TORA()`, `Measure_Signal_Lenght()`. |

### `src/Signal/` & `src/Reconstruction/` — Pipeline Glue & Event Reconstruction

| File | Class | Key Functions & Responsibilities |
|---|---|---|
| `Signal.h/.C` | `Signal` | Owns `DetectorGain`, `ElectronDrift`, `Resistive`, `Readout`. `Generate_Signal(vector<Primary*>)` executes `Gain -> Drift -> Read -> Resist -> Simulate_Electronics` in sequence; exposes `Get_Channels()`, `Integrate_Charge()`, `Update_param_TORA()`, `Clean()`. |
| `Reconstruction.h/.C` | `Reconstruction` | `Digitize(vector<ElectronicChannel*>)` produces `Hit*` list; `Clusterize(vector<Hit*>)` builds `Cluster1D*` objects with CC and uTPC positions; `Get_TPC(Cluster1D*)` performs linear uTPC track fit; `Correction_Iso(...)` applies optional isochrone correction. |

### `src/main/` & `src/Plot/` — Executables & Plotting

| File | Class / Scope | Key Functions & Responsibilities |
|---|---|---|
| `Parsifal.h/.C` | `PARSIFAL` | Top-level event-loop manager (`TRandom3` at `SEED + 606`). `Initialization_rwell()` (plus `Initialization_tripleGEM()`, `Initialization_urtube()`), `Initialize_oFile()` (creates ROOT file, `TTree`, optional `apv_Qi_0..7`), `Run()` (executes `nShots` events + cleans per-event heap objects via `Clean()`), `Write_oFile()`, `Terminate()`, `FreeMemory()`, `Plot_PDF_Channels()`, `Update_param_TORA()`. |
| `main_sim.C` | `bin/Simulate` | Entry point `main()` + `PrintUsage()` (CLI parsing), `Run_i(folder, angle)` (reads 27-column `run_list.txt`, configures and runs `PARSIFAL`), `Write_InfoSim()` (writes `info_sim_angle<deg>.txt`), `FormatDateTime()`, `FormatHMS()`, `GetElectronicsName()`. |
| `main_ana.C` | `bin/Analysis` | Entry point `main()`, `Run_i(folder, angle, append)` (reads `run_angle<deg>.root`, fills and fits charge/cluster/residual histograms, writes `ana_angle<deg>.root` and `summary.txt`), `FitBoundedGaussian()`, `Check_File()`, `GetDataDir()`. |
| `src/Plot/HVscan.C` | ROOT macro | Official 11-page multi-panel PDF comparison of simulated APV25 and TIGER HV scans against embedded experimental reference curves. |

---

## 10. Engineering Invariants, Determinism & Extending PARSIFAL

Follow these battle-tested invariants whenever modifying PARSIFAL's C++/ROOT code:

### 10.1 OpenMP Thread Safety & Bit-for-Bit Reproducibility
1. **Never share a `TRandom3` across OpenMP threads:** Pre-generate `std::vector<UInt_t> seeds(n_ch)` sequentially before `#pragma omp parallel for`, then construct a stack-local `TRandom3 r_local(seeds[ich])` inside the loop.
2. **Parallelize over destination channels (`jch`):** In `Resistive::Resist()`, each OpenMP thread writes exclusively to its own destination `Waveform`, eliminating write races without locks.
3. **Distinct per-module RNG offsets when `SEED > 0`:** Always seed persistent module RNGs once at construction (`SEED ? SEED + offset : 0`): Ionization `+101`, DetectorGain `+202`, ElectronDrift `+303`, Readout `+404/+405`, Resistive `+505`, PARSIFAL `+606`, plus `gRandom->SetSeed(SEED)` in `main_sim.C`.
4. **Verify multi-thread determinism:** After any C++ change, confirm identical results at 1 and 2 threads:
   ```bash
   bash tests/regression_test.sh --threads 2
   bash tests/regression_test.sh --threads 1
   ```

### 10.2 ROOT & Memory-Safety Rules
1. **1-based bin indexing (`1..N`):** Both `Waveform` and `TH1D` reserve index `0` for underflow and `N+1` for overflow.
2. **Detach temporary `TH1D` objects:** Always call `h->SetDirectory(nullptr)` on temporary `TH1D`s so `TFile::Close()` never double-frees them.
3. **Never call destructors manually (`ptr->~Class()`):** Always use `delete ptr;` and initialize raw pointer members to `nullptr`.
4. **Never call `GetYaxis()->SetRangeUser()` on computation histograms:** In ROOT 6 this pins `GetMaximum()` to `ymax` permanently (use it only on temporary plotting histograms).
5. **No-argument `TF1::GetRandom()` and `"N0"` on `Fit()`:** Calling `f->GetRandom()` caches the CDF; `"N0"` suppresses canvas creation inside simulation loops; omit `"M"` on bounded `TH1::Fit` calls (use `"WQBN0"`).
6. **`SetBinContent` histograms (`apv_Qi_0..7`):** Always test `Integral() > 0`, never `GetEntries() > 0`.
7. **X-view convention & `std::vector<bool>`:** 1D X-strip hits/clusters have `type == 1`; never push negative sentinel integers (`-1`, `-999`) into `std::vector<bool>` (push `false`).

### 10.3 Checklist for Adding a New Parameter or Physics Feature
1. Declare the runtime flag or default parameter as `inline` in `src/Common/Common.h` (use English comments for all new/edited code).
2. Gate any experimental physics extension behind a runtime flag so default behavior remains reproducible.
3. Wire CLI parsing in `src/main/main_sim.C` (`PrintUsage`, `main`, and `Write_InfoSim` so it is recorded in `info_sim_angle<deg>.txt`).
4. Propagate setters through `PARSIFAL` (`src/main/Parsifal.h/.C`) -> `Signal` (`src/Signal/Signal.h/.C`) -> target physics/readout module.
5. Rebuild cleanly (`PARSIFAL=$PWD make -j8 all`) and verify **0 errors and 0 `-Wall` warnings**.
6. Run `bash tests/regression_test.sh`; if the physics change is intentional and validated, refresh the baseline with `bash tests/regression_test.sh --update-baseline` and cross-check `--threads 1` vs `--threads 2`.
