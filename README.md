# PARSIFAL

**PARSIFAL** is a C++/ROOT parameterized Monte Carlo simulator for Micro-Pattern Gaseous Detectors (MPGDs), covering ionization, electron drift and diffusion, gas amplification, exact multilayer resistive charge induction, front-end ASIC response (**APV**, **TIGER**, **TORA**), and 1D cluster reconstruction (Charge Centroid and µTPC).

> **Full User & Developer Documentation:** See [PARSIFAL_GUIDE.md](PARSIFAL_GUIDE.md) for the complete tutorial, `run_list.txt` and CLI reference, end-to-end physics pipeline, file-by-file and function-by-function code map, and OpenMP/ROOT engineering invariants.

## Authors
<ul>
<li>Riccardo Farinelli          <rfarinelli@bo.infn.it></li>
<li>Lia Lavezzi                 <lia.lavezzi@to.infn.it></li>
<li>Francesco Chiapponi         <chiappon@bo.infn.it></li>
</ul>
All rights reserved.

## License
For the licensing terms see `$PARSIFAL/LICENSE` (GNU GPLv3).

---

## Features & Simulation Pipeline

- **Supported detectors:** µ-RWELL (Planar 1D, default active setup), triple-GEM (Planar 2D, with/without magnetic field), µRTube (`R-Phi`).
- **Supported front-end ASICs:** `0` = **APV**, `1` = **TIGER**, `2` = **TORA**.
- **Physics & readout chain:**
  1. Primary & secondary ionization (`Ionization`, Garfield++-parametrized gas mixtures: `Ar:iC4H10 90:10` and `Ar:CO2:CF4 45:15:40`).
  2. Electron drift and spatial/temporal diffusion (`ElectronDrift`).
  3. Gas multiplication (`DetectorGain`, Polya/histogram sampling).
  4. Fast (electron) + slow `Box + Exponential` ion-tail signal induction (`Ion_Tail_Mode = 2`) and exact multilayer resistive charge dispersion (`Resistive`: **W. Riegler, JINST 11 (2016) P11002** with bitmask-gated `M = 8` sub-strip integration).
  5. White noise with pre-$t_0$ buffer, optional FFT bandpass filtering, shaper convolution, saturation, and digitization (`Readout`).
  6. Hit finding and 1D clustering with Charge Centroid (CC) and µTPC reconstruction (`Reconstruction`).
- **Parallelism:** OpenMP multi-threading (`-O3 -fopenmp`, optional `NATIVE=1` for `-march=native`).

## Branches

| Branch | Description |
| :--- | :--- |
| `triplegem` | Legacy triple-GEM simulation code |
| `main` | µ-RWELL simulation with ion tail, T2K resistive dispersion, white noise, and OpenMP |
| `Tora` | TORA ASIC integration, FFT filtering, independent rise/trail thresholds, APV/TIGER tuning |
| `Parsifal-AI` | Exact Riegler (2016) multilayer resistive model (`M = 8` sub-strip), calibrated Gaussian white-noise control (`src/Electronics/noise_calib.txt`), default TORA 3rd-order shaper, noise-only hit rate tracking, analytical WLS µTPC reconstruction & `T0`/`Eff_TPC` analysis, physics/OpenMP/ROOT bugfixes, `Waveform` & kernel optimizations, clean 27-column `run_list.txt` (282 runs), `FitBoundedGaussian` analysis fix, runtime CLI flags, `-MMD -MP` build, `info_sim_angle<deg>.txt`, official `src/Plot/` suite (`HVscan.C`, `AngleScan.C`, APV/TIGER reference scripts), deterministic regression tests, and `PARSIFAL_GUIDE.md` |

---

## Requirements

- A working installation of [ROOT 6](https://root.cern.ch/) (C++17).
- `g++` with OpenMP support (`-fopenmp`).

## Quick Start (HOWTO)

```bash
# 1. Load ROOT environment
source $ROOTSYS/bin/thisroot.sh

# 2. Enter the PARSIFAL directory and generate bash_PARSIFAL
cd /path/to/PARSIFAL
source init_PARSIFAL.sh

# 3. Load PARSIFAL environment variables and aliases
source bash_PARSIFAL

# 4. Build Simulate and Analysis (Makefile tracks .h dependencies automatically via -MMD -MP)
parsifal -m        # incremental build
# parsifal -M      # full clean rebuild

# 5. Show available commands
parsifal -h
```

### Running Simulations, Analysis & Plots

```bash
# Run simulation + analysis at 0 deg (1-event sanity configs)
parsifal -S 2 0    # APV
parsifal -S 1 0    # TIGER
parsifal -S 0 0    # TORA

# Run analysis only / open ROOT output
parsifal -A <runID> [angle]
parsifal -O <runID> <angle>

# Run simulation with optional runtime CLI overrides (no recompile needed)
./bin/Simulate 36 0 --nevents 100 --seed 12345 --no-noise 0 --tora-shaper 1

# Run deterministic 3-ASIC regression test suite, full verification suite, or GUI
parsifal -t        # deterministic 3-ASIC regression test (2 threads)
parsifal -T        # full suite: run_list validate + OpenMP 1T/2T regression + 3-ASIC smoke
parsifal -s        # 1-event 3-ASIC smoke test (runs 0, 1, 2 at 0 deg)
parsifal -v        # validate run_list.txt schema and duplicate IDs
parsifal -g        # open PyQt5 run_list.txt GUI generator (tools/run_list_gui.py)

# Generate HV scan comparison PDFs against experimental APV/TIGER data (or TORA simulation-only)
root -l -b -q 'src/Plot/HVscan.C("APV", "30-39:Riegler Standard (30-39)", "APV_std")'
root -l -b -q 'src/Plot/HVscan.C("TIGER", "10-24:Riegler Standard (10-24)", "TIGER_std")'
root -l -b -q 'src/Plot/HVscan.C("TORA", "50-59:TORA 3rd-order (50-59)", "TORA_std")'

# Run full official APV/TIGER reference bundles (HV scan + Q(t) + per-HV distributions)
MPLCONFIGDIR=/tmp/mpl python3 src/Plot/compare_APV_reference.py --runs 30-39 --label "Riegler Std" --tag APV_std
MPLCONFIGDIR=/tmp/mpl python3 src/Plot/compare_TIGER_reference.py --runs 10-24 --label "Riegler Std" --tag TIGER_std

# Generate angular scan comparison PDF (CC vs uTPC, Eff_TPC, sigma_t0)
root -l -b -q 'src/Plot/AngleScan.C("40:1 mm;41:3 mm;42:6 mm;43:10 mm", "APV_gaps")'
```

---

## Configuration (`run_list.txt`)

Each numeric row in `run_list.txt` specifies a **27-column** run configuration:

| Col | Name | Description / Unit | Col | Name | Description / Unit |
|---:|---|---|---:|---|---|
| 0 | `Run` | Run ID | 14 | `APV_ped` | APV pedestal std |
| 1 | `nEvt` | Number of events | 15 | `APV_thr` | APV threshold factor |
| 2 | `GainFctr` | Gain tuning factor | 16 | `TIGER_E_fC_thr` | TIGER E-branch threshold [fC] |
| 3 | `SpaceDiffFctr` | Spatial diffusion factor | 17 | `TIGER_T_fC_thr` | TIGER T-branch threshold [fC] |
| 4 | `TimeDiffFctr` | Temporal diffusion factor | 18 | `TORA_thr_rise` | TORA rising threshold [fC] |
| 5 | `Resistive_sq_MOhm` | DLC surface resistivity $R_\square$ [M$\Omega$/sq] | 19 | `TORA_thr_trail` | TORA trailing threshold [fC] |
| 6 | `Resistive_d1_mm` | Insulator thickness $d_1$ [mm] | 20 | `TORA_gain` | TORA gain [mV/fC] |
| 7 | `Resistive_eps_r1` | Insulator relative permittivity $\varepsilon_{r1}$ | 21 | `TORA_tau` | TORA shaping time $\tau$ [ns] |
| 8 | `Resistive_hq_mm` | Avalanche height $h_q$ above DLC [mm] | 22 | `FFT_fmin` | FFT high-pass cutoff [Hz] |
| 9 | `DetGain` | Mean detector gain | 23 | `FFT_fmax` | FFT low-pass cutoff [Hz] |
| 10 | `Noise_fC` | Input white noise [fC] | 24 | `Electronics` | `0`=APV, `1`=TIGER, `2`=TORA |
| 11 | `Thr_fC` | General threshold [fC] (APV) | 25 | `Strip_Pitch` | Strip pitch [mm] |
| 12 | `IT_Length` | Ion tail length [ns] | 26 | `Drift_Gap` | Gas drift gap thickness [mm] (`6.0` default) |
| 13 | `IT_ratio` | Slow (ion) signal fraction | | | |

### Runtime CLI Flags & Simulation Switches

- **Runtime CLI options** (`./bin/Simulate <runID> <angle> [options]`):
  `--seed <U>`, `--nevents <N>`, `--bfield <0|1>`, `--no-noise <0|1>`, `--no-sat <0|1>`, `--no-fft <0|1>`, `--plot-hits <0|1>`, `--plot-apv-qt <0|1>`, `--tora-shaper <1|3>`, `--tora-shaper-cc <0|1>`, `--tora-tot-charge <0|1>`, `--delta-rays <0|1>`, `--delta-ray-max-e <N>`, `--cathode-delta <0|1>`, `--cathode-delta-prob <p>`, `--microwell-pitch <mm>`, `--tiger-thr-sigma <fC>`, `--gaussian-noise <0|1>`, `--apv-series-noise <0|1>`, `--recalib-noise <0|1>`, `--apv-clock-jitter <0|1>`, `--resistive-sq <MOhm/sq>`, `--resistive-d1 <mm>`, `--resistive-eps <val>`, `--resistive-hq <mm>` (aliases `--riegler-*`), `--fe-coupling <0|1>`, `--resistive-d2 <mm>`, `--resistive-eps2 <val>`, `--strip-width <mm>`, `--strip-length <cm>`, `--fanout-length <cm>`, `--fe-rin <Ohm>`, `--fe-cin <pF>`, `--fr4-underpass <0|1>`, `--fe-sat-collapse <0|1>`, `--fe-qsat <fC>`, `--fe-qsat-k <val>`, `--apv-sat-undershoot <0|1>`, `--dlc-self-charging <0|1>`, `--strip-pitch <mm>`, `--crosstalk <0..0.25>`, `--substrip-bins <N>`, `--ion-tail-mode <0|1|2>`, `--it-length <ns>`, `--it-box <ns>`, `--it-tail <ns>`, `--it-ratio <0..1>`, `--gain-fctr <val>`, `--det-gain <val>`, `--gain-slope <beta>`, `--gain-pivot <G0>`, `--noise-fc <fC>`, `--apv-ped <fC>`, `--apv-thr <val>`, `--tiger-thr-e <fC>`, `--tiger-thr-t <fC>`, `--space-diff <val>`, `--drift-slope <ns/cm>`, `--drift-gap <mm>`, `--apv-sat <ADC>`, `--t0-tpc <ns>`, `--cluster-dt <ns>`, `--dead-strip <N>`.
- **Default switches (`src/Common/Common.h`):** stage bypass flags `NO_PrimaryIonization`, `NO_SecondaryIonization`, `NO_Gain`, `NO_Drift`, `NO_Resistive`, `NO_Readout`, `NO_Saturation`, `NO_Noise`, `NO_FFT`, `NO_Capacitive`, `NO_Hit`, `NO_Cluster`, `NO_uTPC_Correction`, `NO_Ion_Tail` (`false` = active, `true` = bypassed), `GlobalOpt2` resistive & ion-tail defaults (`Resistive_sq_MOhm = 82.5`, `Resistive_d1_mm = 0.050`, `Resistive_eps_r1 = 3.5`, `Resistive_hq_mm = 0.103`, `Capacitive_Crosstalk = 0.0`, `Resistive_SubStrip_Bins = 8`, `Ion_Tail_Mode = 2` box+exp with `Ion_Tail_Box_ns = 23.1` and `Ion_Tail_Exp_ns = 32.0`, `Drift_Time_Slope = 100.0`), unified R3+R4 FE & 3D µ-RWELL stratigraphy coupling (`Enable_FE_Coupling = false` by default, `Resistive_d2_mm = 0.050`, `Resistive_eps_r2 = 2.86`, `Strip_Length_cm = 40.0`, `Fanout_Length_cm = 10.0`), physics & ASIC defaults (`Enable_Delta_Rays = true`, `Enable_Cathode_Delta_Rays = true`, `Cathode_Delta_Prob = 0.046`, `MicroWell_Pitch_mm = 0.140`, `TIGER_Thr_Sigma_fC = 1.8`, `TORA_shaper_order = 3`, `Gaussian_Noise_APV_TIGER = true`, `APV_Clock_Jitter = false`, `Recalib_Noise = false`), reconstruction defaults (`TPC_min_hit = 3`, `extra_gap_range = 1.5`, `T0_TPC_Override = -1.0` auto, `Cluster_Max_dT_ns = 250.0`), `fast_simulation`, `Bfield`, `SEED`, `Print_Plot_Above_Thr` (`false` by default), `n_ns`, `n_ns_buffer`.

## Output Files (`data/<runID>/`)

- `run_angle<deg>.root`: ROOT `TTree` (`tree`) with ionization, channel, hit, and 1D cluster branches.
- `info_sim_angle<deg>.txt`: human-readable run report with start/end timestamps, simulation and total elapsed time, OpenMP threads, decoded `run_list.txt` parameters, noise-only hit rate summary, and runtime flags.
- `summary.txt`: reconstructed analysis metrics (12 columns: `Angle`, `Qind MPV`, `Qread`, `RatioQ`, `Size`, `CCres`, `TPCres`, `T0res`, `Eff`, `Eff_TPC`, `CCres_RMS`, `CCres_DG`).

## Known Limitations & Future Upgrades

- Validate TORA HV scans (Riegler 2016 exact model, 3rd-order shaper) against upcoming experimental test-beam data.
- Study delta-ray emission in primary ionization to account for intrinsic spatial resolution and high-gain cluster-size broadening observed at high HV (`660–680 V` on TIGER).
- Extend ionization parameterizations beyond muons in `Ar:iC4H10 (90:10)` and `Ar:CO2:CF4 (45:15:40)`.
- Move detector setup selection (triple-GEM / µ-RWELL / µRTube) to runtime configuration.

---

## ChangeLog

### 2026-12-16
- **R5 v2 Default Promotion, 1k High-Stat Validation & TB2021/TB2022 Official Plot Modes:**
  - `src/Common/Common.h`, `src/main/main_sim.C`, `run_list.txt`: promoted R5 v2 physics configuration to default (`Enable_FE_Coupling = true`, `Resistive_sq_MOhm = 45.0`, `Resistive_d1_mm = 0.100`, `Resistive_eps_r1 = 4.2`; production runs `10-59` updated to `GainFctr = 3.30`, `APV_ped = 0.85` on APV `30-43`).
  - `tests/baseline.json`: regenerated deterministic regression baseline for R5 v2 defaults and verified bit-for-bit reproducibility across `--threads 2` and `--threads 1` (`4/4 PASS`).
  - `src/Plot/HVscan.C`: added official `TB2021` (`R_sq = 10/40/80 MOhm/sq` at `660 V`) and `TB2022` (`pitch = 0.4/0.8/1.2/1.6 mm` at `680 V`) experimental reference datasets and 4-page parameter-scan output modes.
  - High-statistics validation (`N = 1000` events/run): APV `30-39` (`S_RMSE = 0.315`, `R_RMSE = 7.6 µm`, `RMSE_Qt = 0.0087`), TIGER `10-24` (`S_RMSE = 0.175`, `E_RMSE = 0.060`), TORA `50-59`, TB2021 (`S_RMSE = 0.375`, `R_RMSE = 5.4 µm`), and TB2022 (`R_RMSE = 20.5 µm`, `E_RMSE = 0.018`).
- **R5 v2: Per-Channel CSA Saturation Ballistic Headroom, APV25-S1 Saturation Undershoot & 2D Local DLC Self-Charging (`--fe-coupling 1`):**
  - `src/Common/Common.h`, `src/main/main_sim.C`: added `FE_Q_sat_Ballistic_Factor = 1.15` (`--fe-qsat-k <val>`), `Enable_APV_Sat_Undershoot = true` (`--apv-sat-undershoot <0|1>`), and `Enable_DLC_SelfCharging = true` (`--dlc-self-charging <0|1>`), all active when `--fe-coupling 1`.
  - `src/Readout/Readout.h`, `src/Readout/Readout.C`: added `Sample_Channel_Params()` (preserving `--fe-coupling 0` RNG sequence); updated `Apply_FE_Coupling()` to clamp per-channel CSA saturation at `k_bal * q_sat_ch[i]` with a one-sided complementarity clamp (blocking only `I_csa > 0`), restoring APV (`67.0 fC`) and TIGER (`47.7–50.8 fC`) saturation peaks and upper tails; added causal rail-bounded APV25-S1 saturation undershoot recovery (`u_max = 0.150 * q_sat`) in `Get_Charge_APV()`, reproducing the `-0.014..-0.017` negative `Q(t)` tail at `500–675 ns`.
  - `src/Signal/Signal.C`: implemented zero-free-parameter 2D diffusive local DLC self-charging during drift for µ-RWELL (`setup == 1`, `r0 = 25 µm`, `beta = 0.02174 /V`, Top-Cu + FR4 stratigraphy), suppressing the high-HV (`660–680 V`) `+10..15%` charge excess on both APV and TIGER without altering low-HV efficiency.
  - Verified 0 `-Wall` warnings, bit-for-bit `make test` regression with `--fe-coupling 0`, and full 200-event validation (`R5_v2_200`: `APV 30–39` `S_RMSE = 0.323`, `RMSE_Qt = 0.0084`; `TIGER 10–24` `S_RMSE = 0.246`, `E_RMSE = 0.049`, saturation peak `48.2 fC` mean / height `0.243` vs Exp `0.252`).
- **R5 Physics Closure: Fan-out Capacitance Fix, 3D FR4 Substrate Gap-Underpass & Nonlinear CSA Virtual-Ground Collapse (`--fe-coupling 1`):**
  - `src/Common/Common.h`: fixed `C_gnd_fan` coefficient (`0.95 -> 0.098 * L_fan + 1.5` pF, matching R0(b) 3D Elmer ungrounded FR4 fan-out); added `Enable_FR4_Underpass = true` (`--fr4-underpass <0|1>`), `Enable_FE_Sat_Collapse = true` (`--fe-sat-collapse <0|1>`, active when `--fe-coupling 1`), and `FE_Q_sat_fC = -1.0` (`--fe-qsat <fC>`, auto `APV = 67`, `TIGER = 49`, `TORA = 65` fC).
  - `src/Resistive/Resistive.h`, `src/Resistive/Resistive.C`: when `Enable_FE_Coupling && Enable_FR4_Underpass`, reduced effective `c_DLC` by `max(0.25, 1 - 0.37*(1 - w/p))` (`-23.1%` at `p = 0.40 mm, w = 0.15 mm`) and applied a charge-conserving symmetric 3D Elmer weighting tail across strip indices `±1..±4` scaled by `((1 - w/p)/0.625)^2`.
  - `src/Readout/Readout.C`: in `Readout::Apply_FE_Coupling()`, added nonlinear CSA virtual-ground collapse (`g_d = 0`, `I_csa = 0` with banded Cholesky re-factorization when `Q_csa[i] >= Q_sat`), redirecting excess charge through inter-strip mutual capacitance `C_m1/C_m2` to unsaturated neighbors.
  - Verified 0 `-Wall` warnings, bit-for-bit `make test` regression with `--fe-coupling 0`, and full 200-event HV scans (`APV 30–39`: `chi2S/10 = 1.013`, `R_RMSE = 10.1 µm`, `RMSE_Qt = 0.0093`; `TIGER 10–24`: `S_RMSE(6+) = 0.086`, `S(Q) RMSE = 0.184`, `R_RMSE = 25.8 µm`), while preserving TB2022 wide-pitch (`0.4–1.6 mm`) resolution.

### 2026-12-15
- **R3+R4 Unified Front-End Capacitive Coupling & 3D µ-RWELL Stratigraphy (`--fe-coupling <0|1>`, default `0`):**
  - `src/Common/Common.h`, `src/main/main_sim.C`, `tools/run_list_gui.py`: added `--fe-coupling <0|1>` (default `0` preserving bit-for-bit `GlobalOpt2` regression), `--resistive-d2 <mm>` (`0.050`), `--resistive-eps2 <val>` (`2.86`), `--strip-width <mm>`, `--strip-length <cm>` (`40.0`), `--fanout-length <cm>` (`10.0`), `--fe-rin <Ohm>`, `--fe-cin <pF>`, and `--strip-pitch <mm>`, plus `Compute_Strip_Capacitances(pitch_mm)` calibrated within 1–3% to Elmer 3D perforated Top-Cu + bottom GND + fan-out + Panasonic connector.
  - `src/Resistive/Resistive.C`: when `Enable_FE_Coupling = true`, switched Riegler upper AC ground plane to perforated Top-Cu (`d2 = Resistive_d2_mm`, `eps_r2 = Resistive_eps_r2`, `hq_eff = 0.4*d2`) with updated adaptive `n_strip_resistive` and kernel cache invalidation.
  - `src/Readout/Readout.C`: added `Readout::Apply_FE_Coupling()` solving the coupled multi-strip Maxwell capacitance + CSA input ODE via Backward-Euler (`dt = 1 ns`) and exact banded pentadiagonal Cholesky (`L * L^T = M`), naturally reproducing TB2022 wide-pitch (`0.4–1.6 mm`) charge drop and spatial resolution degradation.
- **R0 First-Principles Crosstalk Closure (`ExternalSim/`) & R1 Reconstruction/APV25/Analysis Cleanup:**
  - Added `ExternalSim/` to `.gitignore` to track persistent external simulation studies (Gmsh/Elmer 3D, Garfield++, Magboltz, circuit ODEs) locally without bloating git; completed first-principles R0(a/b/c) studies (`ExternalSim/20261214_R0_crosstalk_elmer3d_garfield/`).
  - `src/Common/Common.h`, `src/main/main_sim.C`, `src/Readout/Readout.C`: made `dead_strip` runtime-configurable via `--dead-strip <N>` (default `2`), set `e_noise_amplitude_APV = 0.0` fC (total APV25 ENC directly from `Noise_fC`), added `--apv-ped <fC>` (`0` = auto-sync MMDAQ v1 `Pedestal_stddev` to `Noise_fC`), and restored experimental `APV_thr = 0.8` on baseline APV25 runs `30–39` in `run_list.txt` (and `tools/run_list_gui.py`).
  - `src/main/main_ana.C`: added unbinned fiducial residual shape study (`f_size1`, excess kurtosis, skewness, double-Gaussian `chi2/ndf`, fiducial RMS vs `pitch/sqrt(12)`) with `[CCres_DG]` diagnostics and automatic fallback to fiducial RMS for flat-topped/box-like distributions or failed double-Gaussian fits.
  - Refreshed `tests/baseline.json` (`REGRESSION CHECK PASSED` on all 4 deterministic cases) and synchronized `README`, `README.md`, `PARSIFAL_GUIDE.md`, and `ChangeLog`.

### 2026-12-11
- **PyQt5 `run_list.txt` GUI Generator & Expanded `PARSIFAL.sh` Test Suite:**
  - Added `tools/run_list_gui.py` (PyQt5 desktop GUI with 9 physics-organized tabs displaying all `run_list.txt`, CLI/`Common.h`, and fixed physics/ASIC parameters, template loader, Single Run & Scan generator with presets and 2-column coupled sweeps, live validation, and CLI command export).
  - Extended `PARSIFAL.sh` with `-g` (launch GUI), `-T` (full verification suite: `run_list.txt` validation + OpenMP 1T/2T regression + 3-ASIC smoke), `-s` (1-event 3-ASIC smoke test), `-v` (`run_list.txt` validation), and `-u` (refresh `tests/baseline.json`).
  - Updated `PARSIFAL_GUIDE.md`, `README.md`, `README`, and `ChangeLog` with dedicated sections on automated tests and GUI usage.
- **Promote `GlobalOpt2` Multi-Parameter Tuning to Standard Default & New CLI Overrides:**
  - Added 8 CLI overrides (`--crosstalk`, `--det-gain`, `--gain-slope`, `--gain-pivot`, `--noise-fc`, `--apv-thr`, `--tiger-thr-e`, `--tiger-thr-t`) in `Common.h` / `main_sim.C` / `Resistive.C`.
  - Promoted the 14-parameter joint APV25 + TIGER optimum (`GlobalOpt2`, keeping physical `SpaceDiffFctr = 1.0`, `Enable_Delta_Rays = true`, `Capacitive_Crosstalk = 0.0`) to standard defaults: `Resistive_sq_MOhm = 82.5`, `Resistive_hq_mm = 0.103`, `Ion_Tail_Box_ns = 23.1`, `Ion_Tail_Exp_ns = 32.0`, `TIGER_Thr_Sigma_fC = 1.8`.
  - Updated all 35 standard baseline runs (`10–24`, `30–39`, `50–59`) in `run_list.txt` (`GainFctr = 2.75`, `SpaceDiffFctr = 1`, `Resistive_sq_MOhm = 82.5`, `Resistive_hq_mm = 0.103`, `IT_ratio = 0.75`; APV `APV_thr = 0.77`, `Noise_fC = 0.5`; TIGER `thr = 6.4 fC`, `Noise_fC = 0.7`, HV slope `beta = 0.97` around `G0 = 1150`).
  - Verified 500-event APV25 + TIGER HV scans (`Loss`: `18.88 -> 9.47`, `-50%`; APV `S_RMSE = 0.126`, `Q(t) RMSE = 0.0090`, `R_RMSE = 15.8 µm`; TIGER `Q_rel = 5.4%`, `S_RMSE = 0.133`, `S(Q) RMSE = 0.167`, `R_RMSE = 20.0 µm`) and refreshed `tests/baseline.json` (deterministic on `--threads 1` and `--threads 2`).

### 2026-12-10
- **Promote Garfield++ 3D Ab-Initio `Box + Exp` Ion Tail to Standard Default:**
  - Implemented exact `O(N)` `Box + Exponential` ion tail (`Ion_Tail_Mode = 2`, `--it-box`, `--it-tail`) fitted from 3D Garfield++ + Elmer µ-RWELL simulations in Ar/CO2/CF4 (45/15/40) and promoted it to standard default (modes `1` exponential and `0` boxcar remain selectable).

### 2026-12-08
- **Trim `run_list.txt` to Baseline Runs (`0–59`) & Merge to `main`:** removed parametric scan blocks `>= 60` (`42` validated baseline numeric runs retained).
- **TORA Unified Ion Tail, `--apv-clock-jitter` Toggle & 30 µm Telescope Quadrature Default:**
  - Updated TORA HV/parametric scan blocks (`50–119`, `210–259`) in `run_list.txt` to unified ion-tail physics (`IT_Length = 35 ns`, `IT_ratio = 0.85`; `50–119` baseline `nEvt = 1000`, `Noise_fC = 1.0`, `TORA_thr = 6.0`).
  - Added `--apv-clock-jitter <0|1>` (`APV_Clock_Jitter = false` default) in `Common.h` / `Readout.C` / `main_sim.C`.
  - Enabled `sigma_tel_um = 30.0` µm tracking-telescope quadrature by default in `src/Plot/HVscan.C` and `src/Plot/AngleScan.C` (CC and µTPC) with clean `"Spatial resolution [#mum]"` Y-axis labels.
  - Refreshed `tests/baseline.json` (`N=50`, 4 cases) and verified bit-for-bit OpenMP determinism (`--threads 1` and `--threads 2`).
- **Unified APV25 & TIGER Standard Tuning (`run_list.txt`), `HVscan.C` Y-Axis & Baseline Refresh:**
  - Updated standard APV25 (`30–39`) and TIGER (`10–24`) HV scan blocks in `run_list.txt` to the unified physics tuning (`IT_Length = 35 ns`, `IT_ratio = 0.85`, constant `GainFctr = 2.65`, Riegler 2016 resistive parameters; APV25 `APV_ped = 1.15`; TIGER single-exponential `DetGain(HV)` with `beta = 0.0144 V^-1`), and removed temporary tuning blocks (`300–344`, `282` validated numeric runs).
  - Simplified the spatial resolution Y-axis label in `src/Plot/HVscan.C` to `"Spatial resolution [#mum]"`.
  - Refreshed `tests/baseline.json` (`N=50`, 4 cases) and verified bit-for-bit OpenMP determinism (`--threads 1` and `--threads 2`).

### 2026-12-05
- **Audit Phase P0 (Makefile hardening & critical physics/readout/plot bugfixes):**
  - Hardened `Makefile` (`PARSIFAL ?= $(CURDIR)`, order-only dirs for `make -j`, `:=` on `root-config`, `LDLIBS` link order, `-O3` + optional `NATIVE=1`, `make test` wired to `tests/regression_test.sh`).
  - Replaced diverging `Setup == 1` cubic diffusion polynomials in `ElectronDrift` with physical Fick's law $\sigma(z)=\sqrt{\sigma_0^2+D^2 z}$, aligned `Setup == 0` `z`-inversion in `Get_X`/`Get_Y`, and added a clean error guard for `--bfield 1` on `Setup == 1`.
  - Fixed TIGER `T_fine` unit bug (`50 ps` fine TDC interpolation, eliminating the `±3.1 ns` sawtooth), APV25 timing (event-common `Uniform(0, 25 ns)` clock phase in `Integration()`, bin-centered Fermi-Dirac fit stopping at the peak, removing per-strip `7.12 ns` jitter), fixed per-channel saturation across APV/TIGER/TORA (non-zero deterministic seed for `ich == 0`, TIGER `> q_peak`, TORA slow-tail clamping at `maxbin`, `max(thrRise, thrTrail)` in-situ noise threshold, complete `ElectronicChannel::Reset()`).
  - Fixed `AngleScan.C` (`g_cc` double-free, negative angles, per-angle `DetectEventCount`, `T0res` errors), `HVscan.C` (`T0res` errors with `Eff * n_evt`, `use_res_rms`/`min_hv_res` coherence, `Eff > 0` guards, safe `:` label parsing, memory cleanup), and `PARSIFAL.sh` (non-destructive `-S`, `Eff_TPC` header in `-A`, `-t` flag).
  - Refreshed `tests/baseline.json` and verified 0 `-Wall` warnings and bit-for-bit OpenMP determinism (`--threads 1`, `--threads 2`, `make test`).
- Updated `.gitignore` (`src/Plot/*` with explicit exceptions) to track all official plotting macros/scripts (`AngleScan.C`, `compare_APV_reference.py`, `compare_TIGER_reference.py`, `plot_APV_Qt.py`, `plot_APV_dists.py`, `plot_TIGER_dists.py`) and experimental reference PDFs in git while keeping `src/Plot/__pycache__/` ignored.
- Synchronized `README.md`, `README`, `PARSIFAL_GUIDE.md`, and `ChangeLog` with the current codebase, `run_list.txt` (`282` runs), CLI flags, `TTree` branches, and plotting tool signatures.

### 2026-12-04
- Extended `src/Plot/HVscan.C` with backward-compatible optional parameters (`min_hv_res`, `res_ymax`, `use_res_rms`, `hv_xmin`, `use_res_dg`, `sigma_tel_um`) and `DetectStripPitch()` / `ComputeCCResidualRMS()` helpers for truncated CC residual-RMS mode, double-Gaussian effective resolution (`CCres_DG`), optional tracking-telescope quadrature (`sigma_tel_um`), and low-HV resolution filtering.

### 2026-12-03
- Overhauled µTPC reconstruction (`Reconstruction.{h,C}`, `Common.h`, `Parsifal.C`, `main_sim.C`): derived µ-RWELL drift velocity from `10.0 / Get_Effective_Drift_Time_Slope()`, added per-ASIC default `T0_TPC` (`197 / 195 / 215 ns`) with `--t0-tpc <ns>` override, replaced `z(x)` `TGraphErrors::Fit` with analytical weighted least-squares `x(z) = a + b*z`, raised `TPC_min_hit = 3` and `extra_gap_range = 1.5 mm`, and scaled diagnostic plots to `gap`.
- Upgraded `src/main/main_ana.C` with `MeasureHitTimeT0()` boxcar fit, `0–500 ns` `h_time0` core Gaussian fit, bounded `h_TPC` fit (`size >= 3`, excluding `-9999`), normal-incidence-only `500 µm` CC efficiency guard, and 10th `summary.txt` column `Eff_TPC`; updated `tests/check_regression.py` (`>= 9` cols) and refreshed `tests/baseline.json` (deterministic on 1 and 2 OpenMP threads).
- Added `src/Plot/AngleScan.C` and 3 time-resolution pages (`sigma_t0` vs `Q / Gain / HV`, up to 14 pages total) in `src/Plot/HVscan.C`.
- Added APV25 drift-gap scan (`40–43`, `1–10 mm`), APV25 pitch-scan blocks (`260–299`, `0.4–1.6 mm`), TORA parametric HV scan blocks (`60–259`), and TORA `tau = 25, 50, 250 ns` entries in `src/Electronics/noise_calib.txt` (`282` total numeric runs in `run_list.txt`).

### 2026-12-02
- Added noise-only fired-strip tracking and end-of-run noise rate reporting across all 3 ASICs (`ElectronicChannel::noise_only_hit`, `Readout::Accumulate_Noise_Hits()`, `NoiseReport` exposure & Poisson / 90% C.L. rates, `TTree` branches `channel_noise_only_hit` and `n_noise_hits`, stdout + `info_sim_angle<deg>.txt`).
- Extended `src/Plot/HVscan.C` with `mode = "TORA"` (`520–670 V`, default `50-59`) and `bool plot_exp = true` (auto-disabled for TORA); updated `run_list.txt` debug runs (`0–2`) and TORA scan (`50–59`, `TORA_thr_trail = 6 fC`) and refreshed `tests/baseline.json`.
- Set TORA 3rd-order shaper as default (`TORA_shaper_order = 3`), added calibrated Gaussian white-noise control (`src/Electronics/noise_calib.txt`, `--gaussian-noise`, `--recalib-noise`), and migrated the 4 Riegler (2016) resistive parameters (`Resistive_sq_MOhm`, `Resistive_d1_mm`, `Resistive_eps_r1`, `Resistive_hq_mm`) into a clean 27-column `run_list.txt`.
- Standardized resistive dispersion on the exact quasi-static multilayer Riegler (2016) model (`M = 8` sub-strip) and added `PARSIFAL_GUIDE.md`.

### 2026-11-27
- Added modular resistive charge-dispersion models in `src/Resistive/Resistive.h` (`0`=STD T2K+Shepherd, `1`=Djunes, `2`=Morello, `3`=Exp/Laplace, `4`=Lorentz/Cauchy, `5`=2D-PRF, `6`=Dixit Prompt+Delayed Voigt, `7`=Two-Scale Dixit Prompt+bi-RC), with `--resistive-model <0..7>` CLI override in `src/main/main_sim.C` and source logging in `info_sim_angle<deg>.txt`.
- Extended `run_list.txt` from 24 to **25 columns** (`Res_Model` at col 24), upgraded `main_sim.C` to line-based `getline`/`istringstream` parsing (backward-compatible with 24-column files), preserved all 755 historical runs (`Res_Model = 0`), and added validated 1,000-event/run HV scans for **APV** (`2490–2499` Two-Scale Dixit, `2500–2509` Lorentz) and **TIGER** (`2730–2744` Two-Scale Dixit, `thrE = thrT = 6.0 fC`) with unified `Res_RC = 80.0 ns` and `SpaceDiffFctr = 2.0`.
- Added peak-centered bounded Gaussian recovery (`FitBoundedGaussian`) in `src/main/main_ana.C` to prevent off-peak drift or sub-bin spike collapse on low-gain `h_CC`/`h_CC_clean` fits while preserving default fit results when well-converged.
- Verified **0 errors, 0 `-Wall` warnings**, and bit-for-bit deterministic regression PASS (`tests/regression_test.sh`) on APV (`36`), TIGER (`21`), and TORA (`56`).

### 2026-11-26
- Fixed `Readout::Get_Charge_TORA()` and TORA `Extract_Charge_Time()`: added missing braces on saturation clipping so `timestamp_at_peak` stays at the real peak (or plateau end) instead of `maxbin - 1`, compared against per-event `q_peak`, replaced leftover TIGER `timestep_TIGER`/`integration_time_TIGER` formulas with `timestep_TORA` and `timestamp_at_peak`, guarded `gain_TORA > 0`, moved `Set_AboveThr_E(true)` after the trailing-threshold check, and required `AboveThr_E && AboveThr_T` so rejected channels (`-1`) never form hits/clusters.
- Achieved **0 errors and 0 `-Wall` warnings** across all 12 translation units and updated `tests/baseline.json` (verified deterministic on 1 and 2 OpenMP threads).

### 2026-11-25
- Validated full 1,000-event APV (`30–39`) and TIGER (`10–24`) HV scans (~3.2× APV and ~1.6× TIGER speedup); confirmed that replacing `TH1D` with `Waveform` also resolved a long-standing ROOT bug where `h_time_apv->GetYaxis()->SetRangeUser(-200, 2000)` pinned `TH1::GetMaximum()` to `2000` and silently disabled APV saturation after ~5–10 events.
- Added automated deterministic regression test suite (`tests/regression_test.sh`, `tests/check_regression.py`, `tests/baseline.json`) verifying APV, TIGER, and TORA bit-for-bit across OpenMP thread counts.
- Added runtime CLI overrides to `Simulate` (`--seed`, `--nevents`, `--bfield`, `--no-noise`, `--no-sat`, `--no-fft`, `--plot-hits`, `--tora-shaper <1|3>`) backed by `inline` switches in `src/Common/Common.h`, and `PARSIFAL_data` support in `Analysis`.
- Enabled automatic header dependency tracking (`-MMD -MP`) in `Makefile` and eliminated remaining `-Wall` warnings across all modules (except `Readout::Get_Charge_TORA`, left unchanged).
- Major performance optimizations: replaced 13 heap `TH1D*` per `ElectronicChannel` with a lightweight `std::vector<double>`-backed `Waveform` class, skipped APV Fermi-Dirac fits below threshold, replaced `sin()` loops in `Readout::Background()` with exact `sin/cos` recurrence, truncated negligible shaper kernel tails with `__restrict__` pointers (~8.5× APV and ~1.6× TIGER speedup at 2 threads).
- Fixed residual bugs: deterministic per-module RNG seeding when `SEED > 0` (persistent `TRandom3` in `Ionization` + `gRandom` seeding), bounded Landau fit with peak fallback in `main_ana` (prevents negative `Qind MPV`), `Yview` ion tail and `t_ele` indexing in `Readout`, removed unused `TF1 f[n_ns]` array, fixed `Get_TPC()` canvas/double-fit and `primi` clearing in `Reconstruction`, fixed `Plot_PDF_Channels()` leaks, and removed obsolete source files.
- Updated and synchronized `README`, `README.md`, and `ChangeLog` across project branches.
- Refactored `src/Plot/HVscan.C` to support parametric APV and TIGER comparison modes against experimental data.
- Updated `run_list.txt` APV scan (runs 30–39) event counts from 100 to 1000.
- Added `log/` to `.gitignore` and created the `Parsifal-AI` development branch.

### 2026-11-24
- Fixed critical physics, reconstruction, and NTuple bugs (uninitialized `y` in `Ionization`, premature `~Primary()`, inverted `fast_T` comparison, triple-GEM collection efficiency in `fast_simulation`, `MagField` propagation, 200-entry secondary CDF, APV `SumQ`, TIGER threshold guards, `cap_charge_2`, `Phiview` branch, boolean sentinels).
- Fixed OpenMP data races in `Resistive::Resist()` and `Readout::Background()`.
- Fixed memory leaks and ROOT ownership (`SetDirectory(nullptr)` on `ElectronicChannel` histograms, `delete` instead of manual destructors, `FreeMemory()`, FFT plan reuse and cleanup).
- Fixed `Makefile` (`-O2 -Wall`), `PARSIFAL.sh`, `main_sim`/`main_ana` exit codes, and `summary.txt` parallel write race.
- Added per-angle simulation summary files `data/<run>/info_sim_angle<deg>.txt` with timestamps, elapsed time, and readable configuration.
- Optimized performance at unchanged physics (precomputed shaper and resistive kernels with `TH1D::GetArray()`, cached `TF1::GetRandom()`, `"N0"` APV fit, default `print_plot_above_thr = 0`).
- Validated APV (runs 30–39) and TIGER (runs 10–24) HV scans against experimental data.

### 2026-06-30
- Included TORA ASIC and tuning of APV and TIGER.

### 2025-10-15
- Modified noise calibrations.

### 2025-08-08
- Reduced frequency range in noise and modified white noise model.
- Moved from Morello to T2K resistive model.

### 2025-07-03
- Parallelized the code with OpenMP.

### 2025-05-21
- Included TIGER noise on E-branch (previously fixed to 0.1 fC).

### 2025-05-10
- Modified TIGER saturation.

### 2025-03-19
- Updated white noise calibration (fixed amplitude with shaping time).
- Changed resistive model from Morello to T2K.

### 2025-03-14
- Changed noise model from 1/f to white noise.
- Included buffer current to improve noise behavior at `t = 0`.
- Updated electron drift parameters in µRWELL.
- Evaluated noise independently for each channel.

### 2025-02-13
- Modified APV channel above-threshold condition (`sigma_noise -> sigma_noise/2 + charge_cut`).

### 2025-02-03
- Updated order of steps: µRWELL performs electron diffusion then gain; GEM performs gain then diffusion.
- Split signal induction into fast and slow components keeping unitary total charge (`IT_ratio_fast_slow`).
- Modified `run_list.txt` to increase the number of custom parameters.

### 2024-12-18
- Added noise amplitude tuning with expected `sigma_noise_fC` from white noise simulation.

### 2024-11-22
- Added above-threshold flag and signal length measurement on channels.

### 2024-10-14
- Implemented white noise, ion tail, and time information on clusters.

### 2024-08-30
- Implemented `Injection_External_Signal` in `Readout` to generate a square wave on the current histogram.

### 2021-04-27
- Implemented the resistive package scaffold (without analytical formula).

### 2021-04-19
- Implemented the µRWELL simulation without resistive layer.
