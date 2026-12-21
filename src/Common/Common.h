#ifndef Common_h
#define Common_h
#include "Common/PrintNTuple.h"
#include "TRandom3.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TF1.h"
#include "TMath.h"
#include <iostream>
#include <fstream>
#include <vector>
using namespace std; 
// XYZ are refered to the detector frame where the anode is on the XY plane and the electrinc drift field is along the Z direction
namespace PARSIFAL2{

  // Runtime-configurable simulation switches (can be overridden via CLI flags in main_sim.C)
  inline bool   Bfield                  = false;
  inline bool   NO_PrimaryIonization    = false;
  inline bool   NO_SecondaryIonization  = false;
  inline bool   NO_Gain                 = false;
  inline bool   NO_Drift                = false;
  inline bool   NO_Resistive            = false;
  inline bool   NO_Readout              = false;
  inline bool   NO_Saturation           = false;
  inline bool   NO_Noise                = false;
  inline bool   NO_FFT                  = false;
  inline bool   NO_Capacitive           = true;
  inline bool   NO_Hit                  = false;
  inline bool   NO_Cluster              = false;
  inline bool   NO_uTPC_Correction      = true;
  inline bool   NO_Ion_Tail             = false;
  inline int    TORA_shaper_order       = 3;     // 1 = 1st-order shaper, 3 = 3rd-order shaper (default)
  inline bool   TORA_Shaper_CC          = false; // Opt-in 3rd-order Bessel complex-pole TORA shaper (1 real + 2 c.c. poles)
  inline bool   TORA_ToT_Charge         = false; // Opt-in ballistic linear-ToT charge extraction for TORA (5 ns TDC step)
  inline bool   Enable_Delta_Rays       = true;  // Delta-ray lateral range + Rutherford tail (>200 e-) in Ionization (default ON; --delta-rays 0 disables)
  inline int    Delta_Ray_Max_Elec      = 2000;  // Max secondary electrons in extended Rutherford delta-ray tail (~52 keV; <=200 disables extension)
  inline bool   Enable_Cathode_Delta_Rays = true;  // Cathode-extracted delta rays (1.6 mm FR4 + 15 um Cu; --cathode-delta 0 disables)
  inline double Cathode_Delta_Prob        = 0.046; // Per-muon cathode delta-ray extraction probability at 0 deg (T_exit > 5 keV; --cathode-delta-prob)
  inline double MicroWell_Pitch_mm      = 0.140; // Hexagonal micro-well grid pitch [mm] on u-RWELL (default 0.140; --microwell-pitch 0 disables)
  inline double TIGER_Thr_Sigma_fC      = 1.8;   // Per-channel TIGER threshold dispersion [fC] (default 1.8; --tiger-thr-sigma 0 disables)
  inline bool   Gaussian_Noise_APV_TIGER = true;  // Calibrated i.i.d. Gaussian white noise + calibration cache for APV/TIGER (default ON; disable with --gaussian-noise 0; always ON for TORA)
  inline bool   APV_Series_Noise        = true;  // Differentiated CSA series voltage noise for APV25 (s/(1+s*tau)^2, zero DC gain; disable via --apv-series-noise 0)
  inline bool   Recalib_Noise           = false; // Force noise recalibration ignoring src/Electronics/noise_calib.txt cache
  inline bool   APV_Clock_Jitter        = false; // Common-mode per-event 40 MHz (25 ns) APV25 clock phase jitter (default OFF = trigger-TDC phase compensated; enable with --apv-clock-jitter 1)
  inline double Resistive_sq_MOhm       = 45.0;  // DLC surface resistivity [MOhm/sq]
  inline double Resistive_d1_mm         = 0.100; // Insulator thickness [mm] between readout strips and DLC (100 um prepreg)
  inline double Resistive_eps_r1        = 4.2;   // Insulator relative permittivity (FR4/prepreg)
  inline double Resistive_hq_mm         = 0.103; // Effective avalanche height above DLC [mm]
  inline double Capacitive_Crosstalk    = 0.0;   // Linear nearest-neighbor inter-strip capacitive crosstalk fraction (0 = off)
  // Unified R3 + R4 + R5 front-end & 3D u-RWELL stratigraphy coupling (--fe-coupling <0|1>, default 1 = ON)
  inline bool   Enable_FE_Coupling      = true;  // Master switch: Top-Cu grounded Riegler kernel (R3) + coupled multi-strip CSA circuit ODE (R3+R4+R5)
  inline double Resistive_d2_mm         = 0.050; // Perforated Top-Cu ground plane height above DLC [mm] (50 um Kapton; used when Enable_FE_Coupling=true)
  inline double Resistive_eps_r2        = 2.86;  // Effective permittivity of perforated 50 um Kapton (eps_r=3.4, 70/50 um holes, 140 um hex pitch)
  inline double Strip_Width_mm          = -1.0;  // Readout strip width [mm] (<=0 = auto from IDEA u-RWELL pitch table: 0.4->0.15, 0.8->0.60, 1.2->1.00, 1.6->1.40)
  inline double Strip_Length_cm         = 40.0;  // Active strip length [cm] (40 cm for both APV25 and TIGER 40x40 cm^2 prototypes)
  inline double Fanout_Length_cm        = 10.0;  // Ungrounded FR4 fan-out trace length [cm] (0 = disable fan-out contribution)
  inline double FE_R_in_Ohm             = -1.0;  // CSA input resistance [Ohm] (<=0 = auto per ASIC: APV=350, TIGER=180, TORA=200)
  inline double FE_C_in_pF              = -1.0;  // CSA effective input capacitance [pF] (<=0 = auto per ASIC: APV=220, TIGER=300, TORA=250)
  inline bool   Enable_FR4_Underpass    = true;  // 3D FR4 substrate gap-underpass correction in Riegler kernel when Enable_FE_Coupling=true
  inline bool   Enable_FE_Sat_Collapse  = true;  // Nonlinear CSA virtual-ground collapse in saturation in Readout::Apply_FE_Coupling() (active when Enable_FE_Coupling=true)
  inline double FE_Q_sat_fC             = -1.0;  // CSA saturation charge threshold [fC] override (<=0 = auto per-channel ceiling * FE_Q_sat_Ballistic_Factor)
  inline double FE_Q_sat_Ballistic_Factor = 1.15; // Ratio Q_csa_collapse / Q_sat_shaper accounting for shaper ballistic deficit (APV/TIGER)
  inline double FE_Sat_Cond_Frac        = 0.0;   // Residual CSA input conductance fraction g_sat/g_lin in saturation [0..1] (0 = open circuit, 1 = no collapse)
  inline bool   Enable_APV_Sat_Undershoot = true; // Causal rail-bounded APV25-S1 saturation undershoot recovery when Enable_FE_Coupling=true
  inline bool   Enable_DLC_SelfCharging   = true; // Dynamic 2D local DLC spot self-charging gain drop during drift when Enable_FE_Coupling=true
  inline bool   Enable_DLC_AC_Model       = true;  // Option B (default ON): AC DLC screening of C_gnd/C_m1 and non-monotonic 3D FDT ENC_DLC(R_sq) + CSA ENC(C_self) scaling (--dlc-ac-model <0|1>)
  inline double Get_Effective_FE_Q_sat_fC(int electronics) {
    if(FE_Q_sat_fC > 0.0) return FE_Q_sat_fC;
    if(electronics == 1) return 49.0; // TIGER
    if(electronics == 2) return 65.0; // TORA
    return 67.0;                      // APV25
  }
  inline double Get_Effective_Strip_Width_mm(double pitch_mm) {
    if(Strip_Width_mm > 0.0) {
      return (pitch_mm > 0.0) ? std::min(Strip_Width_mm, 0.95 * pitch_mm) : Strip_Width_mm;
    }
    if(pitch_mm <= 0.4) return std::max(0.05, pitch_mm - 0.25);
    if(pitch_mm <= 0.8) return 0.15 + (pitch_mm - 0.4) * (0.45 / 0.4);
    return std::max(0.05, pitch_mm - 0.20);
  }
  inline double Get_Effective_FE_R_in_Ohm(int electronics) {
    if(FE_R_in_Ohm > 0.0) return FE_R_in_Ohm;
    if(electronics == 1) return 180.0; // TIGER
    if(electronics == 2) return 200.0; // TORA
    return 350.0;                      // APV25
  }
  inline double Get_Effective_FE_C_in_pF(int electronics) {
    if(FE_C_in_pF > 0.0) return FE_C_in_pF;
    if(electronics == 1) return 300.0; // TIGER
    if(electronics == 2) return 250.0; // TORA
    return 220.0;                      // APV25
  }
  struct StripCapParams {
    double w_mm    = 0.15;
    double C_gnd   = 0.0; // Strip-to-ground capacitance [pF] (Top-Cu + bottom GND + fan-out + connector)
    double C_m1    = 0.0; // Nearest-neighbor mutual capacitance [pF]
    double C_m2    = 0.0; // Next-to-nearest-neighbor mutual capacitance [pF]
    double C_self  = 0.0; // Total self capacitance C_gnd + 2*C_m1 + 2*C_m2 [pF]
  };
  // First-principles u-RWELL strip capacitance model calibrated to R0(a) 3D Elmer perforated Top-Cu,
  // R0(b) ungrounded FR4 fan-out + Panasonic AXK6SA3677YG, and 10-layer stratigraphy (LCR Pro1 validated).
  inline StripCapParams Compute_Strip_Capacitances(double pitch_mm, double r_sq_override_MOhm = -1.0) {
    StripCapParams out;
    const double p_mm    = std::max(0.05, pitch_mm);
    const double w_mm    = Get_Effective_Strip_Width_mm(p_mm);
    const double g_mm    = std::max(0.02, p_mm - w_mm);
    const double L_cm    = std::max(0.1, Strip_Length_cm);
    const double L_fan   = std::max(0.0, Fanout_Length_cm);
    const double d1_mm   = std::max(1e-4, Resistive_d1_mm);
    const double d2_mm   = std::max(1e-4, Resistive_d2_mm);
    const double eps1    = std::max(1.0, Resistive_eps_r1);
    const double eps2    = std::max(1.0, Resistive_eps_r2);
    constexpr double eps0_pF_cm = 0.08854187817;

    // Optional AC DLC screening at signal frequency (f ~ 3.2 MHz, omega = 0.02 ns^-1):
    // at low R_sq (<= 1 MOhm/sq), lambda_RC becomes comparable to strip pitch, so the DLC
    // partially screens the Top-Cu and inter-strip mutual capacitance.
    const double r_sq_eff = (r_sq_override_MOhm > 0.0) ? r_sq_override_MOhm : Resistive_sq_MOhm;
    double s_dlc = 0.0;
    if(Enable_DLC_AC_Model && !NO_Resistive && r_sq_eff > 0.0){
      constexpr double eps0_ns = 8.854187817e-6; // [ns / (Ohm * mm)]
      const double g_frac = std::clamp(1.0 - w_mm / p_mm, 0.0, 0.95);
      const double f_cdlc = Enable_FR4_Underpass ? std::max(0.25, 1.0 - 0.37 * g_frac) : 1.0;
      const double c_dlc  = f_cdlc * ((eps1 * eps0_ns) / d1_mm + (eps2 * eps0_ns) / d2_mm);
      constexpr double omega_sig = 0.02; // 1 / tau_APV [1/ns] (~3.18 MHz)
      const double lam_rc_mm = 1.0 / std::sqrt(std::max(1e-12, omega_sig * r_sq_eff * 1e6 * c_dlc));
      s_dlc = lam_rc_mm / (lam_rc_mm + 0.5 * p_mm);
    }
    const double d_tot_eff = d1_mm + (1.0 - s_dlc) * d2_mm;

    // 1. Active strip to AC-grounded perforated Top-Cu / screened DLC (parallel-plate + bounded edge fringing)
    const double h_eff_cm   = (d1_mm / eps1 + (1.0 - s_dlc) * d2_mm / eps2) * 0.1;
    const double c_top_area = eps0_pF_cm / h_eff_cm;
    const double dw_mm      = 2.0 * 0.90 * d_tot_eff * (1.0 - std::exp(-g_mm / (0.85 * d_tot_eff)));
    const double C_gnd_act  = c_top_area * ((w_mm + dw_mm) * 0.1) * L_cm;

    // 2. Bottom ground plane (50 um Kapton eps=3.4 + 1.6 mm FR4 eps=4.4 -> c_bot = 2.34 pF/cm^2)
    constexpr double c_bot_area = 2.34;
    const double C_gnd_bot = c_bot_area * ((w_mm + 0.04) * 0.1) * L_cm;

    // 3. Active inter-strip mutual capacitance (calibrated to 12-point 3D perforated Top-Cu Elmer
    //    multi-pitch/multi-gap sweep: p = 0.4..1.6 mm, g = 0.25/0.20 mm, d1 = 50/100 um;
    //    dimensionless Top-Cu screening d_tot/(c_g*g + d_tot) and gap-decoupled FR4 underpass C_m2;
    //    RMS = 2.46% / max 5.31% on C_m1, RMS = 3.09% / max 5.30% on C_m2)
    const double eps_mid     = 0.5 * (eps1 + eps2);
    const double c_m1_per_cm = 0.03870 * eps_mid *
                               std::log(1.0 + 5.14584 * w_mm / g_mm) *
                               (d_tot_eff / (0.28374 * g_mm + d_tot_eff));
    const double C_m1_act    = c_m1_per_cm * L_cm;
    const double c_m2_per_cm = 0.02159 * eps_mid *
                               (w_mm / (w_mm + 0.23447)) *
                               std::exp(-0.46036 * w_mm) *
                               (d_tot_eff / (0.01775 + d_tot_eff));
    const double C_m2_act    = c_m2_per_cm * L_cm;

    // 4. Ungrounded buried FR4 fan-out (0.341 pF/cm mutual, 0.098 pF/cm gnd, R0(b)) + Panasonic AXK6SA3677YG connector
    const double C_gnd_fan = 0.098 * L_fan + 1.5;
    const double C_m1_fan  = 0.341 * L_fan + 0.288;
    const double C_m2_fan  = 0.065 * L_fan + 0.040;

    out.w_mm   = w_mm;
    out.C_gnd  = C_gnd_act + C_gnd_bot + C_gnd_fan;
    out.C_m1   = C_m1_act + C_m1_fan;
    out.C_m2   = C_m2_act + C_m2_fan;
    out.C_self = out.C_gnd + 2.0 * out.C_m1 + 2.0 * out.C_m2;
    return out;
  }
  // Non-monotonic DLC thermal noise ENC_DLC(R_sq) [fC] calibrated to 3D Elmer harmonic
  // admittance Y_3D(omega) + exact FDT with real CSA input impedances (Studies N2/N3, T = 300 K).
  // Peaks at R_sq = R_0 * (0.4 / pitch_mm)^2 and vanishes in both R_sq -> 0 (metal) and R_sq -> inf limits;
  // scales as sqrt((L / 10 cm) * (pitch_mm / 0.4 mm)) by 2D RC-sheet dimensional invariance.
  inline double Compute_ENC_DLC_fC(int elec_code, double pitch_mm, double r_sq_override_MOhm = -1.0) {
    const double r_sq_eff = (r_sq_override_MOhm > 0.0) ? r_sq_override_MOhm : Resistive_sq_MOhm;
    if(NO_Resistive || r_sq_eff <= 0.0) return 0.0;
    const double p_mm = std::max(0.05, pitch_mm);
    const double L_cm = std::max(0.1, Strip_Length_cm);
    // Elmer 3D harmonic FDT parameters anchored at p_ref = 0.4 mm, L_ref = 10 cm
    double a_peak = 0.1137, r0_ref = 0.928, beta = 0.724; // APV25-S1 (CR-RC1, tau = 50 ns)
    if(elec_code == 1){
      a_peak = 0.1191; r0_ref = 5.183; beta = 0.759;      // TIGER E-branch (CR-RC2, tau = 170 ns)
    } else if(elec_code == 2){
      if(TORA_shaper_order == 1){
        a_peak = 0.1162; r0_ref = 0.925; beta = 0.726;    // TORA CR-RC1 (tau = 50 ns)
      } else {
        a_peak = 0.1115; r0_ref = 0.626; beta = 0.760;    // TORA CR-RC3 (tau = 50 ns)
      }
    }
    const double p_ratio = p_mm / 0.4;
    const double r0_eff  = r0_ref / (p_ratio * p_ratio);
    const double u       = std::max(1e-6, r_sq_eff / r0_eff);
    const double u_b     = std::pow(u, beta);
    const double env     = std::sqrt(2.0 * u_b / (1.0 + u_b * u_b));
    return a_peak * std::sqrt((L_cm / 10.0) * p_ratio) * env;
  }
  inline int    Resistive_SubStrip_Bins = 8;     // Sub-strip bins for exact Riegler resistive induction (1..32, default 8)
  inline int    Get_Effective_SubStrip_Bins() {
    int n = Resistive_SubStrip_Bins;
    if(n < 1) n = 1;
    if(n > 32) n = 32;
    return n;
  }
  inline int    Ion_Tail_Mode           = 2;     // Ion tail shape: 2 = box+exp (standard, Garfield++ Ar/CO2/CF4), 1 = exponential, 0 = boxcar
  inline double Ion_Tail_Box_ns         = 23.1;  // Box plateau duration [ns] for Ion_Tail_Mode == 2 (GlobalOpt2)
  inline double Ion_Tail_Exp_ns         = 32.0;  // Exponential decay tail [ns] for Ion_Tail_Mode == 2 (GlobalOpt2)
  inline int    Get_Effective_Ion_Tail_Mode() {
    if(Ion_Tail_Mode == 0) return 0;
    if(Ion_Tail_Mode == 1) return 1;
    return 2;
  }
  inline double Drift_Time_Slope        = 100.0; // uRWELL TemporalShiftDrift[1] [ns/cm] (default 100.0)
  inline double Get_Effective_Drift_Time_Slope() {
    return (Drift_Time_Slope > 0.0) ? Drift_Time_Slope : 100.0;
  }
  inline double T0_TPC_Override         = -1.0;  // Optional uTPC T0 override [ns] (<0 = auto per setup/ASIC)
  inline bool   Print_Plot_Above_Thr    = false; // Save waveform PDF/PNG for hits above threshold
  inline bool   Plot_Histo_Qt_APV       = false; // Save APV average waveforms apv_Qi_0..7 in output ROOT file
  // Special signals
  inline bool   Single_Electron         = false;
  inline bool   Fix_Ionization          = false;
  const  int    FIX_IONIZATION          = 100;
  inline bool   Square_Wave             = false;
  const  float  SW_Lenght               = 100;
  const  float  SW_Amplitude            = 0.1;
  // Gain
  inline bool   Fix_Gain                = false;
  const  int    FIX_GAIN                = 1230;
  // General
  inline UInt_t SEED                    = 0;     // 0 = random seed; >0 = deterministic reproducible run
  inline bool   Write_Output_File       = true;
  inline bool   fast_simulation         = true;
  //Readout
  #define n_ns 1500//1000//675
  #define n_ns_buffer 500
  //const double sigma_noise_fC = 2.0; //fC
  //Readout - Induction APV
  const double tau_APV = 50;
  const double jitter_APV = 0;
  const double timebin_APV = 27;
  const double timestep_APV = 25;
  //const double noise_APV = 0.05; //amplitude -> removed
  //const double noise_APV_fC = 0.83; //fC -> dovrebbe essere definita con una funzione : noise_APV_fC = noise_APV * 16.47 (misurata con toyMC)
  //const double thr_APV_fC   =  0.1;//3;  //fC -> DOVE VIENE USATA? DOVREBBE ESSERE MESSA NELLA RECO -> ora è usata solo nel plot Print_Time
  //const double mmdaq_thr_factor = 0.8; 
  const double fC_to_ADC = 30;
  inline double saturation_APV = 2020; // APV25 saturation ceiling [ADC] (~67.3 fC, overridable via --apv-sat)
  const double sigma_saturation_APV = 90; // APV25 per-strip saturation spread [ADC] (~3.0 fC, matched to exp_HVscan_APV)
  const double e_noise_amplitude_APV = 0.0; // fC (APV25 total ENC is specified directly by Noise_fC)
  //const double ele_to_ADC = ele_to_fC * fC_to_ADC;
  //Readout - Induction TIGER
  const double jitter_TIGER = 2;
  const double timestep_TIGER = 6.25; //ns
  //const double noise_TIGER = 0.5; //fC
  //const double thrT_TIGER = 5;//30;   //mV
  //const double thrE_TIGER = 5;//30; //mV
  const double gain_TIGER = 12.7; //fC/mV
  const int    integration_time_TIGER = 6;
  const double saturation_TIGER = 622; // TIGER saturation ceiling [mV] (~49.0 fC, matched to exp_HVscan_TIGER)
  const double sigma_saturation_TIGER = 25; // TIGER per-strip saturation spread [mV] (~2.0 fC, matched to exp_HVscan_TIGER)
  const bool   enable_tfine_tiger = true;
  const double e_noise_amplitude_TIGER = 0.3; //fC          // NB. value to be verified

  //TORA
  const double timestep_TORA = 5; //ns
  const double saturation_TORA = 600; //mV according to Maxim
  const double sigma_saturation_TORA = 15;
  const double e_noise_amplitude_TORA = 0.65; //fC

  // const double saturation_TORA = -90 * gain_TORA + 1180; //mV (assuming linear relation betwenn gain and max input charge)


  //Readout
  const int    Xview  = 1;
  const int    Yview  = 2;
  const int    Phiview  = 3;
  const double ele_to_fC = 1.6e-4;
  //Reconstruction
  inline int   dead_strip = 2; // Max skipped/dead strips bridged inside a cluster (overridable via --dead-strip)
  inline double Cluster_Max_dT_ns = 250.0; // Max time gap [ns] between consecutive hits in a cluster (<=0 disables cut)
  // Minimum number of hits required for uTPC linear fit (excludes 1- and 2-hit clusters)
  const int    TPC_min_hit = 3;
  const double extra_gap_range = 1.5; // [mm] margin outside [0, gap] to avoid clipping jittered boundary hits
  //Plot
  //const bool plot_APV_histos = false;
}
#endif
