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
  inline bool   Recalib_Noise           = false; // Force noise recalibration ignoring src/Electronics/noise_calib.txt cache
  inline bool   APV_Clock_Jitter        = false; // Common-mode per-event 40 MHz (25 ns) APV25 clock phase jitter (default OFF = trigger-TDC phase compensated; enable with --apv-clock-jitter 1)
  inline double Resistive_sq_MOhm       = 82.5;  // DLC surface resistivity [MOhm/sq]
  inline double Resistive_d1_mm         = 0.050; // Insulator thickness [mm] between readout strips and DLC
  inline double Resistive_eps_r1        = 3.5;   // Insulator relative permittivity (Kapton/prepreg)
  inline double Resistive_hq_mm         = 0.103; // Effective avalanche height above DLC [mm]
  inline double Capacitive_Crosstalk    = 0.0;   // Linear nearest-neighbor inter-strip capacitive crosstalk fraction (0 = off)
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
