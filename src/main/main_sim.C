#include "main/Parsifal.h"
#include "TRandom.h"
#include <chrono>
#include <ctime>
#include <iomanip>
#include <omp.h>
#include <sstream>

int nshot = 1;
static int g_override_nevents = -1;
static double g_override_drift_gap = -1.0;
static double g_override_it_length = -1.0;
static double g_override_it_ratio = -1.0;
static double g_override_gain_fctr = -1.0;
static double g_override_space_diff = -1.0;
static double g_override_res_sq = -1.0;
static double g_override_res_d1 = -1.0;
static double g_override_res_eps = -1.0;
static double g_override_res_hq = -1.0;
static double g_override_det_gain = -1.0;
static double g_override_gain_slope = 1.14;
static double g_override_gain_pivot = 4000.0;
static double g_override_noise_fc = -1.0;
static double g_override_apv_thr = -1.0;
static double g_override_tiger_thr_e = -1.0;
static double g_override_tiger_thr_t = -1.0;
static double g_override_apv_ped     = -1.0;
static double g_override_strip_pitch = -1.0;

using namespace PARSIFAL2;

// Format a system_clock time_point as "YYYY-MM-DD HH:MM:SS" in local time
static string FormatDateTime(const chrono::system_clock::time_point& tp) {
  time_t tt = chrono::system_clock::to_time_t(tp);
  tm local_tm{};
  localtime_r(&tt, &local_tm);
  ostringstream oss;
  oss << put_time(&local_tm, "%Y-%m-%d %H:%M:%S");
  return oss.str();
}

// Format a duration in seconds as "HH:MM:SS"
static string FormatHMS(double seconds) {
  long total_sec = static_cast<long>(seconds + 0.5);
  long hrs  = total_sec / 3600;
  long mins = (total_sec % 3600) / 60;
  long secs = total_sec % 60;
  ostringstream oss;
  oss << setfill('0') << setw(2) << hrs << ":"
      << setw(2) << mins << ":"
      << setw(2) << secs;
  return oss.str();
}

// Return human-readable ASIC name from electronics code
static string GetElectronicsName(int code) {
  switch (code) {
    case 0:  return "APV";
    case 1:  return "TIGER";
    case 2:  return "TORA";
    default: return "Unknown";
  }
}

// Write human-readable simulation metadata, run configuration, and timing to data/<run>/info_sim_angle<angle>.txt
static void Write_InfoSim(const string& info_path,
                          const string var[27],
                          int angle_deg,
                          double angle_rad,
                          const TString& root_outfile,
                          const string& start_datetime,
                          const string& end_datetime,
                          double sim_run_sec,
                          double total_elapsed_sec,
                          const NoiseReport& noise_rep,
                          double noise_fc_eff,
                          double apv_ped_eff,
                          double enc_dlc_eff = 0.0) {
  ofstream info(info_path, ios::out | ios::trunc);
  if (!info.is_open()) {
    cerr << "ERROR: Could not open " << info_path << " for writing." << endl;
    return;
  }

  int n_events   = stoi(var[1]);
  int elec_code  = static_cast<int>(stod(var[24]));
  double ms_per_evt = (n_events > 0) ? (sim_run_sec * 1000.0 / n_events) : 0.0;
  auto on_off = [](bool active) { return active ? "ON" : "OFF"; };

  info << "================================================================================\n"
       << "PARSIFAL Simulation Info\n"
       << "================================================================================\n\n"
       << "[Execution Summary]\n"
       << "Run ID                     : " << var[0] << "\n"
       << "Detector Setup             : uRWELL (Planar 1D)\n"
       << "Incident Angle (XZ)        : " << angle_deg << " deg ("
       << fixed << setprecision(4) << angle_rad << " rad)\n"
       << "Number of Events           : " << n_events << "\n"
       << "Output ROOT File           : " << root_outfile << "\n"
       << "Start Date & Time          : " << start_datetime << "\n"
       << "End Date & Time            : " << end_datetime << "\n"
       << setprecision(3)
       << "Simulation Run Time        : " << sim_run_sec << " s ("
       << setprecision(1) << ms_per_evt << " ms/event)\n"
       << setprecision(3)
       << "Total Elapsed Time         : " << total_elapsed_sec << " s ("
       << FormatHMS(total_elapsed_sec) << ")\n"
       << "OpenMP Max Threads         : " << omp_get_max_threads() << "\n\n"

       << "[Detector & Physics Configuration]\n"
       << "Electronics (ASIC)         : " << GetElectronicsName(elec_code)
       << " (code " << elec_code << ")\n"
       << "Strip Pitch                : " << var[25] << " mm\n"
       << "Drift Gap                  : " << var[26] << " mm"
       << (g_override_drift_gap > 0.0 ? " (CLI override)\n" : " (from run_list.txt)\n")
       << "Mean Detector Gain         : " << var[9] << "\n"
       << "Gain Tuning Factor         : " << var[2] << "\n"
       << "Spatial Diffusion Factor   : " << var[3] << "\n"
       << "Temporal Diffusion Factor  : " << var[4] << "\n"
       << "Ion Tail Length            : " << var[12] << " ns\n"
       << "Ion Tail Slow/Total Ratio  : " << var[13] << "\n"
       << "Ion Tail Mode              : "
       << (Get_Effective_Ion_Tail_Mode() == 2
             ? Form("box+exp (2, t_box=%.1f ns, tau=%.1f ns)", Ion_Tail_Box_ns, Ion_Tail_Exp_ns)
             : (Get_Effective_Ion_Tail_Mode() == 1 ? "exponential (1)" : "boxcar (0)")) << "\n"
       << "Drift Time Slope (uRWELL)  : " << Get_Effective_Drift_Time_Slope() << " ns/cm\n\n"

       << "[Resistive Layer]\n"
       << "Resistive Model            : Riegler (2016) Multilayer Exact\n"
       << "Resistive DLC R_sq         : " << Resistive_sq_MOhm << " MOhm/sq\n"
       << "Resistive Insulator (d1)   : " << Resistive_d1_mm << " mm (eps_r1 = " << Resistive_eps_r1 << ")\n"
       << "Resistive Avalanche h_q    : " << Resistive_hq_mm << " mm\n"
       << "Resistive Sub-Strip Bins   : " << Get_Effective_SubStrip_Bins() << "\n\n"

       << "[Noise & Frequency Filter]\n"
       << "Noise (run_list)           : " << var[10] << " fC\n"
       << "Noise (effective)          : " << fixed << setprecision(4) << noise_fc_eff << " fC\n"
       << "APV Pedestal (effective)   : " << fixed << setprecision(4) << apv_ped_eff << " fC\n"
       << "DLC AC Model               : " << on_off(Enable_DLC_AC_Model)
       << (Enable_DLC_AC_Model ? Form(" (ENC_DLC_3D = %.4f fC)", enc_dlc_eff) : "") << "\n"
       << "General Threshold          : " << var[11] << " fC\n"
       << "FFT High-Pass Min Freq     : " << var[22] << " Hz\n"
       << "FFT Low-Pass Max Freq      : " << var[23] << " Hz\n\n";

  if (!NO_Noise && noise_rep.insitu_n_empty_ch > 0) {
    const double insitu_std = noise_rep.Get_InSitu_Std_fC();
    const double insitu_diff_pct = (noise_rep.target_total_fC > 0.0)
                                       ? 100.0 * (insitu_std - noise_rep.target_total_fC) / noise_rep.target_total_fC
                                       : 0.0;
    info << "[" << GetElectronicsName(elec_code) << " Noise Calibration & Verification]\n"
         << fixed << setprecision(3)
         << "Noise Model                : "
         << (noise_rep.gaussian_mode
                 ? ((elec_code == 0 && APV_Series_Noise)
                        ? "Gaussian differentiated CSA series noise (APV25, zero DC gain)\n"
                        : "Gaussian white noise (i.i.d. per 1 ns bin)\n")
                 : "Legacy 50-sinusoid (read-only in-situ monitor)\n")
         << "White Noise (run_list)     : " << noise_rep.white_noise_fC << " fC\n"
         << "Electronics Noise          : " << noise_rep.elec_noise_fC << " fC\n"
         << "Target Total ENC           : " << noise_rep.target_total_fC << " fC\n";
    if (noise_rep.calibrated) {
      info << setprecision(4)
           << "Analytical Slope           : " << noise_rep.slope_analytical << "\n"
           << "Calibrated Slope Used      : " << noise_rep.slope_used;
      if (elec_code == 1 && noise_rep.slope_aux > 0.0) {
        info << " (E-branch), " << noise_rep.slope_aux << " (T-branch)";
      }
      info << (noise_rep.from_cache ? " (from src/Electronics/noise_calib.txt cache)\n"
                                    : " (freshly calibrated & cached)\n")
           << setprecision(2)
           << "Toy-MC White Noise Diff    : " << showpos << noise_rep.mc_rel_diff_pct << "%" << noshowpos << "\n";
    }
    info << setprecision(5)
         << "Input Noise Amplitude      : " << noise_rep.noise_amp_applied << "\n"
         << setprecision(3)
         << "In-Situ Measured ENC       : " << insitu_std << " fC"
         << (elec_code == 1 ? " [E-branch]" : "")
         << " (diff " << showpos << setprecision(2) << insitu_diff_pct << "%" << noshowpos
         << ", N_empty_ch = " << noise_rep.insitu_n_empty_ch << ")\n"
         << setprecision(3)
         << "In-Situ Waveform > Thr     : " << noise_rep.Get_InSitu_FakeRate_Pct() << "% ("
         << noise_rep.insitu_n_empty_above_thr << " / " << noise_rep.insitu_n_empty_ch << ")\n";
    if (elec_code == 1 && noise_rep.insitu_aux_n_samples > 1) {
      info << setprecision(3)
           << "In-Situ T-Branch ENC       : " << noise_rep.Get_InSitu_Aux_Std_fC() << " fC (wf > ThrT = "
           << noise_rep.Get_InSitu_Aux_FakeRate_Pct() << "%)\n";
    }
    const double rate_strip_hz = noise_rep.Get_NoiseRate_PerStrip_Hz();
    const double rate_strip_err_hz = noise_rep.Get_NoiseRate_PerStrip_Err_Hz();
    const double rate_strip_ul90_hz = noise_rep.Get_NoiseRate_PerStrip_UL90_Hz();
    const double rate_all_hz = noise_rep.Get_NoiseRate_AllStrips_Norm_Hz();
    const double rate_det_hz = noise_rep.Get_NoiseRate_Detector_Hz();
    const double t_empty_ms = noise_rep.Get_Empty_StripTime_s() * 1e3;
    const double t_all_ms = noise_rep.Get_Total_StripTime_s() * 1e3;
    info << "Noise-Only Fired Strips    : " << noise_rep.noise_fired_strips
         << " / " << noise_rep.insitu_n_empty_ch << " empty strip-win ("
         << setprecision(4) << noise_rep.Get_NoiseFired_Frac_Empty_Pct() << "%), "
         << setprecision(4) << noise_rep.Get_NoiseFired_PerEvt() << " strips/evt ("
         << noise_rep.noise_fired_events << " / " << noise_rep.n_events << " evts)\n"
         << "Acq Window & Exposure      : " << noise_rep.n_strips_per_evt << " strips x "
         << noise_rep.n_events << " evts (" << noise_rep.n_total_ch << " strip-win), T_win = "
         << setprecision(1) << noise_rep.acq_window_ns << " ns (T_empty = "
         << setprecision(3) << t_empty_ms << " ms, T_all = " << t_all_ms << " ms)\n";
    if (noise_rep.noise_fired_strips > 0) {
      info << "Noise Rate / Strip         : " << setprecision(2) << rate_strip_hz
           << " +/- " << rate_strip_err_hz << " Hz/strip ("
           << setprecision(4) << (rate_strip_hz * 1e-3) << " kHz/strip) [unbiased on empty strips]\n"
           << "Noise Rate / Strip (All)   : " << setprecision(2) << rate_all_hz
           << " Hz/strip (" << setprecision(4) << (rate_all_hz * 1e-3)
           << " kHz/strip) [over N_strips * N_evt * T_win]\n"
           << "Total Detector Noise Rate  : " << setprecision(2) << rate_det_hz
           << " Hz (" << setprecision(4) << (rate_det_hz * 1e-3)
           << " kHz) [scaled to " << noise_rep.n_strips_per_evt << " simulated strips]\n";
    } else {
      info << "Noise Rate / Strip         : 0.00 Hz/strip (< " << setprecision(2) << rate_strip_ul90_hz
           << " Hz/strip at 90% C.L.) [unbiased on empty strips]\n"
           << "Noise Rate / Strip (All)   : 0.00 Hz/strip [over N_strips * N_evt * T_win]\n"
           << "Total Detector Noise Rate  : 0.00 Hz (< " << setprecision(2)
           << (rate_strip_ul90_hz * static_cast<double>(noise_rep.n_strips_per_evt))
           << " Hz at 90% C.L.) [scaled to " << noise_rep.n_strips_per_evt << " simulated strips]\n";
    }
    info << "\n";
  }

  info << "[ASIC Parameters]\n"
       << "APV Pedestal Std           : " << var[14]
       << (stod(var[14]) <= 0.0 ? string(" (auto = Noise_fC)") : string("")) << "\n"
       << "APV Threshold Factor       : " << var[15] << "\n"
       << "TIGER E-Branch Threshold   : " << var[16] << " fC\n"
       << "TIGER T-Branch Threshold   : " << var[17] << " fC\n"
       << "TORA Rising Threshold      : " << var[18] << " fC\n"
       << "TORA Trailing Threshold    : " << var[19] << " fC\n"
       << "TORA Gain                  : " << var[20] << " mV/fC\n"
       << "TORA Shaping Time (tau)    : " << var[21] << " ns\n\n"

       << "[Runtime Simulation Flags (Common.h / CLI)]\n"
       << "Fast Simulation            : " << on_off(fast_simulation) << "\n"
       << "Magnetic Field (Bfield)    : " << on_off(Bfield) << "\n"
       << "Primary Ionization         : " << on_off(!NO_PrimaryIonization) << "\n"
       << "Secondary Ionization       : " << on_off(!NO_SecondaryIonization) << "\n"
       << "Detector Gain              : " << on_off(!NO_Gain) << "\n"
       << "Electron Drift             : " << on_off(!NO_Drift) << "\n"
       << "Resistive Dispersion       : " << on_off(!NO_Resistive) << "\n"
       << "Readout Electronics        : " << on_off(!NO_Readout) << "\n"
       << "Ion Tail                   : " << on_off(!NO_Ion_Tail) << "\n"
       << "Noise                      : " << on_off(!NO_Noise) << "\n"
       << "Saturation                 : " << on_off(!NO_Saturation) << "\n"
       << "FFT Filter                 : " << on_off(!NO_FFT) << "\n"
       << "Capacitive Induction       : " << on_off(!NO_Capacitive) << "\n"
       << "uTPC Correction            : " << on_off(!NO_uTPC_Correction) << "\n"
       << "uTPC T0 Override           : " << (T0_TPC_Override >= 0.0 ? to_string(T0_TPC_Override) + " ns" : string("auto")) << "\n"
       << "Cluster Max dT Cut         : " << (Cluster_Max_dT_ns > 0.0 ? to_string(Cluster_Max_dT_ns) + " ns" : string("OFF")) << "\n"
       << "Cluster Dead Strip Gap     : " << dead_strip << "\n"
       << "Delta-Ray Lateral Range    : " << (Enable_Delta_Rays
                                                 ? (string("ON (max_e = ") + to_string(Delta_Ray_Max_Elec) + ")")
                                                 : string("OFF")) << "\n"
       << "Cathode Delta-Rays         : " << ((Enable_Delta_Rays && Enable_Cathode_Delta_Rays && Cathode_Delta_Prob > 0.0)
                                                 ? (string("ON (P = ") + Form("%.4f", Cathode_Delta_Prob) + ")")
                                                 : string("OFF")) << "\n"
       << "Micro-Well Hex Grid Pitch  : " << (MicroWell_Pitch_mm > 0.0 ? to_string(MicroWell_Pitch_mm) + " mm" : string("OFF")) << "\n"
       << "TIGER Threshold Dispersion : " << (TIGER_Thr_Sigma_fC > 0.0 ? to_string(TIGER_Thr_Sigma_fC) + " fC" : string("OFF")) << "\n"
       << "TORA Shaper Order          : " << (TORA_Shaper_CC ? string("3 (Bessel complex-pole)") : to_string(TORA_shaper_order)) << "\n"
       << "TORA Charge Mode           : " << (TORA_ToT_Charge ? string("Linear ToT (0.25 fC/ns, 5 ns TDC)") : string("Peak amplitude")) << "\n"
       << "Resistive Model            : Riegler (2016) Multilayer Exact"
       << (Enable_FE_Coupling
             ? Form(" [Top-Cu GND: d2=%.3f mm, eps2=%.2f]", Resistive_d2_mm, Resistive_eps_r2)
             : " [Drift-cathode legacy]") << "\n";
  if (Enable_FE_Coupling) {
    const double p_mm = stod(var[25]);
    const StripCapParams cap = Compute_Strip_Capacitances(p_mm);
    const double r_in = Get_Effective_FE_R_in_Ohm(elec_code);
    const double c_in = Get_Effective_FE_C_in_pF(elec_code);
    const double eta_cap = (c_in > 0.0) ? (c_in / (c_in + cap.C_self)) : 1.0;
    info << "FE Coupling (R3+R4)        : ON"
         << Form(" (w=%.3f mm, L=%.1f cm, L_fan=%.1f cm, C_self=%.1f pF [C_gnd=%.1f, C_m1=%.2f, C_m2=%.2f], R_in=%.0f Ohm, C_in=%.0f pF, eta_cap=%.3f, FR4_underpass=%s, SatCollapse=%s",
                 cap.w_mm, Strip_Length_cm, Fanout_Length_cm,
                 cap.C_self, cap.C_gnd, cap.C_m1, cap.C_m2, r_in, c_in, eta_cap,
                 Enable_FR4_Underpass ? "ON" : "OFF",
                 Enable_FE_Sat_Collapse ? Form("ON(Qsat=%.1ffC,k=%.2f)", Get_Effective_FE_Q_sat_fC(elec_code), FE_Q_sat_Ballistic_Factor) : "OFF")
         << Form(", DLC_SelfChg=%s", Enable_DLC_SelfCharging ? "ON" : "OFF")
         << (elec_code == 0 ? Form(", APV_SatUS=%s", Enable_APV_Sat_Undershoot ? "ON" : "OFF") : "") << ")\n";
  } else {
    info << "FE Coupling (R3+R4)        : OFF\n";
  }
  info << "Plot Hits Above Thr        : " << on_off(Print_Plot_Above_Thr) << "\n"
       << "Seed                       : " << SEED << "\n"
       << "Time Window (n_ns)         : " << n_ns << " ns (+ " << n_ns_buffer << " ns buffer)\n"
       << "================================================================================\n";

  info.close();
  cout << "Simulation info written: " << info_path << endl;
}

void Run_i(string folder_i, int angle_i){
  // Seed global ROOT RNG so TF1::GetRandom() is reproducible when SEED > 0
  if (gRandom) gRandom->SetSeed(SEED);

  const auto wall_start   = chrono::system_clock::now();
  const auto steady_start = chrono::steady_clock::now();
  const string start_datetime = FormatDateTime(wall_start);

  double aangle = angle_i*TMath::DegToRad();
  ifstream infile;
  infile.open("run_list.txt", ios::in);
  const int var_size = 27;
  string var[var_size];
  // 0  -> runID
  // 1  -> nEvent
  // 2  -> Gain Factor
  // 3  -> Space Diffusion Factor
  // 4  -> Time  Diffusion Factor
  // 5  -> Resistive_sq_MOhm [MOhm/sq]
  // 6  -> Resistive_d1_mm [mm]
  // 7  -> Resistive_eps_r1
  // 8  -> Resistive_hq_mm [mm]
  // 9  -> Mean Detector Gain
  // 10 -> Noise [fC]
  // 11 -> Threshold [fC]
  // 12 -> Ion Tail signal length [ns]
  // 13 -> Ratio signal Slow(ion) over Fast(electron)+Slow(ion)
  // 14 -> APV ped
  // 15 -> APV threshold user factor
  // 16 -> TIGER v_thr E [fC]
  // 17 -> TIGER v_thr T [fC]
  // 18 -> TORA v_thr rise [fC]
  // 19 -> TORA v_thr trail [fC]
  // 20 -> TORA gain [mV/fC]
  // 21 -> TORA peak_time (tau) [ns]
  // 22 -> FFT min freq. cut [Hz]
  // 23 -> FFT max freq. cut [Hz]
  // 24 -> Electronics (0=APV, 1=TIGER, 2=TORA)
  // 25 -> Strip Pitch [mm]
  // 26 -> Drift Gap [mm]
  var[0]="?";
  string line;
  while(getline(infile, line)){
    istringstream iss(line);
    if(!(iss >> var[0] >> var[1] >> var[2] >> var[3] >> var[4] >> var[5] >> var[6] >> var[7]
             >> var[8] >> var[9] >> var[10] >> var[11] >> var[12] >> var[13] >> var[14] >> var[15]
             >> var[16] >> var[17] >> var[18] >> var[19] >> var[20] >> var[21] >> var[22] >> var[23]
             >> var[24] >> var[25] >> var[26])){
      var[0]="?";
      continue;
    }
    if(var[0]==folder_i) {
      nshot = stoi(var[1]);
      break;
    }
    else{
      var[0]="?";
    }
  }
  
  string name_ang = Form("run_angle%i.root",(int)angle_i);
  if(var[0]=="?") {
    cout<<"ERROR: Check the file run_list.txt"<<endl;
    return;
  }
  if(g_override_drift_gap > 0.0) {
    ostringstream oss;
    oss << g_override_drift_gap;
    var[26] = oss.str();
  }
  if(g_override_strip_pitch > 0.0) {
    ostringstream oss;
    oss << g_override_strip_pitch;
    var[25] = oss.str();
  }
  auto apply_override = [](double ov, string& dst) {
    if(ov >= 0.0) { ostringstream oss; oss << ov; dst = oss.str(); }
  };
  apply_override(g_override_it_length,  var[12]);
  apply_override(g_override_it_ratio,   var[13]);
  apply_override(g_override_gain_fctr,  var[2]);
  apply_override(g_override_space_diff, var[3]);
  apply_override(g_override_res_sq,     var[5]);
  apply_override(g_override_res_d1,     var[6]);
  apply_override(g_override_res_eps,    var[7]);
  apply_override(g_override_res_hq,     var[8]);
  apply_override(g_override_det_gain,   var[9]);
  if(g_override_gain_pivot > 0.0 && g_override_gain_slope != 1.0) {
    // Log-linear HV gain-slope scaling around pivot: G' = G0 * (G / G0)^beta
    const double g_base = stod(var[9]);
    if(g_base > 0.0) {
      const double g_scaled = g_override_gain_pivot * TMath::Power(g_base / g_override_gain_pivot, g_override_gain_slope);
      ostringstream oss;
      oss << g_scaled;
      var[9] = oss.str();
    }
  }
  apply_override(g_override_noise_fc,     var[10]);
  apply_override(g_override_apv_ped,      var[14]);
  apply_override(g_override_apv_thr,      var[15]);
  apply_override(g_override_tiger_thr_e,  var[16]);
  apply_override(g_override_tiger_thr_t,  var[17]);
  Resistive_sq_MOhm = stod(var[5]);
  Resistive_d1_mm   = stod(var[6]);
  Resistive_eps_r1  = stod(var[7]);
  Resistive_hq_mm   = stod(var[8]);
  const double drift_gap_mm = stod(var[26]);
  if(drift_gap_mm <= 0.0) {
    cerr << "ERROR: Drift_Gap must be > 0 mm (got " << var[26] << ")" << endl;
    return;
  }
  if(g_override_nevents > 0) {
    var[1] = to_string(g_override_nevents);
    nshot = g_override_nevents;
  }
  //if(folder_i=="1" || folder_i=="2"){
  if(false){
    /*
    cout<<"SIMULATE TRIPLE-GEM"<<endl;
    PARSIFAL *tripleGEM = new PARSIFAL();
    tripleGEM->Set_Particle_AngleXZ(aangle);
    tripleGEM->Set_OutfileName(folder_i,name_ang);
    tripleGEM->Set_nShots(nshot);
    tripleGEM->Initialization_tripleGEM();
    tripleGEM->Set_GainFactor(stod(var[2]));
    tripleGEM->Set_SpaceDiffusionFactor(stod(var[3]));
    tripleGEM->Set_TimeDiffusionFactor(stod(var[4]));
    tripleGEM->Run();
    tripleGEM->Terminate();
    delete tripleGEM;
    */
  }
  else{
    if(Bfield){
      throw std::runtime_error(
        "Magnetic field (--bfield 1) is not implemented for Setup == 1 (u-RWELL). "
        "Magboltz B-field drift/diffusion tables are not yet populated for Ar/CO2/CF4 (45:15:40).");
    }
    cout<<"SIMULATER µRWELL"<<endl;
    PARSIFAL *rwell = new PARSIFAL();
    // Pre init
    rwell->Set_Particle_AngleXZ(aangle);
    rwell->Set_OutfileName(folder_i,name_ang);
    rwell->Set_nShots(stoi(var[1])); 
    rwell->Set_Electronics(stod(var[24]));
    rwell->Set_Strip_Pitch(stod(var[25]));
    rwell->Set_Drift_Gap(drift_gap_mm);
    // Init
    rwell->Initialization_rwell();
    // Post Init
    rwell->Set_GainFactor(stod(var[2]));
    rwell->Set_SpaceDiffusionFactor(stod(var[3]));
    rwell->Set_TimeDiffusionFactor(stod(var[4]));
    rwell->Set_MeanDetectorGain(stod(var[9]));
    rwell->Set_TORA_tau(stod(var[21]));
    double noise_fc_eff = stod(var[10]);
    double apv_ped_eff  = stod(var[14]);
    double enc_dlc_eff  = 0.0;
    if(Enable_DLC_AC_Model && !NO_Resistive && Resistive_sq_MOhm > 0.0 && noise_fc_eff > 0.0){
      const double pitch_mm = stod(var[25]);
      const int elec_code   = static_cast<int>(stod(var[24]));
      // Anchor C_ref and DLC thermal noise baseline at nominal R_sq = 45 MOhm/sq so baseline runs have 0% drift
      constexpr double r_sq_ref = 45.0;
      const double c_cur = Compute_Strip_Capacitances(pitch_mm).C_self;
      const double c_ref = Compute_Strip_Capacitances(pitch_mm, r_sq_ref).C_self;
      // ASIC-specific CSA series noise parameters (enc0 [e-], enc_slope [e-/pF])
      double enc0 = 250.0, enc_slope = 36.0; // APV25-S1 default
      if(elec_code == 1){ enc0 = 400.0; enc_slope = 16.0; }      // TIGER
      else if(elec_code == 2){ enc0 = 350.0; enc_slope = 20.0; } // TORA
      const double enc_csa     = noise_fc_eff * (enc0 + enc_slope * c_cur) / (enc0 + enc_slope * c_ref);
      // Non-monotonic 3D Elmer harmonic FDT DLC thermal noise (Studies N2/N3)
      enc_dlc_eff              = Compute_ENC_DLC_fC(elec_code, pitch_mm);
      const double enc_dlc_ref = Compute_ENC_DLC_fC(elec_code, pitch_mm, r_sq_ref);
      const double enc_tot_sq  = enc_csa * enc_csa + (enc_dlc_eff * enc_dlc_eff - enc_dlc_ref * enc_dlc_ref);
      const double enc_tot     = std::sqrt(std::max(0.25 * enc_csa * enc_csa, enc_tot_sq));
      // Propagate incremental noise variance in quadrature to explicit APV pedestal (preserve <=0 auto-sync)
      if(apv_ped_eff > 0.0){
        const double delta_var = enc_tot * enc_tot - noise_fc_eff * noise_fc_eff;
        apv_ped_eff = std::sqrt(std::max(0.25 * apv_ped_eff * apv_ped_eff,
                                         apv_ped_eff * apv_ped_eff + delta_var));
      }
      noise_fc_eff = enc_tot;
    }
    rwell->Set_Noise_fC(noise_fc_eff);
    rwell->Set_Threshold_fC(stod(var[11]));
    rwell->Set_IonTailLength(stod(var[12]));
    rwell->Set_FastSlowRatio(stod(var[13]));
    rwell->Set_APV_ped(apv_ped_eff);
    rwell->Set_APV_thr(stod(var[15]));
    rwell->Set_TIGER_thr_E(stod(var[16]));
    rwell->Set_TIGER_thr_T(stod(var[17]));
    rwell->Set_TORA_thr_rise(stod(var[18]));
    rwell->Set_TORA_thr_trail(stod(var[19]));
    rwell->Set_gain_TORA(stod(var[20]));
    rwell->Set_FFT_fmin(stod(var[22]));
    rwell->Set_FFT_fmax(stod(var[23]));
    rwell->Update_param_TORA();
    // Run
    const auto run_start = chrono::steady_clock::now();
    rwell->Run();
    const auto run_end = chrono::steady_clock::now();
    TString root_outfile = rwell->GetOutfileName();
    NoiseReport noise_rep = rwell->Get_NoiseReport();
    rwell->Terminate(); 
    delete rwell;

    const auto wall_end   = chrono::system_clock::now();
    const auto steady_end = chrono::steady_clock::now();
    const double sim_run_sec = chrono::duration<double>(run_end - run_start).count();
    const double total_elapsed_sec = chrono::duration<double>(steady_end - steady_start).count();

    const char* data_dir_env = getenv("PARSIFAL_data");
    string base_dir = data_dir_env ? string(data_dir_env) : string("data");
    string info_path = base_dir + "/" + folder_i + "/info_sim_angle" + to_string(angle_i) + ".txt";
    Write_InfoSim(info_path, var, angle_i, aangle, root_outfile,
                  start_datetime, FormatDateTime(wall_end),
                  sim_run_sec, total_elapsed_sec, noise_rep,
                  noise_fc_eff, apv_ped_eff, enc_dlc_eff);
  }
  return;
}

static void PrintUsage(const char* prog) {
  cerr << "Usage: " << prog << " <runID> [angle_deg] [options]\n"
       << "Optional runtime overrides:\n"
       << "  --seed <U>          Random seed (0 = random, >0 = deterministic)\n"
       << "  --nevents <N>       Override number of events from run_list.txt\n"
       << "  --bfield <0|1>      Enable/disable magnetic field\n"
       << "  --no-noise <0|1>    Disable/enable noise\n"
       << "  --no-sat <0|1>      Disable/enable saturation\n"
       << "  --no-fft <0|1>      Disable/enable FFT filter\n"
       << "  --plot-hits <0|1>   Save PDF/PNG waveforms for hits above threshold\n"
       << "  --plot-apv-qt <0|1> Save APV average Q(t) histograms (apv_Qi_0..7) in ROOT output\n"
       << "  --tora-shaper <1|3>      TORA shaper order (1 or 3, default 3)\n"
       << "  --tora-shaper-cc <0|1>   Enable TORA 3rd-order Bessel complex-pole shaper (1 real + 2 c.c., default 0)\n"
       << "  --tora-tot-charge <0|1>  Enable TORA ballistic linear-ToT charge readout (5 ns TDC step, default 0)\n"
       << "  --delta-rays <0|1>       Enable delta-ray lateral range + Rutherford tail (>200 e-) (default 1)\n"
       << "  --delta-ray-max-e <N>    Max electrons in extended Rutherford delta-ray tail (default 2000; <=200 disables tail)\n"
       << "  --cathode-delta <0|1>    Enable cathode-extracted delta rays (FR4+Cu, default 1)\n"
       << "  --cathode-delta-prob <p> Per-muon cathode delta-ray probability at 0 deg (default 0.046)\n"
       << "  --microwell-pitch <mm>   Enable hexagonal micro-well grid snapping [mm] (0 = OFF; physical 0.140)\n"
       << "  --tiger-thr-sigma <fC>   Enable per-channel TIGER threshold dispersion [fC] (0 = OFF; default 1.8)\n"
       << "  --gaussian-noise <0|1>   Enable calibrated Gaussian white noise on APV/TIGER (default 1; always ON for TORA)\n"
       << "  --apv-series-noise <0|1> Enable differentiated CSA series voltage noise on APV25 (default 1 = ON; 0 = legacy monopolar)\n"
       << "  --recalib-noise <0|1>    Force noise recalibration ignoring src/Electronics/noise_calib.txt cache\n"
       << "  --apv-clock-jitter <0|1> Enable common-mode 25 ns APV25 clock phase jitter (default 0 = OFF)\n"
       << "  --resistive-sq <MOhm/sq> Override Resistive_sq_MOhm [MOhm/sq] from run_list.txt (default 82.5)\n"
       << "  --resistive-d1 <mm>      Override Resistive_d1_mm [mm] from run_list.txt (default 0.050)\n"
       << "  --resistive-eps <val>    Override Resistive_eps_r1 from run_list.txt (default 3.5)\n"
       << "  --resistive-hq <mm>      Override Resistive_hq_mm [mm] from run_list.txt (default 0.103)\n"
       << "  --crosstalk <0..0.25>    Nearest-neighbor inter-strip capacitive crosstalk fraction (default 0.0)\n"
       << "  --fe-coupling <0|1>      Enable R3+R4+R5 unified Top-Cu Riegler + coupled multi-strip CSA circuit ODE (default 1 = ON)\n"
       << "  --resistive-d2 <mm>      Perforated Top-Cu ground plane height above DLC [mm] when --fe-coupling 1 (default 0.050)\n"
       << "  --resistive-eps2 <val>   Effective permittivity of perforated Top-Cu Kapton when --fe-coupling 1 (default 2.86)\n"
       << "  --strip-width <mm>       Readout strip width [mm] for R3+R4 capacitance (<=0 = auto from pitch table: 0.15/0.60/1.00/1.40)\n"
       << "  --strip-length <cm>      Active strip length [cm] for R3+R4 capacitance (default 40.0)\n"
       << "  --fanout-length <cm>     Ungrounded FR4 fan-out length [cm] for R3+R4 capacitance (default 10.0; 0 disables)\n"
       << "  --fe-rin <Ohm>           CSA input resistance [Ohm] (<=0 = auto per ASIC: APV=350, TIGER=180, TORA=200)\n"
       << "  --fe-cin <pF>            CSA input capacitance [pF] (<=0 = auto per ASIC: APV=220, TIGER=300, TORA=250)\n"
       << "  --fr4-underpass <0|1>    3D FR4 substrate gap-underpass correction in Riegler kernel when --fe-coupling 1 (default 1 = ON)\n"
       << "  --fe-sat-collapse <0|1>  Nonlinear CSA virtual-ground collapse in saturation when --fe-coupling 1 (default 1 = ON)\n"
       << "  --fe-qsat <fC>           CSA saturation charge threshold [fC] override (<=0 = auto per-channel ceiling * --fe-qsat-k)\n"
       << "  --fe-qsat-k <val>        Ballistic-deficit multiplier Q_csa_collapse / Q_sat_shaper (default 1.15)\n"
       << "  --apv-sat-undershoot <0|1> Causal APV25-S1 saturation undershoot recovery when --fe-coupling 1 (default 1 = ON)\n"
       << "  --dlc-self-charging <0|1>  Dynamic 2D local DLC self-charging gain roll-off during drift when --fe-coupling 1 (default 1 = ON)\n"
       << "  --strip-pitch <mm>       Override Strip_Pitch [mm] from run_list.txt\n"
       << "  --substrip-bins <N>      Sub-strip bins for resistive induction (1..32, default 8)\n"
       << "  --ion-tail-mode <0|1|2>  Ion tail shape: 2 = box+exp (default), 1 = exponential, 0 = boxcar\n"
       << "  --it-length <ns>         Override IT_Length [ns] from run_list.txt\n"
       << "  --it-box <ns>            Box plateau duration [ns] for --ion-tail-mode 2 (default 23.1 ns)\n"
       << "  --it-tail <ns>           Exponential decay tau [ns] for --ion-tail-mode 2 (default 32.0 ns)\n"
       << "  --it-ratio <0..1>        Override IT_ratio from run_list.txt\n"
       << "  --gain-fctr <val>        Override GainFctr from run_list.txt\n"
       << "  --det-gain <val>         Override DetGain from run_list.txt\n"
       << "  --gain-slope <beta>      Scale HV log-gain slope around --gain-pivot: G' = G0 * (G/G0)^beta (default 1.14)\n"
       << "  --gain-pivot <G0>        Pivot gain G0 for --gain-slope scaling (default 4000.0; <=0 = disabled)\n"
       << "  --noise-fc <fC>          Override Noise_fC [fC] from run_list.txt\n"
       << "  --apv-ped <fC>           Override APV_ped [fC] from run_list.txt (0 = auto-sync to Noise_fC)\n"
       << "  --apv-thr <val>          Override APV_thr factor from run_list.txt\n"
       << "  --tiger-thr-e <fC>       Override TIGER_E_fC_thr [fC] from run_list.txt\n"
       << "  --tiger-thr-t <fC>       Override TIGER_T_fC_thr [fC] from run_list.txt\n"
       << "  --space-diff <val>       Override SpaceDiffFctr from run_list.txt\n"
       << "  --drift-slope <ns/cm>    Override uRWELL drift time slope (default 100.0 ns/cm)\n"
       << "  --drift-gap <mm>         Override Drift_Gap [mm] from run_list.txt (default 6.0 mm)\n"
       << "  --apv-sat <ADC>          Override APV25 saturation ceiling [ADC] (default 2020)\n"
       << "  --t0-tpc <ns>            Override uTPC T0 [ns] (<0 = auto per setup/ASIC)\n"
       << "  --cluster-dt <ns>        Max time gap between consecutive hits in a cluster (default 250 ns; <=0 disables)\n"
       << "  --dead-strip <N>         Max skipped/dead strips bridged inside a cluster (default 2; >=0)\n";
}

int main(int argc, char* argv[]){
  if(argc<2) {
    PrintUsage(argv[0]);
    return 1;
  }
  string folder = argv[1];
  if(argc<3){
    const int n_angle = 7;
    int angles[n_angle]={0,5,7,10,15,20,30};
    for(int iangle=0;iangle<n_angle;iangle++){
      gSystem->Exec(Form("echo RUN %s angle: %i",folder.c_str(),angles[iangle])); 
      gSystem->Exec(Form("./bin/Simulate %s %i &",folder.c_str(),angles[iangle]));
    }
  }
  else {
    int angle = atoi(argv[2]);
    // Parse optional runtime CLI flags
    for(int i = 3; i < argc; i++){
      string arg = argv[i];
      auto need_val = [&](const string& flag) {
        if(i + 1 >= argc){
          cerr << "ERROR: missing value for " << flag << endl;
          PrintUsage(argv[0]);
          return false;
        }
        return true;
      };
      if(arg == "--seed")        { if(!need_val(arg)) return 1; SEED = static_cast<UInt_t>(stoul(argv[++i])); }
      else if(arg == "--nevents"){ if(!need_val(arg)) return 1; g_override_nevents = stoi(argv[++i]); }
      else if(arg == "--bfield") { if(!need_val(arg)) return 1; Bfield = (stoi(argv[++i]) != 0); }
      else if(arg == "--no-noise"){ if(!need_val(arg)) return 1; NO_Noise = (stoi(argv[++i]) != 0); }
      else if(arg == "--no-sat") { if(!need_val(arg)) return 1; NO_Saturation = (stoi(argv[++i]) != 0); }
      else if(arg == "--no-fft") { if(!need_val(arg)) return 1; NO_FFT = (stoi(argv[++i]) != 0); }
      else if(arg == "--plot-hits"){ if(!need_val(arg)) return 1; Print_Plot_Above_Thr = (stoi(argv[++i]) != 0); }
      else if(arg == "--plot-apv-qt"){ if(!need_val(arg)) return 1; Plot_Histo_Qt_APV = (stoi(argv[++i]) != 0); }
      else if(arg == "--tora-shaper"){ if(!need_val(arg)) return 1; TORA_shaper_order = stoi(argv[++i]); }
      else if(arg == "--tora-shaper-cc"){ if(!need_val(arg)) return 1; TORA_Shaper_CC = (stoi(argv[++i]) != 0); }
      else if(arg == "--tora-tot-charge"){ if(!need_val(arg)) return 1; TORA_ToT_Charge = (stoi(argv[++i]) != 0); }
      else if(arg == "--delta-rays"){ if(!need_val(arg)) return 1; Enable_Delta_Rays = (stoi(argv[++i]) != 0); }
      else if(arg == "--delta-ray-max-e"){ if(!need_val(arg)) return 1; Delta_Ray_Max_Elec = stoi(argv[++i]); if(Delta_Ray_Max_Elec < 4){ cerr << "ERROR: --delta-ray-max-e must be >= 4" << endl; return 1; } }
      else if(arg == "--cathode-delta"){ if(!need_val(arg)) return 1; Enable_Cathode_Delta_Rays = (stoi(argv[++i]) != 0); }
      else if(arg == "--cathode-delta-prob"){ if(!need_val(arg)) return 1; Cathode_Delta_Prob = stod(argv[++i]); if(Cathode_Delta_Prob < 0.0 || Cathode_Delta_Prob > 1.0){ cerr << "ERROR: --cathode-delta-prob must be in [0, 1]" << endl; return 1; } }
      else if(arg == "--microwell-pitch"){ if(!need_val(arg)) return 1; MicroWell_Pitch_mm = stod(argv[++i]); if(MicroWell_Pitch_mm < 0.0){ cerr << "ERROR: --microwell-pitch must be >= 0 mm" << endl; return 1; } }
      else if(arg == "--tiger-thr-sigma"){ if(!need_val(arg)) return 1; TIGER_Thr_Sigma_fC = stod(argv[++i]); if(TIGER_Thr_Sigma_fC < 0.0){ cerr << "ERROR: --tiger-thr-sigma must be >= 0 fC" << endl; return 1; } }
      else if(arg == "--gaussian-noise"){ if(!need_val(arg)) return 1; Gaussian_Noise_APV_TIGER = (stoi(argv[++i]) != 0); }
      else if(arg == "--apv-series-noise"){ if(!need_val(arg)) return 1; APV_Series_Noise = (stoi(argv[++i]) != 0); }
      else if(arg == "--recalib-noise"){ if(!need_val(arg)) return 1; Recalib_Noise = (stoi(argv[++i]) != 0); }
      else if(arg == "--apv-clock-jitter"){ if(!need_val(arg)) return 1; APV_Clock_Jitter = (stoi(argv[++i]) != 0); }
      else if(arg == "--resistive-sq" || arg == "--riegler-rsq"){ if(!need_val(arg)) return 1; g_override_res_sq = stod(argv[++i]); }
      else if(arg == "--resistive-d1" || arg == "--riegler-d1"){ if(!need_val(arg)) return 1; g_override_res_d1 = stod(argv[++i]); }
      else if(arg == "--resistive-eps" || arg == "--riegler-eps"){ if(!need_val(arg)) return 1; g_override_res_eps = stod(argv[++i]); }
      else if(arg == "--resistive-hq" || arg == "--riegler-hq"){ if(!need_val(arg)) return 1; g_override_res_hq = stod(argv[++i]); }
      else if(arg == "--crosstalk"){ if(!need_val(arg)) return 1; Capacitive_Crosstalk = stod(argv[++i]); if(Capacitive_Crosstalk < 0.0 || Capacitive_Crosstalk > 0.25){ cerr << "ERROR: --crosstalk must be in [0, 0.25]" << endl; return 1; } }
      else if(arg == "--fe-coupling"){ if(!need_val(arg)) return 1; Enable_FE_Coupling = (stoi(argv[++i]) != 0); }
      else if(arg == "--resistive-d2"){ if(!need_val(arg)) return 1; Resistive_d2_mm = stod(argv[++i]); if(Resistive_d2_mm <= 0.0){ cerr << "ERROR: --resistive-d2 must be > 0 mm" << endl; return 1; } }
      else if(arg == "--resistive-eps2"){ if(!need_val(arg)) return 1; Resistive_eps_r2 = stod(argv[++i]); if(Resistive_eps_r2 < 1.0){ cerr << "ERROR: --resistive-eps2 must be >= 1.0" << endl; return 1; } }
      else if(arg == "--strip-width"){ if(!need_val(arg)) return 1; Strip_Width_mm = stod(argv[++i]); }
      else if(arg == "--strip-length"){ if(!need_val(arg)) return 1; Strip_Length_cm = stod(argv[++i]); if(Strip_Length_cm <= 0.0){ cerr << "ERROR: --strip-length must be > 0 cm" << endl; return 1; } }
      else if(arg == "--fanout-length"){ if(!need_val(arg)) return 1; Fanout_Length_cm = stod(argv[++i]); if(Fanout_Length_cm < 0.0){ cerr << "ERROR: --fanout-length must be >= 0 cm" << endl; return 1; } }
      else if(arg == "--fe-rin"){ if(!need_val(arg)) return 1; FE_R_in_Ohm = stod(argv[++i]); }
      else if(arg == "--fe-cin"){ if(!need_val(arg)) return 1; FE_C_in_pF = stod(argv[++i]); }
      else if(arg == "--fr4-underpass"){ if(!need_val(arg)) return 1; Enable_FR4_Underpass = (stoi(argv[++i]) != 0); }
      else if(arg == "--fe-sat-collapse"){ if(!need_val(arg)) return 1; Enable_FE_Sat_Collapse = (stoi(argv[++i]) != 0); }
      else if(arg == "--fe-qsat"){ if(!need_val(arg)) return 1; FE_Q_sat_fC = stod(argv[++i]); }
      else if(arg == "--fe-qsat-k"){ if(!need_val(arg)) return 1; FE_Q_sat_Ballistic_Factor = stod(argv[++i]); if(FE_Q_sat_Ballistic_Factor < 1.0){ cerr << "ERROR: --fe-qsat-k must be >= 1.0" << endl; return 1; } }
      else if(arg == "--fe-sat-cond-frac"){ if(!need_val(arg)) return 1; FE_Sat_Cond_Frac = stod(argv[++i]); if(FE_Sat_Cond_Frac < 0.0 || FE_Sat_Cond_Frac > 1.0){ cerr << "ERROR: --fe-sat-cond-frac must be in [0, 1]" << endl; return 1; } }
      else if(arg == "--apv-sat-undershoot"){ if(!need_val(arg)) return 1; Enable_APV_Sat_Undershoot = (stoi(argv[++i]) != 0); }
      else if(arg == "--dlc-self-charging"){ if(!need_val(arg)) return 1; Enable_DLC_SelfCharging = (stoi(argv[++i]) != 0); }
      else if(arg == "--dlc-ac-model"){ if(!need_val(arg)) return 1; Enable_DLC_AC_Model = (stoi(argv[++i]) != 0); }
      else if(arg == "--strip-pitch"){ if(!need_val(arg)) return 1; g_override_strip_pitch = stod(argv[++i]); if(g_override_strip_pitch <= 0.0){ cerr << "ERROR: --strip-pitch must be > 0 mm" << endl; return 1; } }
      else if(arg == "--substrip-bins"){ if(!need_val(arg)) return 1; Resistive_SubStrip_Bins = stoi(argv[++i]); }
      else if(arg == "--ion-tail-mode"){ if(!need_val(arg)) return 1; Ion_Tail_Mode = stoi(argv[++i]); }
      else if(arg == "--it-length"){ if(!need_val(arg)) return 1; g_override_it_length = stod(argv[++i]); }
      else if(arg == "--it-box"){ if(!need_val(arg)) return 1; Ion_Tail_Box_ns = stod(argv[++i]); if(Ion_Tail_Box_ns < 0.0){ cerr << "ERROR: --it-box must be >= 0 ns" << endl; return 1; } }
      else if(arg == "--it-tail"){ if(!need_val(arg)) return 1; Ion_Tail_Exp_ns = stod(argv[++i]); if(Ion_Tail_Exp_ns < 0.0){ cerr << "ERROR: --it-tail must be >= 0 ns" << endl; return 1; } }
      else if(arg == "--it-ratio"){ if(!need_val(arg)) return 1; g_override_it_ratio = stod(argv[++i]); }
      else if(arg == "--gain-fctr"){ if(!need_val(arg)) return 1; g_override_gain_fctr = stod(argv[++i]); }
      else if(arg == "--det-gain"){ if(!need_val(arg)) return 1; g_override_det_gain = stod(argv[++i]); if(g_override_det_gain <= 0.0){ cerr << "ERROR: --det-gain must be > 0" << endl; return 1; } }
      else if(arg == "--gain-slope"){ if(!need_val(arg)) return 1; g_override_gain_slope = stod(argv[++i]); if(g_override_gain_slope <= 0.0){ cerr << "ERROR: --gain-slope must be > 0" << endl; return 1; } }
      else if(arg == "--gain-pivot"){ if(!need_val(arg)) return 1; g_override_gain_pivot = stod(argv[++i]); }
      else if(arg == "--noise-fc"){ if(!need_val(arg)) return 1; g_override_noise_fc = stod(argv[++i]); if(g_override_noise_fc < 0.0){ cerr << "ERROR: --noise-fc must be >= 0" << endl; return 1; } }
      else if(arg == "--apv-ped"){ if(!need_val(arg)) return 1; g_override_apv_ped = stod(argv[++i]); if(g_override_apv_ped < 0.0){ cerr << "ERROR: --apv-ped must be >= 0 (0 = auto-sync to Noise_fC)" << endl; return 1; } }
      else if(arg == "--apv-thr"){ if(!need_val(arg)) return 1; g_override_apv_thr = stod(argv[++i]); if(g_override_apv_thr < 0.0){ cerr << "ERROR: --apv-thr must be >= 0" << endl; return 1; } }
      else if(arg == "--tiger-thr-e"){ if(!need_val(arg)) return 1; g_override_tiger_thr_e = stod(argv[++i]); if(g_override_tiger_thr_e < 0.0){ cerr << "ERROR: --tiger-thr-e must be >= 0" << endl; return 1; } }
      else if(arg == "--tiger-thr-t"){ if(!need_val(arg)) return 1; g_override_tiger_thr_t = stod(argv[++i]); if(g_override_tiger_thr_t < 0.0){ cerr << "ERROR: --tiger-thr-t must be >= 0" << endl; return 1; } }
      else if(arg == "--space-diff"){ if(!need_val(arg)) return 1; g_override_space_diff = stod(argv[++i]); }
      else if(arg == "--drift-slope"){ if(!need_val(arg)) return 1; Drift_Time_Slope = stod(argv[++i]); }
      else if(arg == "--drift-gap"){ if(!need_val(arg)) return 1; g_override_drift_gap = stod(argv[++i]); if(g_override_drift_gap <= 0.0){ cerr << "ERROR: --drift-gap must be > 0 mm" << endl; return 1; } }
      else if(arg == "--apv-sat"){ if(!need_val(arg)) return 1; saturation_APV = stod(argv[++i]); if(saturation_APV <= 0.0){ cerr << "ERROR: --apv-sat must be > 0 ADC" << endl; return 1; } }
      else if(arg == "--t0-tpc"){ if(!need_val(arg)) return 1; T0_TPC_Override = stod(argv[++i]); }
      else if(arg == "--cluster-dt"){ if(!need_val(arg)) return 1; Cluster_Max_dT_ns = stod(argv[++i]); }
      else if(arg == "--dead-strip"){ if(!need_val(arg)) return 1; dead_strip = stoi(argv[++i]); if(dead_strip < 0){ cerr << "ERROR: --dead-strip must be >= 0" << endl; return 1; } }
      else if(arg == "-h" || arg == "--help"){ PrintUsage(argv[0]); return 0; }
      else {
        cerr << "ERROR: unknown option '" << arg << "'" << endl;
        PrintUsage(argv[0]);
        return 1;
      }
    }
    try {
      Run_i(folder,angle);
    } catch(const std::exception& ex) {
      cerr << "ERROR: " << ex.what() << endl;
      return 1;
    }
  }
  return 0;
};
