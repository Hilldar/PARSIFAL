#ifndef Readout_h
#define Readout_h
#include "Common/Common.h"
#include "Common/FastRNG.h"
#include "Geometry/Geometry.h"
#include "Common/Position.h"
#include "Common/Secondary.h"
#include "Common/ElectronicChannel.h"
#include "TF1.h"
#include "TVirtualFFT.h"
#include <cmath>
#include <cstdint>
using namespace std;
namespace PARSIFAL2{
  struct NoiseReport {
    int      electronics              = -1; // 0=APV, 1=TIGER, 2=TORA
    bool     gaussian_mode            = false;
    bool     calibrated               = false;
    bool     from_cache               = false;
    int      shaper_order             = 0;
    double   tau_ns                   = 0.0;
    double   fft_fmin_hz              = 0.0;
    double   fft_fmax_hz              = 0.0;
    bool     fft_active               = false;
    double   white_noise_fC           = 0.0;
    double   elec_noise_fC            = 0.0;
    double   target_total_fC          = 0.0;
    double   slope_analytical         = 0.0;
    double   slope_used               = 0.0;
    double   slope_aux                = 0.0; // TIGER T-branch slope (0 for APV/TORA)
    double   mc_white_req_fC          = 0.0;
    double   mc_white_meas_fC         = 0.0;
    double   mc_rel_diff_pct          = 0.0;
    double   noise_amp_applied        = 0.0;
    // In-situ read-only monitoring on zero-signal channels (primary branch)
    uint64_t insitu_n_samples         = 0;
    uint64_t insitu_n_empty_ch        = 0;
    uint64_t insitu_n_empty_above_thr = 0;
    double   insitu_mean_fC           = 0.0;
    double   insitu_m2_fC2            = 0.0;
    // Auxiliary in-situ stats (TIGER T-branch)
    uint64_t insitu_aux_n_samples     = 0;
    uint64_t insitu_aux_above_thr     = 0;
    double   insitu_aux_mean_fC       = 0.0;
    double   insitu_aux_m2_fC2        = 0.0;
    // Run-level noise-only fired strips and noise-rate monitoring (post Extract_Charge_Time)
    uint64_t n_events                 = 0;   // Simulated events processed
    uint64_t n_strips_per_evt         = 0;   // Simulated strips per event
    uint64_t n_total_ch               = 0;   // Total simulated strip-windows (n_events * n_strips_per_evt)
    double   acq_window_ns            = 0.0; // Acquisition time window per event per strip [ns]
    uint64_t noise_fired_strips       = 0;   // Zero-signal strips with AboveThr == true (fired purely by noise)
    uint64_t noise_fired_events       = 0;   // Events with at least one noise-only fired strip

    double Get_InSitu_Std_fC() const {
      return (insitu_n_samples > 1)
                 ? std::sqrt(insitu_m2_fC2 / static_cast<double>(insitu_n_samples))
                 : 0.0;
    }
    double Get_InSitu_FakeRate_Pct() const {
      return (insitu_n_empty_ch > 0)
                 ? (100.0 * static_cast<double>(insitu_n_empty_above_thr) /
                    static_cast<double>(insitu_n_empty_ch))
                 : 0.0;
    }
    double Get_InSitu_Aux_Std_fC() const {
      return (insitu_aux_n_samples > 1)
                 ? std::sqrt(insitu_aux_m2_fC2 / static_cast<double>(insitu_aux_n_samples))
                 : 0.0;
    }
    double Get_InSitu_Aux_FakeRate_Pct() const {
      return (insitu_n_empty_ch > 0)
                 ? (100.0 * static_cast<double>(insitu_aux_above_thr) /
                    static_cast<double>(insitu_n_empty_ch))
                 : 0.0;
    }
    double Get_Empty_StripTime_s() const {
      return static_cast<double>(insitu_n_empty_ch) * acq_window_ns * 1e-9;
    }
    double Get_Total_StripTime_s() const {
      return static_cast<double>(n_total_ch) * acq_window_ns * 1e-9;
    }
    double Get_NoiseFired_Frac_Empty_Pct() const {
      return (insitu_n_empty_ch > 0)
                 ? (100.0 * static_cast<double>(noise_fired_strips) /
                    static_cast<double>(insitu_n_empty_ch))
                 : 0.0;
    }
    double Get_NoiseFired_PerEvt() const {
      return (n_events > 0)
                 ? (static_cast<double>(noise_fired_strips) / static_cast<double>(n_events))
                 : 0.0;
    }
    // Unbiased per-strip noise rate normalized to zero-signal strip-time [Hz/strip]
    double Get_NoiseRate_PerStrip_Hz() const {
      const double t_s = Get_Empty_StripTime_s();
      return (t_s > 0.0) ? (static_cast<double>(noise_fired_strips) / t_s) : 0.0;
    }
    double Get_NoiseRate_PerStrip_Err_Hz() const {
      const double t_s = Get_Empty_StripTime_s();
      return (t_s > 0.0 && noise_fired_strips > 0)
                 ? (std::sqrt(static_cast<double>(noise_fired_strips)) / t_s)
                 : 0.0;
    }
    // 90% C.L. Poisson upper limit (-ln(0.10) = 2.302585) when noise_fired_strips == 0 [Hz/strip]
    double Get_NoiseRate_PerStrip_UL90_Hz() const {
      const double t_s = Get_Empty_StripTime_s();
      return (t_s > 0.0) ? (2.302585092994046 / t_s) : 0.0;
    }
    // Observed per-strip noise rate normalized to total simulated strip-time (N_strips * N_evt * T_win) [Hz/strip]
    double Get_NoiseRate_AllStrips_Norm_Hz() const {
      const double t_s = Get_Total_StripTime_s();
      return (t_s > 0.0) ? (static_cast<double>(noise_fired_strips) / t_s) : 0.0;
    }
    // Equivalent total noise rate across all simulated strips (N_strips * per-strip unbiased rate) [Hz]
    double Get_NoiseRate_Detector_Hz() const {
      return Get_NoiseRate_PerStrip_Hz() * static_cast<double>(n_strips_per_evt);
    }
  };

  class Readout{
  public:
    //Constructur
    Readout(int setup, int electronics, Geometry *geometry);
    //Destructor
    ~Readout();
    //Function
    bool                       Get_PrintInfo     () {return PrintInfo;};
    bool                       Get_PrintNTuple   () {return PrintNTuple;};
    vector<ElectronicChannel*> Read              ();
    vector<ElectronicChannel*> Read              (vector<Secondary*>);
    int                        Define_View       ();
    void                       Define_ChannelID  (vector<Secondary*>);
    void                       Integrate_Charge  ();
    void                       Induce_on_channel (int type, double position, double time, int weight);
    ElectronicChannel*         Get_Channel       (int ich) {return channel.at(ich);};
    vector<ElectronicChannel*> Get_Channels      () {return channel;}
    int                        Get_N_Channels    () {return channel.size();};
    Geometry*                  Get_Geometry      () const {return geometry;};
    void                       Clean             () {for(size_t i=0;i<channel.size();i++) channel.at(i)->ResetNelectrons();};
    void                       Set_Noise_fC      (double io);
    void                       Set_Threshold_fC  (double io){threshold_fC=io;};
    void                       Set_IonTailLength (double io);
    void                       Apply_Ion_Tail    (double* arr, int len) const;
    void                       Set_FastSlowRatio (double io){IT_ratio_fast_slow=io;};
    void                       Set_APV_ped       (double io){mmdaq_ped=io;};
    void                       Set_APV_thr       (double io){mmdaq_thr_factor=io;};
    void                       Set_TIGER_thr_E   (double io);
    void                       Set_TIGER_thr_T   (double io);
    void                       Set_gain_TORA     (double io){gain_TORA=io;};
    void                       Set_TORA_tau      (double io){tau_TORA=io;};
    void                       Set_TORA_thr_rise_mV (double io){thrRise_TORA=io*gain_TORA; for(size_t i=0;i<channel.size();i++) channel.at(i)->Set_V_thrRise(thrRise_TORA);};
    void                       Set_TORA_thr_rise    (double io){thrRise_TORA=io;};
    void                       Set_TORA_thr_trail_mV (double io){thrTrail_TORA=io*gain_TORA; for(size_t i=0;i<channel.size();i++) channel.at(i)->Set_V_thrTrail(thrTrail_TORA);};
    void                       Set_TORA_thr_trail    (double io){thrTrail_TORA=io;};
    void                       Set_APV_Plot_Hit  (vector<TH1F*> io){_histo_hit_Qt_APV=io;};
    void                       Update_param_TORA ();
    void                       Finalize_Noise_Config();
    void                       Set_FFT_fmin      (double io){FFT_fmin=io;};
    void                       Set_FFT_fmax      (double io){FFT_fmax=io;};
    const NoiseReport&         Get_NoiseReport() const {return noise_report;};
    void                       Print_Noise_Summary() const;
    

  private:
    //Variable
    bool      PrintInfo;
    bool      PrintNTuple;
    TRandom3 *r;
    FastRNG   r_sat;
    int       Setup;
    int       Electronics;
    Geometry *geometry;
    vector<ElectronicChannel*> channel;
    //noise
    float     noise_amplitude; 
    double    sigma_noise_fC;
    double    threshold_fC;
    const float max_freq_noise = 340e-3; // 340 MHz (1timebin = 1ns)
    const float min_freq_noise =   1e-6 ;  // 1 kHz (1timebin = 1ns)
    const bool white_noise    = true;
    const bool noise_1_over_f = false;
    //apv
    float     mmdaq_ped;
    float     mmdaq_thr_factor;
    //tiger
    float     thrT_TIGER;
    float     thrE_TIGER;
    bool      TIGER_Get_Maximum;
    //tora
    float     thrRise_TORA;
    float     thrTrail_TORA;
    float     gain_TORA;
    float     tau_TORA;
    double    tora_shaper_pos_area_ns;
    NoiseReport noise_report;
     
    //ion tail signal contribution
    float     IT_Lenght ; //ns
    float     IT_amplitude; //fC/ns
    float     IT_ratio_fast_slow; // signal fraction due to ions and (1-ratio) due to electrons
    vector<double> it_exp_weights; // precomputed normalized exponential ion-tail weights (Ion_Tail_Mode == 1)
    //FFT filter
    double    FFT_fmin; //high-pass filter HZ
    double    FFT_fmax; //low-pass filter  Hz
    //Function
    void      Initialize();
    void      Set_PrintInfo     (bool io) {PrintInfo=io;};
    void      Set_PrintNTuple   (bool io) {PrintNTuple=io;};
    void      Set_Setup         (int io)  {Setup=io;};
    
    int       Get_Setup         () const  {return Setup;}
    int       Get_Electronics   () const  {return Electronics;}
    int       Get_ChannelID     (int type, Secondary* ele);
    void      Simulate_Electronics();
    void      Simulate_APV();
    void      Simulate_TIGER();
    void      Simulate_TORA();
    void      Initialize_APV();
    void      Initialize_TIGER();
    void      Initialize_TORA();
    //void      Background_APV();
    //void      Background_TIGER();
    void      Background();
    //void      Integration_APV();
    //void      Integration_TIGER();
    void      Integration();
    void      Filtering();
    void      Extract_Charge_Time();
    void      Sample_Channel_Params();
    void      Apply_FE_Coupling();
    void      Capacitive_Induction();
    void      Injection_External_Signal();
    void      Measure_Signal_Lenght();
    double    Get_Charge_APV(ElectronicChannel *ch);
    void      Measure_Time_APV(ElectronicChannel *ch);
    double    Get_Time_APV(ElectronicChannel *ch);
    double    Get_dTime_APV(ElectronicChannel *ch);
    double    Get_Charge_TIGER(ElectronicChannel *ch);
    double    Get_Time_TIGER(ElectronicChannel *ch);
    double    Get_dTime_TIGER(ElectronicChannel *ch);
    double    Get_Charge_TORA(ElectronicChannel *ch);
    double    Get_Time_TORA(ElectronicChannel *ch);
    double    Get_dTime_TORA(ElectronicChannel *ch);
    double    Get_gain_TORA() {return gain_TORA;};
    double    Get_thrRise_TORA() {return thrRise_TORA;};
    double    Get_thrTrail_TORA() {return thrTrail_TORA;};
    bool      Use_Gaussian_Noise() const {return (Get_Electronics() == 2) || Gaussian_Noise_APV_TIGER;};
    void      Calibrate_And_Validate_Noise();
    void      Accumulate_InSitu_Noise(const std::vector<uint8_t>& empty_ch);
    void      Accumulate_Noise_Hits(const std::vector<uint8_t>& empty_ch);
    double    TORA_shaper_unit(double t) const {
      if (t > 0 && tau_TORA > 0) return TMath::Exp(1.)*(t/tau_TORA*TMath::Exp(-t/tau_TORA));
      return 0;
    }
    double    TORA_shaper_3ord_unit(double t) const {
      if (t > 0 && tau_TORA > 0) return TMath::Power(t/tau_TORA, 3)*TMath::Exp(3*(1-t/tau_TORA));
      return 0;
    }
    // 3rd-order Bessel-Thomson complex-pole shaper (1 real + 2 complex-conjugate poles),
    // scaled so the impulse peak occurs at t = tau_TORA with unit peak amplitude.
    double    TORA_shaper_cc_unit(double t) const {
      if (t > 0.0 && tau_TORA > 0.0) {
        constexpr double a1    = 1.8890977860;
        constexpr double b1    = 1.4959511070;
        constexpr double w1    = 1.4271889108;
        constexpr double norm1 = 12.1594201489;
        constexpr double D1    = (a1 - b1) * (a1 - b1) + w1 * w1;
        constexpr double K     = norm1 / D1;
        constexpr double dw    = (a1 - b1) / w1;
        const double u = t / tau_TORA;
        return K * (std::exp(-a1 * u) - std::exp(-b1 * u) * (std::cos(w1 * u) - dw * std::sin(w1 * u)));
      }
      return 0.0;
    }


    // Persistent FFT plans and scratch buffers for Readout::Filtering()
    TVirtualFFT* fft_r2c_plan = nullptr;
    TVirtualFFT* fft_c2r_plan = nullptr;
    int fft_plan_nbin = 0;
    std::vector<double> fft_in_buf;
    std::vector<double> fft_re_buf;
    std::vector<double> fft_im_buf;
    std::vector<double> fft_out_buf;

    //Variable capacitive effect
    TF1* cap_probability_1;
    TF1* cap_probability_2;
    TF1* cap_time_1;
    TF1* cap_time_2;
    TF1* cap_charge_1;
    TF1* cap_charge_2;
    TRandom3 *r_cap;
    // Capacitive effect functions
    bool Capacitive_Induction_1(double q);
    bool Capacitive_Induction_2(double q);
    double Get_T_induced_1(double q, double t);
    double Get_T_induced_2(double q, double t);
    double Get_Q_induced_1(double q);
    double Get_Q_induced_2(double q);
    // APV
    double time, dtime;
    void Set_Time(double io){time=io;};
    double Get_Time(){return time;};
    void Set_dTime(double io){dtime=io;};
    double Get_dTime(){return dtime;};
    double APV_shaper(double t){
      if (t > 0) return TMath::Exp(1.)*(t/tau_APV*TMath::Exp(-t/tau_APV));
      return 0;
    }
    double TORA_shaper(double t){
      if (t > 0) return gain_TORA * TMath::Exp(1.)*(t/tau_TORA*TMath::Exp(-t/tau_TORA));
      return 0;
    }
    double TORA_shaper_3ord(double t){
      if (t > 0) return gain_TORA * TMath::Power(t/tau_TORA, 3)*TMath::Exp(3*(1-t/tau_TORA));
      return 0;
    }
    vector<TH1F*> _histo_hit_Qt_APV;
    //Tiger
    double T_branch(double t) {
      t = t - 10.;
      if (t > 0) return 2000 * (0.00181928 * exp(-t / 3.) - 0.0147059 * exp(-t / 20.) + 0.0128866 * exp(-t / 100.));
      return 0;
    }
    double E_branch(double t) {
      t = t - 5;
      if (t > 0) return 0.000627357 * (1358.7 * exp(-t * 0.0385647) * t + 1358.7 * exp(-t * 0.0114353) * t + 100164. * exp(-t * 0.0385647) - 100164. * exp(-0.0114353 * t));
      return 0;
    }

  };
}
#endif
