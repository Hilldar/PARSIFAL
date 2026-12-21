#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <omp.h>
#include <sstream>
#include <string>
#include <sys/file.h>
#include <unistd.h>
#include "Readout/Readout.h"
namespace PARSIFAL2{
  namespace {
    constexpr int kNoiseCacheVersion = 1;
    constexpr int kNoiseToyTraces    = 800;
    constexpr double kNoiseWarnPct   = 3.0;

    // Exact O(N) IIR shaper filters matching the discrete impulse responses in Readout.h.
    // Input x[0 .. total_ns - 2] corresponds to 1-based time indices it = 1 .. total_ns - 1;
    // output out[1 .. n_ns - 1] accumulates jt = n_ns_buffer + 1 .. total_ns - 1.
    inline void ApplyIIR_CRRC1(const double* __restrict__ x, int total_ns, int buf_ns,
                               double tau, double gain, double* __restrict__ out) {
      if (tau <= 0.0) return;
      const double a = std::exp(-1.0 / tau);
      const double scale = gain * (TMath::Exp(1.0) / tau);
      double s0 = 0.0, s1 = 0.0;
      for (int jt = 1; jt < total_ns; jt++) {
        s1 = a * (s1 + s0);
        s0 = a * s0 + x[jt - 1];
        if (jt > buf_ns) {
          out[jt - buf_ns] += scale * s1;
        }
      }
    }

    inline void ApplyIIR_CRRC3(const double* __restrict__ x, int total_ns, int buf_ns,
                               double tau, double gain, double* __restrict__ out) {
      if (tau <= 0.0) return;
      const double a = std::exp(-3.0 / tau);
      const double scale = gain * (std::exp(3.0) / (tau * tau * tau));
      double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
      for (int jt = 1; jt < total_ns; jt++) {
        s3 = a * (s3 + 3.0 * s2 + 3.0 * s1 + s0);
        s2 = a * (s2 + 2.0 * s1 + s0);
        s1 = a * (s1 + s0);
        s0 = a * s0 + x[jt - 1];
        if (jt > buf_ns) {
          out[jt - buf_ns] += scale * s3;
        }
      }
    }

    // Exact O(N) IIR filter for 3rd-order Bessel-Thomson complex-pole shaper
    // (1 real pole + 2 complex-conjugate poles), normalized to unit peak at t = tau.
    inline void ApplyIIR_TORA_CC(const double* __restrict__ x, int total_ns, int buf_ns,
                                 double tau, double gain, double* __restrict__ out) {
      if (tau <= 0.0) return;
      constexpr double a1    = 1.8890977860;
      constexpr double b1    = 1.4959511070;
      constexpr double w1    = 1.4271889108;
      constexpr double norm1 = 12.1594201489;
      constexpr double D1    = (a1 - b1) * (a1 - b1) + w1 * w1;
      const double K  = gain * (norm1 / D1);
      const double dw = (a1 - b1) / w1;
      const double a  = a1 / tau;
      const double b  = b1 / tau;
      const double w  = w1 / tau;
      const double ea = std::exp(-a);
      const double eb = std::exp(-b);
      const double cw = std::cos(w);
      const double sw = std::sin(w);
      double r = 0.0, uc = 0.0, us = 0.0;
      for (int jt = 1; jt < total_ns; jt++) {
        r = ea * r;
        const double uc_n = eb * (uc * cw - us * sw);
        const double us_n = eb * (uc * sw + us * cw);
        uc = uc_n;
        us = us_n;
        if (jt > buf_ns) {
          out[jt - buf_ns] += K * (r - uc + dw * us);
        }
        const double xt = x[jt - 1];
        r  += xt;
        uc += xt;
      }
    }

    inline void ApplyIIR_TigerT(const double* __restrict__ x, int total_ns, int buf_ns,
                                double scale, double* __restrict__ out) {
      const double a1 = std::exp(-1.0 / 3.0);
      const double a2 = std::exp(-1.0 / 20.0);
      const double a3 = std::exp(-1.0 / 100.0);
      const double c1 = scale * (2000.0 * 0.00181928);
      const double c2 = scale * (-2000.0 * 0.0147059);
      const double c3 = scale * (2000.0 * 0.0128866);
      double e1 = 0.0, e2 = 0.0, e3 = 0.0;
      for (int jt = 12; jt < total_ns; jt++) {
        const double xt = x[jt - 12];
        e1 = a1 * (e1 + xt);
        e2 = a2 * (e2 + xt);
        e3 = a3 * (e3 + xt);
        if (jt > buf_ns) {
          out[jt - buf_ns] += c1 * e1 + c2 * e2 + c3 * e3;
        }
      }
    }

    inline void ApplyIIR_TigerE(const double* __restrict__ x, int total_ns, int buf_ns,
                                double scale, double* __restrict__ out) {
      const double b1 = std::exp(-0.0385647);
      const double b2 = std::exp(-0.0114353);
      const double g  = scale * 0.000627357;
      double p1 = 0.0, q1 = 0.0;
      double p2 = 0.0, q2 = 0.0;
      for (int jt = 7; jt < total_ns; jt++) {
        const double xe = x[jt - 7];
        p1 = b1 * (p1 + xe);
        q1 = b1 * q1 + p1;
        p2 = b2 * (p2 + xe);
        q2 = b2 * q2 + p2;
        if (jt > buf_ns) {
          out[jt - buf_ns] += g * (1358.7 * (q1 + q2) + 100164.0 * (p1 - p2));
        }
      }
    }

    inline void ApplyIIR_TigerET(const double* __restrict__ x, int total_ns, int buf_ns,
                                 double* __restrict__ out_T, double* __restrict__ out_E) {
      ApplyIIR_TigerT(x, total_ns, buf_ns, 1.0, out_T);
      ApplyIIR_TigerE(x, total_ns, buf_ns, 1.0, out_E);
    }

    // RAII POSIX advisory file lock for process-safe cache updates during parallel scans
    class ScopedFileLock {
    public:
      explicit ScopedFileLock(const std::string& lock_path) : fd_(-1) {
        fd_ = ::open(lock_path.c_str(), O_CREAT | O_RDWR, 0666);
        if (fd_ >= 0) {
          ::flock(fd_, LOCK_EX);
        }
      }
      ~ScopedFileLock() {
        if (fd_ >= 0) {
          ::flock(fd_, LOCK_UN);
          ::close(fd_);
        }
      }
      ScopedFileLock(const ScopedFileLock&) = delete;
      ScopedFileLock& operator=(const ScopedFileLock&) = delete;
    private:
      int fd_;
    };

    struct NoiseCacheRow {
      int         version          = kNoiseCacheVersion;
      std::string asic             = "TORA";
      int         shaper_order     = 3;
      double      tau_ns           = 0.0;
      int         fft_active       = 0;
      double      fft_fmin_hz      = 0.0;
      double      fft_fmax_hz      = 0.0;
      int         win_ns           = 0;
      int         buf_ns           = 0;
      double      slope_analytical = 0.0;
      double      slope_used       = 0.0;
      double      slope_aux        = 0.0; // TIGER T-branch slope (0 for APV/TORA)
      double      mc_rel_diff_pct  = 0.0;
    };

    std::string AsicCodeToName(int elec) {
      if (elec == 0) return "APV";
      if (elec == 1) return "TIGER";
      if (elec == 2) return "TORA";
      return "UNKNOWN";
    }

    std::string GetNoiseCachePath() {
      const char* base = std::getenv("PARSIFAL");
      if (!base || base[0] == '\0') base = std::getenv("PARSIFAL_home");
      if (base && base[0] != '\0') {
        return std::string(base) + "/src/Electronics/noise_calib.txt";
      }
      return "src/Electronics/noise_calib.txt";
    }

    bool ApproxEqual(double a, double b) {
      const double scale = std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
      return std::fabs(a - b) <= 1e-5 * scale;
    }

    bool SameCacheKey(const NoiseCacheRow& a, const NoiseCacheRow& b) {
      return a.version == b.version &&
             a.asic == b.asic &&
             a.shaper_order == b.shaper_order &&
             ApproxEqual(a.tau_ns, b.tau_ns) &&
             a.fft_active == b.fft_active &&
             ApproxEqual(a.fft_fmin_hz, b.fft_fmin_hz) &&
             ApproxEqual(a.fft_fmax_hz, b.fft_fmax_hz) &&
             a.win_ns == b.win_ns &&
             a.buf_ns == b.buf_ns;
    }

    std::vector<NoiseCacheRow> ReadNoiseCache(const std::string& path) {
      std::vector<NoiseCacheRow> rows;
      std::ifstream fin(path);
      if (!fin.is_open()) return rows;
      std::string line;
      while (std::getline(fin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        NoiseCacheRow r;
        if (iss >> r.version >> r.asic >> r.shaper_order >> r.tau_ns >> r.fft_active
                >> r.fft_fmin_hz >> r.fft_fmax_hz >> r.win_ns >> r.buf_ns
                >> r.slope_analytical >> r.slope_used >> r.slope_aux >> r.mc_rel_diff_pct) {
          rows.push_back(r);
        }
      }
      return rows;
    }

    void WriteNoiseCache(const std::string& path,
                         const std::vector<NoiseCacheRow>& rows) {
      std::error_code ec;
      std::filesystem::path p(path);
      if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path(), ec);
      }
      const std::string tmp_path = path + ".tmp." + std::to_string(::getpid());
      std::ofstream fout(tmp_path, std::ios::out | std::ios::trunc);
      if (!fout.is_open()) return;
      fout << "# PARSIFAL Unified Gaussian White-Noise Calibration Cache (APV, TIGER, TORA)\n"
           << "# Columns: version asic shaper_order tau_ns fft_active fft_fmin_hz fft_fmax_hz "
           << "n_ns n_ns_buffer slope_analytical slope_used slope_aux mc_rel_diff_pct\n";
      fout << std::fixed;
      for (const auto& r : rows) {
        fout << r.version << "  "
             << std::left << std::setw(5) << r.asic << std::right << "  "
             << r.shaper_order << "  "
             << std::setw(10) << std::setprecision(6) << r.tau_ns << "  "
             << r.fft_active << "  "
             << std::setprecision(6) << r.fft_fmin_hz << "  "
             << std::setprecision(6) << r.fft_fmax_hz << "  "
             << r.win_ns << "  "
             << r.buf_ns << "  "
             << std::setw(10) << std::setprecision(6) << r.slope_analytical << "  "
             << std::setw(10) << std::setprecision(6) << r.slope_used << "  "
             << std::setw(10) << std::setprecision(6) << r.slope_aux << "  "
             << std::setprecision(3) << r.mc_rel_diff_pct << "\n";
      }
      fout.close();
      std::rename(tmp_path.c_str(), path.c_str());
    }

    // Chan's parallel Welford merge for deterministic variance accumulation
    void MergeWelford(uint64_t& n_a, double& mean_a, double& m2_a,
                      uint64_t n_b, double mean_b, double m2_b) {
      if (n_b == 0) return;
      if (n_a == 0) {
        n_a = n_b;
        mean_a = mean_b;
        m2_a = m2_b;
        return;
      }
      const uint64_t n_tot = n_a + n_b;
      const double delta = mean_b - mean_a;
      const double dn_a = static_cast<double>(n_a);
      const double dn_b = static_cast<double>(n_b);
      const double dn_t = static_cast<double>(n_tot);
      mean_a += delta * (dn_b / dn_t);
      m2_a += m2_b + delta * delta * (dn_a * dn_b / dn_t);
      n_a = n_tot;
    }
  } // anonymous namespace

  Readout::Readout(int setup, int electronics, Geometry *geo):
    PrintInfo(true),
    PrintNTuple(true),
    Setup(setup),
    Electronics(electronics),
    geometry(geo)
  {
    r = new TRandom3(SEED ? SEED + 404 : 0);
    r_sat.Seed(SEED ? (static_cast<uint64_t>(SEED) + 707ULL)
                    : (static_cast<uint64_t>(r->Integer(UINT32_MAX)) + 1ULL));
    sigma_noise_fC = 2.0; // 2.0 fC
    threshold_fC   = 2.0; // 2.0 fC
    mmdaq_ped      = 1.0;
    mmdaq_thr_factor = 0.8;
    thrT_TIGER     = 10;  // mV
    thrE_TIGER     = 10;  // mV
    TIGER_Get_Maximum = false;

    gain_TORA      = 12.7; // mV/fC
    tau_TORA       = 50.0; // ns
    thrRise_TORA   = 10;   // mV
    thrTrail_TORA  = 0;    // mV
    tora_shaper_pos_area_ns = 0.0;

    IT_Lenght          = 170; // ns
    IT_amplitude       = 0.00588; // fC/ns = 1/IT_Length
    IT_ratio_fast_slow = 0.85; // 85% of the signal comes from ions and 15% from electrons
    Set_IonTailLength(IT_Lenght);

    FFT_fmin = 0;
    FFT_fmax = 1e9;

    Initialize();

    if(Get_PrintInfo()){
      cout<<"----    Readout    ----"<<endl;
      cout<<"Readout configuration : "<<Get_Setup()<<endl;
      cout<<"Readout electronics   : "<<Get_Electronics()<<endl;
      cout<<"----------------------"<<endl; 
    }
  };

  Readout::~Readout(){
    delete r;
    delete fft_r2c_plan;
    delete fft_c2r_plan;
    for(auto* ch : channel) delete ch;
    channel.clear();
    if(Get_Electronics()==0){
      delete cap_probability_1;
      delete cap_probability_2;
      delete cap_time_1;
      delete cap_time_2;
      delete cap_charge_1;
      delete cap_charge_2;
      delete r_cap;
    }
  };

  void Readout::Set_IonTailLength(double io){
    IT_Lenght = io;
    IT_amplitude = (io > 0.0) ? (1.0 / IT_Lenght) : 0.0;
    it_exp_weights.clear();
    if(io > 0.0){
      const int k_max = std::min(n_ns, std::max(1, static_cast<int>(6.0 * io + 1.0)));
      it_exp_weights.resize(k_max);
      double sum = 0.0;
      for(int k = 0; k < k_max; k++){
        it_exp_weights[k] = std::exp(-static_cast<double>(k) / io);
        sum += it_exp_weights[k];
      }
      if(sum > 0.0){
        for(double& w : it_exp_weights) w /= sum;
      }
    }
  }

  void Readout::Apply_Ion_Tail(double* arr, int len) const {
    if(NO_Ion_Tail || len <= 0) return;
    const int mode = Get_Effective_Ion_Tail_Mode();
    if(mode != 2 && IT_Lenght <= 0.0) return;
    const double ele_w = 1.0 - IT_ratio_fast_slow;
    std::vector<double> x_copy(arr + 1, arr + 1 + len);
    if(mode == 2){
      // Exact O(N) Box + Exponential ion tail: flat plateau [0, L_box-1] followed by
      // continuous exponential decay exp(-(k - L_box + 1) / tau_tail) for K_exp bins.
      const int L_box = std::max(0, static_cast<int>(std::lround(Ion_Tail_Box_ns)));
      const double tau_tail = (Ion_Tail_Exp_ns > 0.0) ? Ion_Tail_Exp_ns : IT_Lenght;
      if(L_box <= 0 && tau_tail <= 0.0) return;
      const int K_exp = (tau_tail > 0.0)
          ? std::min(std::max(1, len - L_box), std::max(1, static_cast<int>(6.0 * tau_tail + 1.0)))
          : 0;
      const double a  = (K_exp > 0) ? std::exp(-1.0 / tau_tail) : 0.0;
      const double aK1 = (K_exp > 0) ? std::exp(-static_cast<double>(K_exp + 1) / tau_tail) : 0.0;
      const double exp_sum = (K_exp > 0)
          ? (a * (1.0 - std::exp(-static_cast<double>(K_exp) / tau_tail)) / (1.0 - a))
          : 0.0;
      const double norm_sum = static_cast<double>(L_box) + exp_sum;
      if(norm_sum <= 0.0) return;
      const double ion_scale = IT_ratio_fast_slow / norm_sum;
      double b_acc = 0.0;
      double e_acc = 0.0;
      for(int t = 1; t <= len; t++){
        const double xt = x_copy[t - 1];
        if(L_box > 0){
          const double x_box_old = (t > L_box) ? x_copy[t - 1 - L_box] : 0.0;
          b_acc += xt - x_box_old;
        }
        if(K_exp > 0){
          const double x_in  = (t > L_box) ? x_copy[t - 1 - L_box] : 0.0;
          const double x_out = (t > L_box + K_exp) ? x_copy[t - 1 - L_box - K_exp] : 0.0;
          e_acc = a * (e_acc + x_in) - aK1 * x_out;
        }
        arr[t] = ele_w * xt + ion_scale * (b_acc + e_acc);
      }
    } else if(mode == 1 && !it_exp_weights.empty()){
      const int K = static_cast<int>(it_exp_weights.size());
      const double a  = std::exp(-1.0 / IT_Lenght);
      const double aK = std::exp(-static_cast<double>(K) / IT_Lenght);
      const double ion_scale = IT_ratio_fast_slow * it_exp_weights[0];
      double e_acc = 0.0;
      for(int t = 1; t <= len; t++){
        const double xt    = x_copy[t - 1];
        const double x_old = (t > K) ? x_copy[t - 1 - K] : 0.0;
        e_acc = a * e_acc + xt - aK * x_old;
        arr[t] = ele_w * xt + ion_scale * e_acc;
      }
    } else {
      const int L = std::max(1, static_cast<int>(std::ceil(IT_Lenght)));
      const double ion_scale = IT_ratio_fast_slow * IT_amplitude;
      double b_acc = 0.0;
      for(int t = 1; t <= len; t++){
        const double xt    = x_copy[t - 1];
        const double x_old = (t > L) ? x_copy[t - 1 - L] : 0.0;
        b_acc += xt - x_old;
        arr[t] = ele_w * xt + ion_scale * b_acc;
      }
    }
  }

  void Readout::Set_Noise_fC(double io){
    sigma_noise_fC=io;
    //Configure the noise level
    //
    //Noise amplitude in noise 1/f
    if(noise_1_over_f){
      if(Get_Electronics()==0) noise_amplitude = sigma_noise_fC/16.47; //APV
      if(Get_Electronics()==1) noise_amplitude = sigma_noise_fC/21.91; //TIGER E-branch
      //if(Get_Electronics()==1) noise_amplitude = sigma_noise_fC/17.36; //TIGER T-branch
      }
    //White noise
    if(white_noise){
      if(Get_Electronics()==0){
        //float slope = 156.375-15844.1/(tau_APV+111.638); //tau_APV = shaping time 
        //float slope = 176.6-21539.47/(tau_APV+133.3); //tau_APV = shaping time
        //noise_amplitude = sigma_noise_fC/slope; // APV: STD sigma noise = slope * max amplitude input noise current
        //2025.08.28
        //float slope = 35.31;
        //2025.10.15
        float slope = 44.14;
        noise_amplitude = sqrt(pow(sigma_noise_fC,2) + pow(e_noise_amplitude_APV,2)) / slope;
      }
      if(Get_Electronics()==1){
        //(noise_amplitude = 0.005; // TIGER: E-branch
        //float slope = 76.75;
        //2025.08.28
        //float slope = 27.73;
        //2025.10.15
        float slope = 43.48;
        noise_amplitude = sqrt(pow(sigma_noise_fC,2) + pow(e_noise_amplitude_TIGER,2)) / slope;
      }
      if(Get_Electronics()==2){
        // Fallback analytical slope before Update_param_TORA() completes full cached calibration + MC validation
        const int total_ns = n_ns + n_ns_buffer;
        double sum_h2 = 0.0;
        for(int dt = 1; dt < total_ns; dt++){
          const double h = TORA_Shaper_CC
              ? TORA_shaper_cc_unit(dt)
              : ((TORA_shaper_order == 3) ? TORA_shaper_3ord_unit(dt) : TORA_shaper_unit(dt));
          sum_h2 += h * h;
        }
        const double slope = (sum_h2 > 0.0) ? std::sqrt(sum_h2) : 1.0;
        const double sigma_tot = std::sqrt(sigma_noise_fC * sigma_noise_fC +
                                           e_noise_amplitude_TORA * e_noise_amplitude_TORA);
        noise_amplitude = static_cast<float>(sigma_tot / slope);
      }
    }
  };

  void Readout::Set_TIGER_thr_E(double io){
    thrE_TIGER = io * gain_TIGER;
    const double sigma_mV   = TIGER_Thr_Sigma_fC * gain_TIGER;
    const double min_thr_mV = 0.1 * gain_TIGER;
    for(size_t i = 0; i < channel.size(); i++){
      if(sigma_mV > 0.0){
        // Deterministic per-channel E-branch threshold dispersion (always non-zero seed)
        const UInt_t ch_seed = (SEED ? (static_cast<UInt_t>(SEED) + 800000u) : 800000u)
            + static_cast<UInt_t>(channel[i]->Get_Type()) * 10000u
            + static_cast<UInt_t>(channel[i]->Get_ChannelID()) + 1u;
        TRandom3 r_thr(ch_seed);
        const double v = std::max(min_thr_mV, static_cast<double>(thrE_TIGER) + r_thr.Gaus(0.0, sigma_mV));
        channel[i]->Set_V_thr_E(static_cast<float>(v));
      } else {
        channel[i]->Set_V_thr_E(thrE_TIGER);
      }
    }
  }

  void Readout::Set_TIGER_thr_T(double io){
    thrT_TIGER = io * gain_TIGER;
    const double sigma_mV   = TIGER_Thr_Sigma_fC * gain_TIGER;
    const double min_thr_mV = 0.1 * gain_TIGER;
    for(size_t i = 0; i < channel.size(); i++){
      if(sigma_mV > 0.0){
        // Deterministic per-channel T-branch threshold dispersion (independent of E-branch)
        const UInt_t ch_seed = (SEED ? (static_cast<UInt_t>(SEED) + 900000u) : 900000u)
            + static_cast<UInt_t>(channel[i]->Get_Type()) * 10000u
            + static_cast<UInt_t>(channel[i]->Get_ChannelID()) + 1u;
        TRandom3 r_thr(ch_seed);
        const double v = std::max(min_thr_mV, static_cast<double>(thrT_TIGER) + r_thr.Gaus(0.0, sigma_mV));
        channel[i]->Set_V_thr_T(static_cast<float>(v));
      } else {
        channel[i]->Set_V_thr_T(thrT_TIGER);
      }
    }
  }
  
  void Readout::Initialize(){
    //Create the channels
    if(Get_Setup()==0 || Get_Setup()==1){
      //cout<<"Init readout"<<endl;
      channel.reserve(geometry->Get_NumberOfStrip1()+geometry->Get_NumberOfStrip2());
      //Strip 1D and 2D case
      for(int ich=0;ich<geometry->Get_NumberOfStrip1();ich++){
        int type=Xview; // X view
        double posX = (ich-0.5*geometry->Get_NumberOfStrip1())*geometry->Get_Pitch1();
        Position *pos = new Position(posX,0,0,0);
        ElectronicChannel* ch = new ElectronicChannel(type,ich,*pos,geometry->Get_Pitch1());
        if(!NO_Readout) channel.push_back(ch);
        delete pos;
      }
      for(int ich=0;ich<geometry->Get_NumberOfStrip2();ich++){
        int type=Yview; // Y view
        double posY = (ich-0.5*geometry->Get_NumberOfStrip2())*geometry->Get_Pitch2();
        Position *pos = new Position(0,posY,0,0);
        ElectronicChannel* ch = new ElectronicChannel(type,ich+geometry->Get_NumberOfStrip1(),*pos,geometry->Get_Pitch2());
        if(!NO_Readout) channel.push_back(ch);
        delete pos;
      }
    }
    else if(Get_Setup()==2){
      channel.reserve(geometry->Get_NumberOfStrip1()+geometry->Get_NumberOfStrip2());
      //Strip 1D
      for(int ich=0;ich<geometry->Get_NumberOfStrip1();ich++){
        int type=Phiview;
        double posPhi = (ich+0.5)/(double)(geometry->Get_NumberOfStrip1())*(TMath::Pi()*2);
        Position *pos = new Position(9, posPhi,0);
        ElectronicChannel* ch = new ElectronicChannel(type,ich,*pos,geometry->Get_Pitch1()); //forse invece di Get_Pitch metterei Pitch_Phi
        if(!NO_Readout) channel.push_back(ch);
        delete pos;
      }
    }
    else{
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      cout<<"<>-<>        Readout        <>-<>"<<endl;
      cout<<"<>-<>  Check the setup ID   <>-<>"<<endl;
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
    }
    // Set electronics on channels and threshold
    for(size_t ich=0;ich<channel.size();ich++){
      channel.at(ich)->Set_Electronics(Get_Electronics());     
      channel.at(ich)->Set_V_thr_T(thrT_TIGER);
      channel.at(ich)->Set_V_thr_E(thrE_TIGER);  
    }
    // init
    if(Get_Electronics()==0){
      Initialize_APV();
    }
    if(Get_Electronics()==1){
      for(size_t ich=0;ich<channel.size();ich++){
        channel.at(ich)->Set_V_thr_T(thrT_TIGER);
        channel.at(ich)->Set_V_thr_E(thrE_TIGER);      
      }
      Initialize_TIGER();
    }
    if(Get_Electronics()==2){
      for(size_t ich=0;ich<channel.size();ich++){
        channel.at(ich)->Set_V_thr_T(thrRise_TORA);   
      }
      Initialize_TORA();
    }

    return;
  }

  vector<ElectronicChannel*> Readout::Read(){
    if(NO_Readout) return channel;
    Simulate_Electronics();
    return channel;
  }

  vector<ElectronicChannel*> Readout::Read(vector<Secondary*> electron){
    //da rimuovere, non si usa piu
    if(NO_Readout) return channel;
    if(electron.empty()) return channel;   
    Define_ChannelID(electron);
    Integrate_Charge();
    //resisto->Resist();
    Simulate_Electronics();
    return channel;
  };

  void Readout::Integrate_Charge(){
    const size_t n_ch = channel.size();
    #pragma omp parallel for
    for(size_t ich = 0; ich < n_ch; ich++){
      Waveform* h_raw = channel[ich]->Get_Histo_raw();
      if(h_raw->GetMaximum() == 0) continue;
      const double* raw = h_raw->GetArray();
      double* tot = channel[ich]->Get_Histo_tot()->GetArray();
      double integral = 0;
      for(int it = 1; it <= n_ns; it++) {
        integral += raw[it];
        tot[it] = integral;
      }
    }
    return;
  }

  int Readout::Define_View(){
    if(Get_Setup()==0 || Get_Setup()==1){ // Strips 1D and 2D case
      double charge_sharing = geometry->Get_ChargeSharing();
      if(charge_sharing/(1+charge_sharing) < r->Uniform(0,1)) return Xview;
      else return Yview;
    }
    else if(Get_Setup()==2){
      return Phiview;
    }
    return -1;
  };
  
  void Readout::Define_ChannelID(vector<Secondary*> electron){
    if(electron.empty()) return;
    // Associate electrons to the matching readout strip
    for(size_t iele=0;iele<electron.size();iele++){
      int view_ele = Define_View();
      int ch_id = Get_ChannelID(view_ele,electron.at(iele));
      electron.at(iele)->Set_ElectronicChannel(ch_id);
    }	
    return;	
  };

  void Readout::Induce_on_channel(int type, double position, double time, int weight){
    if(channel.empty()) return;
    const int n_sub = Get_Effective_SubStrip_Bins();
    auto compute_sub_bin = [n_sub](double dx, double pitch_val) -> int {
      if(n_sub <= 1 || pitch_val <= 0.0) return 0;
      const int idx = static_cast<int>(std::floor((dx / pitch_val + 0.5) * n_sub));
      return std::clamp(idx, 0, n_sub - 1);
    };

    if(Get_Setup()==0 || Get_Setup()==1){
      if(type==Xview){
        const double pitch1 = geometry->Get_Pitch1();
        const int n1 = geometry->Get_NumberOfStrip1();
        if(pitch1 > 0.0 && n1 > 0){
          const int ich = static_cast<int>(std::floor(position / pitch1 + 0.5 * n1 + 0.5));
          if(ich >= 0 && ich < n1 && static_cast<size_t>(ich) < channel.size() &&
             channel[ich]->Get_Type() == Xview){
            const double dx = position - channel[ich]->Get_Position().Get_X();
            if(std::abs(dx) < 0.5 * pitch1){
              const int sub = compute_sub_bin(dx, pitch1);
              // Deposit delta charge here; ion-tail convolution commutes with Resistive::Resist()
              channel[ich]->Fill_Time_Sub(sub, n_sub, time, static_cast<double>(weight));
              channel[ich]->Add_electrons(weight);
              return;
            }
          }
        }
        cout<<"Electron X outside the readout -> x: "<<position<<" type: "<<type<<endl;
      }
      else if(type==Yview){
        const double pitch2 = geometry->Get_Pitch2();
        const int n1 = geometry->Get_NumberOfStrip1();
        const int n2 = geometry->Get_NumberOfStrip2();
        if(pitch2 > 0.0 && n2 > 0){
          const int iy  = static_cast<int>(std::floor(position / pitch2 + 0.5 * n2 + 0.5));
          const int ich = n1 + iy;
          if(iy >= 0 && iy < n2 && static_cast<size_t>(ich) < channel.size() &&
             channel[ich]->Get_Type() == Yview){
            const double dy = position - channel[ich]->Get_Position().Get_Y();
            if(std::abs(dy) < 0.5 * pitch2){
              const int sub = compute_sub_bin(dy, pitch2);
              // Deposit delta charge here; ion-tail convolution commutes with Resistive::Resist()
              channel[ich]->Fill_Time_Sub(sub, n_sub, time, static_cast<double>(weight));
              channel[ich]->Add_electrons(weight);
              return;
            }
          }
        }
        cout<<"Electron Y outside the readout -> y: "<<position<<" type: "<<type<<endl;
      }
    }
    else if(Get_Setup()==2 && type==Phiview){
      for(size_t ich=0;ich<channel.size();ich++){
        if(type==channel.at(ich)->Get_Type()){
          double Phi_Pitch = abs(channel.at(1)->Get_Position().Get_Phi()-channel.at(0)->Get_Position().Get_Phi());
          const double dphi = position - channel.at(ich)->Get_Position().Get_Phi();
          if(std::abs(dphi) < 0.5 * Phi_Pitch){
            const int sub = compute_sub_bin(dphi, Phi_Pitch);
            channel.at(ich)->Fill_Time_Sub(sub, n_sub, time, weight);
            channel.at(ich)->Add_electrons(weight);
            return;
          }
        }
      }
      cout<<"Electron Phi outside the readout -> Phi: "<<position<<" type: "<<type<<endl;
    }
    return;
  };


  int Readout::Get_ChannelID(int type, Secondary* ele){
    float electron_weight = 1;
    if(!NO_Ion_Tail) electron_weight = 1-IT_ratio_fast_slow;
    
    if(channel.empty()) return -1;
    const double t_ele = ele->Get_PositionFinal().Get_T();
    for(size_t ich=0;ich<channel.size();ich++){
      if(type==channel.at(ich)->Get_Type() && type==Xview){
        if(abs(ele->Get_PositionFinal().Get_X()-channel.at(ich)->Get_Position().Get_X())<0.5*geometry->Get_Pitch1()){
          // Ion tail induction
          if(!NO_Ion_Tail){
            for(int itime_ion=t_ele;itime_ion<t_ele+IT_Lenght;itime_ion++){
              if(itime_ion<n_ns){
                channel.at(ich)->Fill_Time(itime_ion,IT_amplitude*IT_ratio_fast_slow);
              }
            }
          }
          // Electron induction
          channel.at(ich)->Fill_Time(t_ele,electron_weight);
          channel.at(ich)->Add_electrons(1);
          return static_cast<int>(ich);
        }
      }
      if(type==channel.at(ich)->Get_Type() && type==Yview){
        if(abs(ele->Get_PositionFinal().Get_Y()-channel.at(ich)->Get_Position().Get_Y())<0.5*geometry->Get_Pitch2()){
          if(!NO_Ion_Tail){
            for(int itime_ion=t_ele;itime_ion<t_ele+IT_Lenght;itime_ion++){
              if(itime_ion<n_ns){
                channel.at(ich)->Fill_Time(itime_ion,IT_amplitude*IT_ratio_fast_slow);
              }
            }
          }
          channel.at(ich)->Fill_Time(t_ele,electron_weight);
          channel.at(ich)->Add_electrons(1);
          return static_cast<int>(ich);
        }
      }
      if(type==channel.at(ich)->Get_Type() && type==Phiview){
        double Phi_Pitch = abs(channel.at(1)->Get_Position().Get_Phi()-channel.at(0)->Get_Position().Get_Phi());
        if(abs(ele->Get_PositionFinal().Get_Phi()-channel.at(ich)->Get_Position().Get_Phi())<0.5*Phi_Pitch){
          channel.at(ich)->Fill_Time(t_ele,1);
          channel.at(ich)->Add_electrons(1);
          return static_cast<int>(ich);
        }
      }
    }
    return -1;
  };
  
  void Readout::Simulate_Electronics(){
    Injection_External_Signal();
    // Sample per-channel saturation ceilings (and TIGER threshold spread) once per event
    // before Apply_FE_Coupling() so CSA virtual-ground collapse and ADC clipping share identical per-strip ceilings.
    Sample_Channel_Params();
    // Unified R3 + R4 front-end circuit ODE: coupled Maxwell strip capacitance + CSA (R_in, C_in)
    if(Enable_FE_Coupling){
      Apply_FE_Coupling();
    }
    // Snapshot zero-signal channels before injecting noise for read-only in-situ ENC monitoring (all ASICs)
    std::vector<uint8_t> empty_ch;
    const bool monitor_ready = !NO_Noise && (Get_Electronics() == 0 || Get_Electronics() == 1 ||
                                             (Get_Electronics() == 2 && gain_TORA > 0.0));
    if(monitor_ready){
      const size_t n_ch = channel.size();
      const int total_ns = n_ns + n_ns_buffer;
      empty_ch.assign(n_ch, 1);
      for(size_t ich = 0; ich < n_ch; ich++){
        const double* cur_buf = channel[ich]->Get_Histo_cur_buffer()->GetArray();
        for(int it = 1; it <= total_ns; it++){
          if(cur_buf[it] != 0.0){
            empty_ch[ich] = 0;
            break;
          }
        }
      }
    }
    Background();
    Filtering();
    Integration();
    if(!empty_ch.empty()){
      Accumulate_InSitu_Noise(empty_ch);
    }
    Extract_Charge_Time();
    if(monitor_ready){
      Accumulate_Noise_Hits(empty_ch);
    }
    //if(Get_Electronics()==0) Simulate_APV();
    //if(Get_Electronics()==1) Simulate_TIGER();
    //if(Get_Electronics()==2) Simulate_TORA();

    //Analysis
    Measure_Signal_Lenght();
    return;
  }
  
  void Readout::Simulate_APV(){
    bool print_here = 0;
    if(channel.empty()) return;
    //Background_APV();
    if(print_here) cout<<"Background"<<endl;
    Background();
    //Integration_APV();
    if(print_here) cout<<"Integration"<<endl;
    Integration();
    //Capacitive_Induction();
    if(print_here) cout<<"Extraction"<<endl;
    Extract_Charge_Time();
    if(print_here) cout<<"Stop SimulationExtract_Charge_Time"<<endl;
    return;
  };

  void Readout::Simulate_TIGER(){
    if(channel.empty()) return;
    //Background_TIGER();
    Background();
    //Integration_TIGER();
    Integration();
    //Capacitive_Induction();
    Extract_Charge_Time();
    return;
  };

    void Readout::Simulate_TORA(){
    if(channel.empty()) return;
    //Background_TORA();
    Background();
    //Integration_TORA();
    Integration();
    //Capacitive_Induction();
    Extract_Charge_Time();
    return;
  };

  void Readout::Initialize_APV(){
    // Experimentally measured capacitive induction parametrizations
    r_cap = new TRandom3(SEED ? SEED + 405 : 0);
    cap_probability_1 = new TF1("cap_probability_1","pol4", 0, 1800); 
    cap_probability_2 = new TF1("cap_probability_2","expo(0)+expo(2)", 0, 1800); 
    cap_probability_1->SetParameters(-9.428,0.1063,-0.0002091,2.015e-07,-5.479e-11);
    cap_probability_2->SetParameters(2.6668,-0.00047385,4.73604,-0.00946892);
    cap_time_1 = new TF1("cap_time_1","pol3", 0, 1800); 
    cap_time_2 = new TF1("cap_time_2","pol3", 0, 1800); 
    cap_time_1->SetParameters(5.708,0.04036,-3.24e-05,6.657e-09);
    cap_time_2->SetParameters(13.47,0.006266,2.068e-05,-1.153e-08);
    cap_charge_1 = new TF1("cap_charge_1","expo(0)+expo(2)+expo(4)", 0, 1800); 
    cap_charge_2 = new TF1("cap_charge_2","expo(0)+expo(2)+expo(4)", 0, 1800); 
    cap_charge_1->SetParameters(1.363,0.0005104,3.386,-0.002523,8.683,-0.02639);
    cap_charge_2->SetParameters(1.957,-0.0003587,3.417,-0.003275,9.875,-0.03142);
    return;
  }

  void Readout::Initialize_TIGER(){
    for(size_t ich=0;ich<channel.size();ich++){
      channel.at(ich)->Get_Histo_tiger_T()->Reset();
      channel.at(ich)->Get_Histo_tiger_E()->Reset();
    }
    return;
  }

  void Readout::Initialize_TORA(){
    for(size_t ich=0;ich<channel.size();ich++){
      channel.at(ich)->Get_Histo_int_tora()->Reset();
      channel.at(ich)->Set_Gain_TORA(gain_TORA);
    }
    return;
  }

  void Readout::Update_param_TORA(){
    gain_TORA  =  Get_gain_TORA();     
    thrRise_TORA  =  Get_thrRise_TORA();
    thrTrail_TORA  =  Get_thrTrail_TORA();
    Set_TORA_thr_rise_mV(thrRise_TORA);
    Set_TORA_thr_trail_mV(thrTrail_TORA);

    for(size_t ich=0;ich<channel.size();ich++){
      channel.at(ich)->Set_Gain_TORA(gain_TORA);
    }

    // Precompute positive-lobe unit-impulse area [ns] for ballistic linear-ToT charge reconstruction
    tora_shaper_pos_area_ns = 0.0;
    if(Get_Electronics() == 2 && tau_TORA > 0.0){
      const int total_ns = n_ns + n_ns_buffer;
      for(int dt = 1; dt < total_ns; dt++){
        const double h = TORA_Shaper_CC
            ? TORA_shaper_cc_unit(dt)
            : ((TORA_shaper_order == 3) ? TORA_shaper_3ord_unit(dt) : TORA_shaper_unit(dt));
        if(h > 0.0) tora_shaper_pos_area_ns += h;
        else if(dt > tau_TORA) break;
      }
    }

    Finalize_Noise_Config();
  }

  void Readout::Finalize_Noise_Config(){
    noise_report = NoiseReport{};
    noise_report.electronics = Get_Electronics();
    if(NO_Noise) return;

    if(Use_Gaussian_Noise()){
      Calibrate_And_Validate_Noise();
      return;
    }

    // Legacy sinusoidal noise mode (default for APV/TIGER): record metadata only without touching noise_amplitude
    const int elec = Get_Electronics();
    const bool fft_active = (!NO_FFT && !(FFT_fmin == 0.0 && FFT_fmax == 0.0));
    noise_report.gaussian_mode     = false;
    noise_report.calibrated        = false;
    noise_report.from_cache        = false;
    noise_report.fft_active        = fft_active;
    noise_report.fft_fmin_hz       = fft_active ? FFT_fmin : 0.0;
    noise_report.fft_fmax_hz       = fft_active ? FFT_fmax : 0.0;
    noise_report.white_noise_fC    = sigma_noise_fC;
    noise_report.noise_amp_applied = noise_amplitude;
    if(elec == 0){
      noise_report.shaper_order  = 1;
      noise_report.tau_ns        = tau_APV;
      noise_report.elec_noise_fC = e_noise_amplitude_APV;
      noise_report.slope_used    = 44.14;
    } else if(elec == 1){
      noise_report.shaper_order  = 0;
      noise_report.tau_ns        = 0.0;
      noise_report.elec_noise_fC = e_noise_amplitude_TIGER;
      noise_report.slope_used    = 43.48;
    }
    noise_report.target_total_fC = std::sqrt(sigma_noise_fC * sigma_noise_fC +
                                             noise_report.elec_noise_fC * noise_report.elec_noise_fC);
  }

  void Readout::Calibrate_And_Validate_Noise(){
    const int elec       = Get_Electronics();
    const int total_ns   = n_ns + n_ns_buffer;
    const int n_out_bins = total_ns - (n_ns_buffer + 1); // matches jt in [n_ns_buffer+1 .. total_ns-1]
    const bool fft_active = (!NO_FFT && !(FFT_fmin == 0.0 && FFT_fmax == 0.0));
    const double key_fmin = fft_active ? FFT_fmin : 0.0;
    const double key_fmax = fft_active ? FFT_fmax : 0.0;

    int order = 0;
    double tau_val = 0.0;
    double elec_noise = 0.0;
    const std::string asic_name = AsicCodeToName(elec);

    // Build exact unit-gain (fC/fC) shaper kernel(s) with the same 1e-6 truncation as Integration()
    auto compute_klen = [](const std::vector<double>& k) -> int {
      double k_max = 0.0;
      for(double v : k) k_max = std::max(k_max, std::fabs(v));
      if(k_max == 0.0) return 0;
      const double eps = 1e-6 * k_max;
      int last = 0;
      for(int dt = 0; dt < static_cast<int>(k.size()); dt++){
        if(std::fabs(k[dt]) > eps) last = dt;
      }
      return last + 1;
    };

    std::vector<double> h_unit(total_ns, 0.0);
    std::vector<double> h_aux;
    if(elec == 0){
      order      = APV_Series_Noise ? 11 : 1;
      tau_val    = tau_APV;
      elec_noise = e_noise_amplitude_APV;
      if(APV_Series_Noise){
        // Differentiated CSA series voltage noise kernel: h_ser[dt] = h[dt] - h[dt-1] (zero DC gain)
        h_unit[0] = 0.0;
        for(int dt = 1; dt < total_ns; dt++){
          h_unit[dt] = APV_shaper(dt) - APV_shaper(dt - 1);
        }
      } else {
        for(int dt = 0; dt < total_ns; dt++) h_unit[dt] = APV_shaper(dt);
      }
    } else if(elec == 1){
      order      = 0;
      tau_val    = 0.0;
      elec_noise = e_noise_amplitude_TIGER;
      h_aux.assign(total_ns, 0.0);
      for(int dt = 0; dt < total_ns; dt++){
        h_unit[dt] = E_branch(dt) / gain_TIGER;
        h_aux[dt]  = T_branch(dt) / gain_TIGER;
      }
    } else if(elec == 2){
      order      = TORA_Shaper_CC ? 30 : ((TORA_shaper_order == 3) ? 3 : 1);
      tau_val    = tau_TORA;
      elec_noise = e_noise_amplitude_TORA;
      for(int dt = 0; dt < total_ns; dt++){
        h_unit[dt] = TORA_Shaper_CC
            ? TORA_shaper_cc_unit(dt)
            : ((order == 3) ? TORA_shaper_3ord_unit(dt) : TORA_shaper_unit(dt));
      }
    } else {
      return;
    }

    const int klen = compute_klen(h_unit);
    const int klen_aux = h_aux.empty() ? 0 : compute_klen(h_aux);

    // Helper: exact finite-window analytical slope (no-FFT or Parseval DFT estimate with FFT)
    auto compute_analytical_slope = [&](const std::vector<double>& k, int kl) -> double {
      if(kl <= 0) return 0.0;
      if(!fft_active){
        std::vector<double> h2_cum(total_ns, 0.0);
        double acc = 0.0;
        for(int dt = 0; dt < total_ns; dt++){
          if(dt < kl) acc += k[dt] * k[dt];
          h2_cum[dt] = acc;
        }
        double mean_h2 = 0.0;
        for(int jt = n_ns_buffer + 1; jt < total_ns; jt++){
          mean_h2 += h2_cum[jt - 1];
        }
        mean_h2 /= static_cast<double>(n_out_bins);
        return (mean_h2 > 0.0) ? std::sqrt(mean_h2) : 0.0;
      }
      int nfft = total_ns;
      TVirtualFFT* fft_k = TVirtualFFT::FFT(1, &nfft, "R2C EX");
      std::vector<double> k_in(total_ns, 0.0);
      for(int dt = 0; dt < kl; dt++) k_in[dt] = k[dt];
      fft_k->SetPoints(k_in.data());
      fft_k->Transform();
      const int n_freq_bins = (total_ns / 2) + 1;
      std::vector<double> re_k(n_freq_bins), im_k(n_freq_bins);
      fft_k->GetPointsComplex(re_k.data(), im_k.data());
      delete fft_k;
      const double fs_hz = 1e9;
      double parseval_sum = 0.0;
      for(int fk = 0; fk < n_freq_bins; fk++){
        const double f_hz = static_cast<double>(fk) * fs_hz / total_ns;
        if(f_hz < key_fmin || f_hz > key_fmax) continue;
        const double mag2 = re_k[fk] * re_k[fk] + im_k[fk] * im_k[fk];
        const double weight = (fk == 0 || (total_ns % 2 == 0 && fk == n_freq_bins - 1)) ? 1.0 : 2.0;
        parseval_sum += weight * mag2;
      }
      const double mean_h2_fft = parseval_sum / static_cast<double>(total_ns);
      return (mean_h2_fft > 0.0) ? std::sqrt(mean_h2_fft) : 0.0;
    };

    double slope_analytical = compute_analytical_slope(h_unit, klen);
    if(slope_analytical <= 0.0) slope_analytical = 1.0;
    double slope_aux_analytical = h_aux.empty() ? 0.0 : compute_analytical_slope(h_aux, klen_aux);

    // Helper: deterministic toy-MC through Gaussian noise -> optional FFT -> exact O(N) IIR shaper
    // shaper_mode: 0=APV CR-RC1 (parallel), 10=APV CR-RC1 (differentiated series),
    //              1=TIGER E-branch (unit), 2=TIGER T-branch (unit), 3=TORA CR-RC1 (unit), 4=TORA CR-RC3 (unit), 5=TORA CC
    auto run_toy_mc_std = [&](int shaper_mode, double sigma_in, UInt_t seed_base, int n_traces) -> double {
      std::vector<std::vector<double>> traces(n_traces, std::vector<double>(total_ns, 0.0));
      #pragma omp parallel for
      for(int itoy = 0; itoy < n_traces; itoy++){
        TRandom3 r_toy(seed_base + static_cast<UInt_t>(itoy));
        double* tr = traces[itoy].data();
        if(shaper_mode == 10){
          double v_prev = r_toy.Gaus(0.0, sigma_in);
          for(int it = 0; it < total_ns; it++){
            const double v_cur = r_toy.Gaus(0.0, sigma_in);
            tr[it] = v_cur - v_prev;
            v_prev = v_cur;
          }
        } else {
          for(int it = 0; it < total_ns; it++){
            tr[it] = r_toy.Gaus(0.0, sigma_in);
          }
        }
      }

      if(fft_active){
        int nbin = total_ns;
        TVirtualFFT* fft_r2c = TVirtualFFT::FFT(1, &nbin, "R2C EX");
        TVirtualFFT* fft_c2r = TVirtualFFT::FFT(1, &nbin, "C2R EX");
        const int n_freq_bins = (nbin / 2) + 1;
        std::vector<double> re_out(n_freq_bins);
        std::vector<double> im_out(n_freq_bins);
        std::vector<double> wf_raw(nbin);
        const double fs_hz = 1e9;
        for(int itoy = 0; itoy < n_traces; itoy++){
          fft_r2c->SetPoints(traces[itoy].data());
          fft_r2c->Transform();
          fft_r2c->GetPointsComplex(re_out.data(), im_out.data());
          for(int fk = 0; fk < n_freq_bins; fk++){
            const double f_hz = static_cast<double>(fk) * fs_hz / nbin;
            if(f_hz < key_fmin || f_hz > key_fmax){
              re_out[fk] = 0.0;
              im_out[fk] = 0.0;
            }
          }
          fft_c2r->SetPointsComplex(re_out.data(), im_out.data());
          fft_c2r->Transform();
          fft_c2r->GetPoints(wf_raw.data());
          for(int ii = 0; ii < nbin; ii++){
            traces[itoy][ii] = wf_raw[ii] / nbin;
          }
        }
        delete fft_r2c;
        delete fft_c2r;
      }

      struct ToyStats { uint64_t n = 0; double mean = 0.0; double m2 = 0.0; };
      std::vector<ToyStats> stats(n_traces);
      #pragma omp parallel for
      for(int itoy = 0; itoy < n_traces; itoy++){
        const double* __restrict__ in = traces[itoy].data();
        std::vector<double> out(n_ns, 0.0);
        double* __restrict__ out_ptr = out.data();
        if(shaper_mode == 0 || shaper_mode == 10){
          ApplyIIR_CRRC1(in, total_ns, n_ns_buffer, tau_APV, 1.0, out_ptr);
        } else if(shaper_mode == 1){
          ApplyIIR_TigerE(in, total_ns, n_ns_buffer, 1.0 / gain_TIGER, out_ptr);
        } else if(shaper_mode == 2){
          ApplyIIR_TigerT(in, total_ns, n_ns_buffer, 1.0 / gain_TIGER, out_ptr);
        } else if(shaper_mode == 3){
          ApplyIIR_CRRC1(in, total_ns, n_ns_buffer, tau_TORA, 1.0, out_ptr);
        } else if(shaper_mode == 4){
          ApplyIIR_CRRC3(in, total_ns, n_ns_buffer, tau_TORA, 1.0, out_ptr);
        } else if(shaper_mode == 5){
          ApplyIIR_TORA_CC(in, total_ns, n_ns_buffer, tau_TORA, 1.0, out_ptr);
        }
        uint64_t cnt = 0;
        double mean = 0.0;
        double m2 = 0.0;
        for(int b = 1; b < n_ns; b++){
          cnt++;
          const double delta = out_ptr[b] - mean;
          mean += delta / static_cast<double>(cnt);
          m2 += delta * (out_ptr[b] - mean);
        }
        stats[itoy] = {cnt, mean, m2};
      }

      uint64_t tot_n = 0;
      double tot_mean = 0.0;
      double tot_m2 = 0.0;
      for(int itoy = 0; itoy < n_traces; itoy++){
        MergeWelford(tot_n, tot_mean, tot_m2, stats[itoy].n, stats[itoy].mean, stats[itoy].m2);
      }
      return (tot_n > 1) ? std::sqrt(tot_m2 / static_cast<double>(tot_n)) : 0.0;
    };

    const std::string cache_path = GetNoiseCachePath();
    NoiseCacheRow query;
    query.version      = kNoiseCacheVersion;
    query.asic         = asic_name;
    query.shaper_order = order;
    query.tau_ns       = tau_val;
    query.fft_active   = fft_active ? 1 : 0;
    query.fft_fmin_hz  = key_fmin;
    query.fft_fmax_hz  = key_fmax;
    query.win_ns       = n_ns;
    query.buf_ns       = n_ns_buffer;

    const double mc_white_req = (sigma_noise_fC > 0.0) ? sigma_noise_fC : 1.0;
    bool from_cache = false;
    double slope_used = slope_analytical;
    double slope_aux = slope_aux_analytical;
    double mc_white_meas = mc_white_req;
    double mc_rel_diff_pct = 0.0;

    {
      ScopedFileLock lock("/tmp/parsifal_noise_calib.lock");
      std::vector<NoiseCacheRow> rows = ReadNoiseCache(cache_path);
      auto it_found = std::find_if(rows.begin(), rows.end(), [&](const NoiseCacheRow& r) {
        return SameCacheKey(r, query);
      });

      if(!Recalib_Noise && it_found != rows.end() && it_found->slope_used > 0.0){
        from_cache      = true;
        slope_used      = it_found->slope_used;
        slope_aux       = it_found->slope_aux;
        mc_rel_diff_pct = it_found->mc_rel_diff_pct;
        mc_white_meas   = mc_white_req * (1.0 + 0.01 * mc_rel_diff_pct);
      } else {
        from_cache = false;
        const int main_mode = (elec == 0) ? (APV_Series_Noise ? 10 : 0)
                            : (elec == 1) ? 1
                            : (order == 30 ? 5 : (order == 3 ? 4 : 3));
        if(!fft_active){
          slope_used = slope_analytical;
          slope_aux  = slope_aux_analytical;
          mc_white_meas = run_toy_mc_std(main_mode, mc_white_req / slope_used, 987654u, kNoiseToyTraces);
          mc_rel_diff_pct = 100.0 * (mc_white_meas - mc_white_req) / mc_white_req;
        } else {
          const double slope_mc = run_toy_mc_std(main_mode, 1.0, 987654u, kNoiseToyTraces);
          slope_used = (slope_mc > 0.0) ? slope_mc : slope_analytical;
          if(!h_aux.empty()){
            const double slope_aux_mc = run_toy_mc_std(2, 1.0, 987654u, kNoiseToyTraces);
            slope_aux = (slope_aux_mc > 0.0) ? slope_aux_mc : slope_aux_analytical;
          }
          mc_white_meas = run_toy_mc_std(main_mode, mc_white_req / slope_used, 1987654u, kNoiseToyTraces / 2);
          mc_rel_diff_pct = 100.0 * (mc_white_meas - mc_white_req) / mc_white_req;
        }

        query.slope_analytical = slope_analytical;
        query.slope_used       = slope_used;
        query.slope_aux        = slope_aux;
        query.mc_rel_diff_pct  = mc_rel_diff_pct;
        if(it_found != rows.end()){
          *it_found = query;
        } else {
          rows.push_back(query);
        }
        WriteNoiseCache(cache_path, rows);
      }
    }

    // Combine requested white noise (Noise_fC) and ASIC intrinsic electronics noise in quadrature
    const double sigma_tot_fC = std::sqrt(sigma_noise_fC * sigma_noise_fC +
                                          elec_noise * elec_noise);
    noise_amplitude = static_cast<float>(sigma_tot_fC / slope_used);

    noise_report = NoiseReport{};
    noise_report.electronics       = elec;
    noise_report.gaussian_mode     = true;
    noise_report.calibrated        = true;
    noise_report.from_cache        = from_cache;
    noise_report.shaper_order      = order;
    noise_report.tau_ns            = tau_val;
    noise_report.fft_fmin_hz       = key_fmin;
    noise_report.fft_fmax_hz       = key_fmax;
    noise_report.fft_active        = fft_active;
    noise_report.white_noise_fC    = sigma_noise_fC;
    noise_report.elec_noise_fC     = elec_noise;
    noise_report.target_total_fC   = sigma_tot_fC;
    noise_report.slope_analytical  = slope_analytical;
    noise_report.slope_used        = slope_used;
    noise_report.slope_aux         = slope_aux;
    noise_report.mc_white_req_fC   = mc_white_req;
    noise_report.mc_white_meas_fC  = mc_white_meas;
    noise_report.mc_rel_diff_pct   = mc_rel_diff_pct;
    noise_report.noise_amp_applied = noise_amplitude;

    std::ios::fmtflags old_flags = cout.flags();
    std::streamsize old_prec = cout.precision();
    cout << fixed << setprecision(3)
         << "[" << asic_name << " Noise] order=" << order
         << ", tau=" << setprecision(1) << tau_val << " ns"
         << (fft_active ? Form(", FFT=[%.0f, %.0f] Hz", key_fmin, key_fmax) : ", FFT=OFF")
         << " | slope=" << setprecision(4) << slope_used;
    if(elec == 1 && slope_aux > 0.0){
      cout << " (E), " << slope_aux << " (T)";
    }
    cout << (from_cache ? " [cache]" : " [calibrated+validated]")
         << " | white_MC_diff=" << showpos << setprecision(2) << mc_rel_diff_pct << "%" << noshowpos << "\n"
         << "[" << asic_name << " Noise] white=" << setprecision(3) << sigma_noise_fC
         << " fC (+) elec=" << elec_noise
         << " fC -> target_ENC=" << sigma_tot_fC
         << " fC (noise_amp=" << setprecision(5) << noise_amplitude << ")\n";
    if(!from_cache && std::fabs(mc_rel_diff_pct) > kNoiseWarnPct){
      cout << "WARNING: " << asic_name << " toy-MC white-noise validation deviated by "
           << showpos << setprecision(2) << mc_rel_diff_pct << "%" << noshowpos
           << " (tolerance +/-" << setprecision(1) << kNoiseWarnPct << "%).\n";
    }
    cout.flags(old_flags);
    cout.precision(old_prec);
  }

  void Readout::Accumulate_InSitu_Noise(const std::vector<uint8_t>& empty_ch){
    const size_t n_ch = channel.size();
    const int elec = Get_Electronics();
    if(n_ch == 0 || empty_ch.size() != n_ch) return;
    if(elec == 2 && gain_TORA <= 0.0) return;

    struct ChNoiseStats {
      uint64_t n = 0;
      double   mean = 0.0;
      double   m2 = 0.0;
      uint8_t  above_thr = 0;
      uint64_t aux_n = 0;
      double   aux_mean = 0.0;
      double   aux_m2 = 0.0;
      uint8_t  aux_above_thr = 0;
    };
    std::vector<ChNoiseStats> per_ch(n_ch);

    const double inv_gain = (elec == 0) ? 1.0 : ((elec == 1) ? (1.0 / gain_TIGER) : (1.0 / static_cast<double>(gain_TORA)));
    const double thr_main = (elec == 0) ? threshold_fC
                          : ((elec == 1) ? static_cast<double>(thrE_TIGER)
                                         : std::max(static_cast<double>(thrRise_TORA), static_cast<double>(thrTrail_TORA)));
    const double thr_aux  = (elec == 1) ? static_cast<double>(thrT_TIGER) : 0.0;

    #pragma omp parallel for
    for(size_t ich = 0; ich < n_ch; ich++){
      if(!empty_ch[ich]) continue;
      const double* __restrict__ wf_main = nullptr;
      const double* __restrict__ wf_aux  = nullptr;
      if(elec == 0){
        wf_main = channel[ich]->Get_Histo_int_apv()->GetArray();
      } else if(elec == 1){
        wf_main = channel[ich]->Get_Histo_tiger_E()->GetArray();
        wf_aux  = channel[ich]->Get_Histo_tiger_T()->GetArray();
      } else if(elec == 2){
        wf_main = channel[ich]->Get_Histo_int_tora()->GetArray();
      } else {
        continue;
      }

      uint64_t cnt = 0;
      double mean = 0.0;
      double m2 = 0.0;
      double vmax = -1e30;
      for(int b = 1; b < n_ns; b++){
        const double v = wf_main[b];
        if(v > vmax) vmax = v;
        const double q = v * inv_gain;
        cnt++;
        const double delta = q - mean;
        mean += delta / static_cast<double>(cnt);
        m2 += delta * (q - mean);
      }
      per_ch[ich].n = cnt;
      per_ch[ich].mean = mean;
      per_ch[ich].m2 = m2;
      const double ch_thr_main = (elec == 1) ? static_cast<double>(channel[ich]->Get_V_thr_E()) : thr_main;
      per_ch[ich].above_thr = (vmax > ch_thr_main) ? 1 : 0;

      if(wf_aux){
        uint64_t acnt = 0;
        double amean = 0.0;
        double am2 = 0.0;
        double avmax = -1e30;
        for(int b = 1; b < n_ns; b++){
          const double v = wf_aux[b];
          if(v > avmax) avmax = v;
          const double q = v * inv_gain;
          acnt++;
          const double delta = q - amean;
          amean += delta / static_cast<double>(acnt);
          am2 += delta * (q - amean);
        }
        per_ch[ich].aux_n = acnt;
        per_ch[ich].aux_mean = amean;
        per_ch[ich].aux_m2 = am2;
        const double ch_thr_aux = (elec == 1) ? static_cast<double>(channel[ich]->Get_V_thr_T()) : thr_aux;
        per_ch[ich].aux_above_thr = (avmax > ch_thr_aux) ? 1 : 0;
      }
    }

    // Deterministic sequential merge into noise_report
    for(size_t ich = 0; ich < n_ch; ich++){
      if(per_ch[ich].n == 0) continue;
      MergeWelford(noise_report.insitu_n_samples,
                   noise_report.insitu_mean_fC,
                   noise_report.insitu_m2_fC2,
                   per_ch[ich].n, per_ch[ich].mean, per_ch[ich].m2);
      noise_report.insitu_n_empty_ch++;
      if(per_ch[ich].above_thr) noise_report.insitu_n_empty_above_thr++;
      if(per_ch[ich].aux_n > 0){
        MergeWelford(noise_report.insitu_aux_n_samples,
                     noise_report.insitu_aux_mean_fC,
                     noise_report.insitu_aux_m2_fC2,
                     per_ch[ich].aux_n, per_ch[ich].aux_mean, per_ch[ich].aux_m2);
        if(per_ch[ich].aux_above_thr) noise_report.insitu_aux_above_thr++;
      }
    }
  }

  void Readout::Accumulate_Noise_Hits(const std::vector<uint8_t>& empty_ch){
    const size_t n_ch = channel.size();
    if(n_ch == 0) return;
    const int elec = Get_Electronics();
    noise_report.n_events++;
    noise_report.n_strips_per_evt = n_ch;
    noise_report.n_total_ch += n_ch;
    noise_report.acq_window_ns = (elec == 0) ? (timebin_APV * timestep_APV) : static_cast<double>(n_ns);

    if(empty_ch.size() != n_ch) return;
    uint64_t evt_noise_hits = 0;
    for(size_t ich = 0; ich < n_ch; ich++){
      // A strip fired purely from noise had zero pre-noise signal and passed the full ASIC trigger logic
      const bool is_noise_hit = (empty_ch[ich] != 0) && channel[ich]->Get_AboveThr();
      channel[ich]->Set_NoiseOnlyHit(is_noise_hit);
      if(is_noise_hit) evt_noise_hits++;
    }
    noise_report.noise_fired_strips += evt_noise_hits;
    if(evt_noise_hits > 0) noise_report.noise_fired_events++;
  }

  void Readout::Print_Noise_Summary() const {
    if(NO_Noise || noise_report.insitu_n_empty_ch == 0) return;
    const std::string asic_name = AsicCodeToName(Get_Electronics());
    const double meas_std = noise_report.Get_InSitu_Std_fC();
    const double target   = noise_report.target_total_fC;
    const double rel_pct  = (target > 0.0) ? 100.0 * (meas_std - target) / target : 0.0;
    const double rate_strip_hz = noise_report.Get_NoiseRate_PerStrip_Hz();
    const double rate_strip_err_hz = noise_report.Get_NoiseRate_PerStrip_Err_Hz();
    const double rate_strip_ul90_hz = noise_report.Get_NoiseRate_PerStrip_UL90_Hz();
    const double rate_all_hz = noise_report.Get_NoiseRate_AllStrips_Norm_Hz();
    const double rate_det_hz = noise_report.Get_NoiseRate_Detector_Hz();
    const double t_empty_ms = noise_report.Get_Empty_StripTime_s() * 1e3;
    const double t_all_ms   = noise_report.Get_Total_StripTime_s() * 1e3;
    std::ios::fmtflags old_flags = cout.flags();
    std::streamsize old_prec = cout.precision();
    cout << "---- " << asic_name << " Noise Verification ----\n"
         << fixed << setprecision(3)
         << "Noise model            : "
         << (noise_report.gaussian_mode ? "Gaussian white noise (calibrated)" : "Legacy 50-sinusoid (read-only monitor)") << "\n"
         << "White noise (run_list) : " << noise_report.white_noise_fC << " fC\n"
         << "Electronics noise      : " << noise_report.elec_noise_fC << " fC\n"
         << "Target total ENC       : " << target << " fC\n";
    if(noise_report.calibrated){
      cout << "Calibrated slope       : " << setprecision(4) << noise_report.slope_used;
      if(Get_Electronics() == 1 && noise_report.slope_aux > 0.0){
        cout << " (E), " << noise_report.slope_aux << " (T)";
      }
      cout << (noise_report.from_cache ? " (cache" : " (fresh MC")
           << ", white_MC_diff=" << showpos << setprecision(2) << noise_report.mc_rel_diff_pct << "%" << noshowpos << ")\n";
    }
    cout << "In-situ measured ENC   : " << setprecision(3) << meas_std << " fC"
         << (Get_Electronics() == 1 ? " [E-branch]" : "")
         << " (diff=" << showpos << setprecision(2) << rel_pct << "%" << noshowpos
         << ", N_empty_ch=" << noise_report.insitu_n_empty_ch
         << ", wf>thr=" << setprecision(3) << noise_report.Get_InSitu_FakeRate_Pct() << "%)\n";
    if(Get_Electronics() == 1 && noise_report.insitu_aux_n_samples > 1){
      cout << "In-situ T-branch ENC   : " << setprecision(3) << noise_report.Get_InSitu_Aux_Std_fC()
           << " fC (wf>thrT=" << noise_report.Get_InSitu_Aux_FakeRate_Pct() << "%)\n";
    }
    cout << "Noise-only fired strips: " << noise_report.noise_fired_strips
         << " / " << noise_report.insitu_n_empty_ch << " empty strip-win ("
         << setprecision(4) << noise_report.Get_NoiseFired_Frac_Empty_Pct() << "%), "
         << setprecision(4) << noise_report.Get_NoiseFired_PerEvt() << " strips/evt ("
         << noise_report.noise_fired_events << "/" << noise_report.n_events << " evts)\n"
         << "Acq window & exposure  : " << noise_report.n_strips_per_evt << " strips x "
         << noise_report.n_events << " evts (" << noise_report.n_total_ch << " strip-win), T_win="
         << setprecision(1) << noise_report.acq_window_ns << " ns (T_empty="
         << setprecision(3) << t_empty_ms << " ms, T_all=" << t_all_ms << " ms)\n";
    if(noise_report.noise_fired_strips > 0){
      cout << "Noise rate / strip     : " << setprecision(2) << rate_strip_hz
           << " +/- " << rate_strip_err_hz << " Hz/strip ("
           << setprecision(4) << (rate_strip_hz * 1e-3) << " kHz/strip) [unbiased on empty strips]\n"
           << "Noise rate / strip(all): " << setprecision(2) << rate_all_hz
           << " Hz/strip (" << setprecision(4) << (rate_all_hz * 1e-3)
           << " kHz/strip) [over N_strips * N_evt * T_win]\n"
           << "Total noise rate       : " << setprecision(2) << rate_det_hz
           << " Hz (" << setprecision(4) << (rate_det_hz * 1e-3)
           << " kHz) [scaled to " << noise_report.n_strips_per_evt << " simulated strips]\n";
    } else {
      cout << "Noise rate / strip     : 0.00 Hz/strip (< " << setprecision(2) << rate_strip_ul90_hz
           << " Hz/strip at 90% C.L.) [unbiased on empty strips]\n"
           << "Noise rate / strip(all): 0.00 Hz/strip [over N_strips * N_evt * T_win]\n"
           << "Total noise rate       : 0.00 Hz (< " << setprecision(2)
           << (rate_strip_ul90_hz * static_cast<double>(noise_report.n_strips_per_evt))
           << " Hz at 90% C.L.) [scaled to " << noise_report.n_strips_per_evt << " simulated strips]\n";
    }
    cout << "---------------------------------\n";
    cout.flags(old_flags);
    cout.precision(old_prec);
  }

  /*
  void Readout::Background_APV(){
    if(NO_Noise) return;
    for(int ich=0;ich<channel.size();ich++){
      if(channel.at(ich)->Get_Histo_cur()->GetMaximum()==0) continue;
      //Background - white noise
      if(!NO_Noise){
	const int max_freq = 1e6; //1 GHz
	TRandom3 *r_bkg = new TRandom3();
	r_bkg->SetSeed();
	for(int itime=1;itime<n_ns;itime++){
	  float bkg=0;
	  for(int ifreq=1;ifreq<max_freq;ifreq*=10){
	    bkg+=r_bkg->Gaus()*noise_amplitude*sin(itime*ifreq);
	  }
	  channel.at(ich)->Get_Histo_cur()->AddBinContent(itime, bkg);
	}
	delete r_bkg;
      }
    }
    return;
  }
  */
  
  //void Readout::Background_TIGER(){
  void Readout::Background(){
    if(NO_Noise) return;
    const size_t n_ch = channel.size();
    const int total_ns = n_ns + n_ns_buffer;
    const bool apv_series = (Get_Electronics() == 0 && APV_Series_Noise);
    // Generate per-channel seeds sequentially to avoid OpenMP data races on the shared RNG
    std::vector<UInt_t> seeds(n_ch);
    for(size_t ich = 0; ich < n_ch; ich++) seeds[ich] = r->Integer(UINT32_MAX);

    #pragma omp parallel for
    for(size_t ich = 0; ich < n_ch; ich++){
      FastRNG r_local(seeds[ich]);
      double* __restrict__ buf = channel[ich]->Get_Histo_cur_buffer()->GetArray();
      if(Use_Gaussian_Noise()){
        if(apv_series){
          // Differentiated CSA series voltage noise for APV25: i_eq[t] = v[t] - v[t-1] (zero DC gain)
          double v_prev = r_local.Gaus(0.0, noise_amplitude);
          for(int itime = 1; itime <= total_ns; itime++){
            const double v_cur = r_local.Gaus(0.0, noise_amplitude);
            buf[itime] += (v_cur - v_prev);
            v_prev = v_cur;
          }
        } else {
          // True i.i.d. Gaussian white noise per 1 ns bin (always ON for TORA; default ON for TIGER, or APV with --apv-series-noise 0)
          for(int itime = 1; itime <= total_ns; itime++){
            buf[itime] += r_local.Gaus(0.0, noise_amplitude);
          }
        }
        continue;
      }
      if(noise_1_over_f){
        const int max_freq = 1e6; // 1 GHz
        for(int itime = 1; itime <= total_ns; itime++){
          double bkg = 0.0;
          for(int ifreq = 1; ifreq < max_freq; ifreq *= 10){
            bkg += r_local.Gaus() * noise_amplitude * std::sin(itime * ifreq);
          }
          buf[itime] += bkg;
        }
      }
      if(white_noise){
        const int n_freq = 50;
        // Use exact trigonometric angle-addition recurrence to eliminate sin() calls in the time loop
        for(int i = 0; i < n_freq; i++){
          const double amp   = r_local.Gaus() * noise_amplitude;
          const double omega = TMath::TwoPi() * r_local.Uniform(min_freq_noise, max_freq_noise);
          const double phase = r_local.Uniform(0, TMath::TwoPi());
          const double cw = std::cos(omega);
          const double sw = std::sin(omega);
          double s = std::sin(phase);
          double c = std::cos(phase);
          for(int itime = 1; itime <= total_ns; itime++){
            const double s_next = s * cw + c * sw;
            const double c_next = c * cw - s * sw;
            s = s_next;
            c = c_next;
            buf[itime] += amp * s;
          }
        }
      }
    }
  }
  
  /*
  void Readout::Integration_APV(){
    for(int ich=0;ich<channel.size();ich++){
      if(channel.at(ich)->Get_Histo_cur()->GetMaximum()==0) continue;
      for(int it = 1; it < n_ns; it++) {
        double integral = 0;
        integral = channel.at(ich)->Get_Histo_cur()->GetBinContent(it);
        for(int jt = it; jt < n_ns; jt++){
	  channel.at(ich)->Get_Histo_int_apv()->AddBinContent(jt,integral*APV_shaper(jt-it));
	}
      }
      double jitter = 0;
      for(int iapv = 0; iapv < timebin_APV; iapv++) {
	double t = jitter + iapv * timestep_APV;
	double timebin = channel.at(ich)->Get_Histo_int_apv()->FindBin(t);
	double qmeas = channel.at(ich)->Get_Histo_int_apv()->GetBinContent(timebin)*fC_to_ADC;
	channel.at(ich)->Get_Histo_apv()->AddBinContent(iapv+1, qmeas);
      }	
    }
    return;
  }
  */

  void Readout::Integration(){
    const int total_ns = n_ns + n_ns_buffer;
    const int elec = Get_Electronics();

    // Common per-event APV25 40 MHz clock phase in [0, 25) ns (shared across all strips in the event).
    // Disabled by default (models trigger-TDC clock-phase compensation); enable via --apv-clock-jitter 1.
    const double apv_clock_phase = (elec == 0 && APV_Clock_Jitter) ? r->Uniform(0.0, timestep_APV) : 0.0;

    const size_t n_ch = channel.size();
    #pragma omp parallel for
    for(size_t ich = 0; ich < n_ch; ich++){
      ElectronicChannel* ch = channel[ich];
      const double* __restrict__ cur_buf     = ch->Get_Histo_cur_buffer()->GetArray();
      const double* __restrict__ cur_buf_fft = ch->Get_Histo_cur_buffer_FFT()->GetArray();
      double* __restrict__ cur_out     = ch->Get_Histo_cur()->GetArray();
      double* __restrict__ cur_fft_out = ch->Get_Histo_cur_FFT()->GetArray();

      // Copy post-buffer window into output current waveforms
      for(int it = n_ns_buffer + 1; it < total_ns; it++) {
        cur_out[it - n_ns_buffer]     += cur_buf[it];
        cur_fft_out[it - n_ns_buffer] += cur_buf_fft[it];
      }

      // Skip channels with zero signal
      if(ch->Get_Histo_cur_buffer_FFT()->GetMaximum() == 0) continue;

      // Exact O(N) IIR shaper filtering (mathematically identical to time-domain convolution)
      const double* __restrict__ x_in = cur_buf_fft + 1;
      if(elec == 0){
        double* __restrict__ out_apv = ch->Get_Histo_int_apv()->GetArray();
        ApplyIIR_CRRC1(x_in, total_ns, n_ns_buffer, tau_APV, 1.0, out_apv);
        // Discretize APV signal in 25 ns time bins using the common per-event clock phase
        Waveform* h_int_apv = ch->Get_Histo_int_apv();
        Waveform* h_apv     = ch->Get_Histo_apv();
        for(int iapv = 0; iapv < timebin_APV; iapv++) {
          double t = apv_clock_phase + iapv * timestep_APV;
          int timebin = h_int_apv->FindBin(t);
          double qmeas = h_int_apv->GetBinContent(timebin) * fC_to_ADC;
          h_apv->AddBinContent(iapv + 1, qmeas);
        }
      } else if(elec == 1){
        double* __restrict__ out_tigT = ch->Get_Histo_tiger_T()->GetArray();
        double* __restrict__ out_tigE = ch->Get_Histo_tiger_E()->GetArray();
        ApplyIIR_TigerET(x_in, total_ns, n_ns_buffer, out_tigT, out_tigE);
      } else if(elec == 2){
        double* __restrict__ out_tora = ch->Get_Histo_int_tora()->GetArray();
        if(TORA_Shaper_CC){
          ApplyIIR_TORA_CC(x_in, total_ns, n_ns_buffer, tau_TORA, gain_TORA, out_tora);
        } else if(TORA_shaper_order == 3){
          ApplyIIR_CRRC3(x_in, total_ns, n_ns_buffer, tau_TORA, gain_TORA, out_tora);
        } else {
          ApplyIIR_CRRC1(x_in, total_ns, n_ns_buffer, tau_TORA, gain_TORA, out_tora);
        }
      }
    }
  }
 
  void Readout::Injection_External_Signal(){
    // Inject a square wave on the central channel
    int t0_ns = n_ns/10;
    if(Square_Wave){
      for(size_t ich=0;ich<channel.size();ich++){
        if(ich==channel.size()/2){
          for(int i_ns=0;i_ns<SW_Lenght;i_ns++){
            channel.at(ich)->Get_Histo_cur_buffer()->AddBinContent(i_ns+n_ns_buffer+t0_ns,SW_Amplitude);
          }
        }
      }
    }
    return;
  }
  
  void Readout::Sample_Channel_Params(){
    const int elec = Get_Electronics();
    for(size_t ich = 0; ich < channel.size(); ich++){
      if(elec == 0){ // APV
        const double q_sat_apv = std::max(100.0, r_sat.Gaus(saturation_APV, sigma_saturation_APV));
        channel.at(ich)->Set_Saturation_APV(q_sat_apv);
      } else if(elec == 1){ // TIGER
        const double q_sat_tiger = std::max(50.0, r_sat.Gaus(saturation_TIGER, sigma_saturation_TIGER));
        channel.at(ich)->Set_Saturation_TIGER(q_sat_tiger);
        if(TIGER_Thr_Sigma_fC > 0.0){
          const double thr_e_mV = std::max(0.1 * gain_TIGER,
                                           thrE_TIGER + r_sat.Gaus(0.0, TIGER_Thr_Sigma_fC * gain_TIGER));
          const double thr_t_mV = std::max(0.1 * gain_TIGER,
                                           thrT_TIGER + r_sat.Gaus(0.0, TIGER_Thr_Sigma_fC * gain_TIGER));
          channel.at(ich)->Set_V_thr_E(static_cast<float>(thr_e_mV));
          channel.at(ich)->Set_V_thr_T(static_cast<float>(thr_t_mV));
        }
      } else if(elec == 2){ // TORA
        const double q_sat_tora = std::max(50.0, r_sat.Gaus(saturation_TORA, sigma_saturation_TORA));
        channel.at(ich)->Set_Saturation_TORA(q_sat_tora);
      }
    }
  }

  void Readout::Apply_FE_Coupling(){
    // Unified R3 + R4 coupled multi-strip Maxwell capacitance + CSA input circuit ODE:
    //   C_det * dV/dt + I_csa = I_ind(t),   V - R_in * I_csa = Q_csa / C_in
    // Solved with Backward-Euler (dt = 1 ns) via exact banded pentadiagonal Cholesky (L * L^T = M)
    // on the active strip window per readout view (Xview, Yview).
    if(!Enable_FE_Coupling || channel.empty()) return;
    const int total_ns = n_ns + n_ns_buffer;
    const int elec = Get_Electronics();
    const double R_kohm = std::max(1e-3, Get_Effective_FE_R_in_Ohm(elec)) * 1e-3; // [kOhm]
    const double C_in   = Get_Effective_FE_C_in_pF(elec);                          // [pF]
    const double inv_Cin = (C_in > 0.0) ? (1.0 / C_in) : 0.0;                      // [1/pF]
    constexpr double dt = 1.0;                                                     // [ns] (1 pF * 1 kOhm = 1 ns)
    const double R_eff  = R_kohm + dt * inv_Cin;
    const double inv_Reff = 1.0 / R_eff;
    const double c_q    = inv_Cin * inv_Reff;

    const int views[2] = {Xview, Yview};
    for(int iv = 0; iv < 2; iv++){
      const int view_type = views[iv];
      // Collect contiguous indices belonging to this view
      std::vector<int> view_chs;
      view_chs.reserve(channel.size());
      for(size_t ich = 0; ich < channel.size(); ich++){
        if(channel[ich]->Get_Type() == view_type){
          view_chs.push_back(static_cast<int>(ich));
        }
      }
      if(view_chs.empty()) continue;

      // Find active strip range within this view that carries any non-zero induced current
      int first_act = -1, last_act = -1;
      for(int k = 0; k < static_cast<int>(view_chs.size()); k++){
        const double* buf = channel[view_chs[k]]->Get_Histo_cur_buffer()->GetArray();
        bool has_sig = false;
        for(int it = n_ns_buffer + 1; it <= total_ns; it++){
          if(buf[it] != 0.0){ has_sig = true; break; }
        }
        if(has_sig){
          if(first_act < 0) first_act = k;
          last_act = k;
        }
      }
      if(first_act < 0) continue;

      // Pad active block by 6 strips on each side to capture multi-step ladder crosstalk cleanly
      constexpr int pad = 6;
      const int k_lo = std::max(0, first_act - pad);
      const int k_hi = std::min(static_cast<int>(view_chs.size()) - 1, last_act + pad);
      const int m = k_hi - k_lo + 1;
      if(m <= 0) continue;

      // Compute physical strip capacitances from confirmed 3D u-RWELL stratigraphy
      const double pitch_mm = channel[view_chs[first_act]]->Get_Pitch();
      const StripCapParams cap = Compute_Strip_Capacitances(pitch_mm);
      const double c0 = cap.C_self;
      const double c1 = -cap.C_m1;
      const double c2 = -cap.C_m2;

      // Backward-Euler matrix M = C / dt + diag(active[i] ? 1/R_eff : 0) (SPD, bandwidth 2)
      const double d1 = c1 / dt;
      const double d2 = c2 / dt;

      // Banded Cholesky factorization L * L^T = M (l0[i]=L_{i,i}, l1[i]=L_{i,i-1}, l2[i]=L_{i,i-2})
      std::vector<double> l0(m, 0.0), l1(m, 0.0), l2(m, 0.0);
      std::vector<uint8_t> active(m, 1);
      const double g_sat_frac = std::clamp(FE_Sat_Cond_Frac, 0.0, 1.0);
      auto factor_cholesky = [&]() {
        for(int i = 0; i < m; i++){
          const double g_i = active[i] ? inv_Reff : (g_sat_frac * inv_Reff);
          const double diag_i = (c0 / dt) + g_i;
          if(i >= 2) l2[i] = d2 / l0[i - 2];
          if(i >= 1){
            const double s1 = d1 - ((i >= 2) ? l2[i] * l1[i - 1] : 0.0);
            l1[i] = s1 / l0[i - 1];
          }
          const double s0 = diag_i
                          - ((i >= 1) ? l1[i] * l1[i] : 0.0)
                          - ((i >= 2) ? l2[i] * l2[i] : 0.0);
          l0[i] = std::sqrt(std::max(1e-30, s0));
        }
      };
      factor_cholesky();

      // Direct pointers to channel current buffers for the active block
      std::vector<double*> bufs(m, nullptr);
      for(int i = 0; i < m; i++){
        bufs[i] = channel[view_chs[k_lo + i]]->Get_Histo_cur_buffer()->GetArray();
      }

      // Per-channel CSA virtual-ground collapse threshold [fC], scaled by the shaper ballistic-deficit
      // factor so the shaper output cleanly reaches its per-strip saturation ceiling before collapse.
      const bool sat_collapse_on = Enable_FE_Sat_Collapse && !NO_Saturation;
      std::vector<double> q_sat_csa(m, 1e30);
      if(sat_collapse_on){
        const double k_bal = std::max(1.0, FE_Q_sat_Ballistic_Factor);
        for(int i = 0; i < m; i++){
          double q_sh_fc = Get_Effective_FE_Q_sat_fC(elec);
          if(FE_Q_sat_fC <= 0.0){
            ElectronicChannel* ch = channel[view_chs[k_lo + i]];
            if(elec == 0)      q_sh_fc = ch->Get_Saturation_APV() / fC_to_ADC;
            else if(elec == 1) q_sh_fc = ch->Get_Saturation_TIGER() / gain_TIGER;
            else if(elec == 2 && gain_TORA > 0.0) q_sh_fc = ch->Get_Saturation_TORA() / gain_TORA;
          }
          q_sat_csa[i] = k_bal * q_sh_fc;
        }
      }

      // Time-march coupled circuit ODE over [n_ns_buffer + 1 .. total_ns]
      // with one-sided CSA saturation complementarity (blocks positive charging above q_sat_csa
      // while allowing negative discharge when resistive back-diffusion pulls V[i] below Q_csa/C_in).
      std::vector<double> V(m, 0.0), Q_csa(m, 0.0), rhs(m, 0.0), y(m, 0.0), V_new(m, 0.0);
      for(int it = n_ns_buffer + 1; it <= total_ns; it++){
        const int max_iter = sat_collapse_on ? 3 : 1;
        for(int iter = 0; iter < max_iter; iter++){
          for(int i = 0; i < m; i++){
            double cv = c0 * V[i];
            if(i >= 1)     cv += c1 * V[i - 1];
            if(i + 1 < m)  cv += c1 * V[i + 1];
            if(i >= 2)     cv += c2 * V[i - 2];
            if(i + 2 < m)  cv += c2 * V[i + 2];
            rhs[i] = (cv / dt) + (active[i] ? c_q * Q_csa[i] : g_sat_frac * c_q * Q_csa[i]) + bufs[i][it];
          }
          // Forward substitution L * y = rhs
          for(int i = 0; i < m; i++){
            double s = rhs[i];
            if(i >= 1) s -= l1[i] * y[i - 1];
            if(i >= 2) s -= l2[i] * y[i - 2];
            y[i] = s / l0[i];
          }
          // Backward substitution L^T * V_new = y
          for(int i = m - 1; i >= 0; i--){
            double s = y[i];
            if(i + 1 < m) s -= l1[i + 1] * V_new[i + 1];
            if(i + 2 < m) s -= l2[i + 2] * V_new[i + 2];
            V_new[i] = s / l0[i];
          }
          if(!sat_collapse_on) break;
          bool changed = false;
          for(int i = 0; i < m; i++){
            const double v_q = inv_Cin * Q_csa[i];
            if(active[i] == 1 && Q_csa[i] >= q_sat_csa[i] && V_new[i] > v_q){
              active[i] = 0;
              changed = true;
            } else if(active[i] == 0 && V_new[i] < v_q){
              active[i] = 1;
              changed = true;
            }
          }
          if(!changed) break;
          factor_cholesky();
        }
        // Update CSA current, integrated charge, and write back I_csa(t) into cur_buffer
        for(int i = 0; i < m; i++){
          V[i] = V_new[i];
          const double g_i = active[i] ? inv_Reff : (g_sat_frac * inv_Reff);
          const double i_csa = (V[i] - inv_Cin * Q_csa[i]) * g_i;
          Q_csa[i] += dt * i_csa;
          bufs[i][it] = i_csa;
        }
      }
    }
  }

  void Readout::Capacitive_Induction(){
    if(NO_Capacitive) return;
    if(Get_Setup()==0){
      for(size_t ich=0;ich<channel.size();ich++){
        double q_peak = channel.at(ich)->Get_Histo_apv()->GetMaximum(); // fC
        double q_peak_adc = q_peak * fC_to_ADC; // ADC  
        if (Capacitive_Induction_1(q_peak_adc) &&
            ich!=0 &&
            ich!=channel.size()-1
            ){
          for(int itime = 0; itime < timebin_APV; itime++) {
            double t_in = (itime+0.5) * 25;
            double q_in = channel.at(ich)->Get_Histo_apv()->GetBinContent(itime+1) * fC_to_ADC;
            if(q_in>1800) q_in=1800;
            if(q_in<0)    continue;
            // Induce on i-strip +/- 1  
            double q_1 = Get_Q_induced_1(q_in);
            double t_1 = Get_T_induced_1(q_in,t_in);
            if(channel.at(ich)->Get_Type()==channel.at(ich-1)->Get_Type()) {
              channel.at(ich-1)->Get_Histo_cap()->Fill(t_1,q_1/fC_to_ADC);
            }
            if(channel.at(ich)->Get_Type()==channel.at(ich+1)->Get_Type()) {
              channel.at(ich+1)->Get_Histo_cap()->Fill(t_1,q_1/fC_to_ADC);
            }
            if (Capacitive_Induction_2(q_peak_adc) &&
            ich!=1 &&
            ich!=channel.size()-2
            ){
              double q_2 = Get_Q_induced_2(q_1);
              double t_2 = Get_T_induced_2(q_in,t_in);
              if(channel.at(ich)->Get_Type()==channel.at(ich-2)->Get_Type()){
                channel.at(ich-2)->Get_Histo_cap()->Fill(t_2,q_2/fC_to_ADC);
              }
              if(channel.at(ich)->Get_Type()==channel.at(ich+2)->Get_Type()){
                channel.at(ich+2)->Get_Histo_cap()->Fill(t_2,q_2/fC_to_ADC);
              }
            }
          }
        }
      }
      for(size_t ich=0;ich<channel.size();ich++){
        channel.at(ich)->Get_Histo_apv()->Add(channel.at(ich)->Get_Histo_cap(),1); 
      }
    }
    return;
  }

  bool Readout::Capacitive_Induction_1(double q_in){
    bool is_induced = false;
    double prob = r_cap->Uniform();
    prob *= 100;
    if(q_in<200) return false;
    if(q_in>1800) q_in = 1800;
    if(prob<cap_probability_1->Eval(q_in)) is_induced = true;
    return is_induced;
  }

  bool Readout::Capacitive_Induction_2(double q_in){
    bool is_induced = false;
    double prob = r_cap->Uniform();
    prob *= 100;
    if(q_in>1800) q_in = 1800;
    if(prob<cap_probability_2->Eval(q_in)) is_induced = true;
    return is_induced;
  }

  double Readout::Get_T_induced_1(double q_in, double t_in){
    double t=t_in;
    if(q_in>1800) q_in = 1800;
    double tt = cap_time_1->Eval(q_in);
    t -= r->Gaus(tt, 30);
    return t;
  }

  double Readout::Get_T_induced_2(double q_in, double t_in){
    double t=t_in;
    if(q_in>1800) q_in = 1800;
    t -= r->Gaus(cap_time_2->Eval(q_in), 30);
    return t;
  }

  double Readout::Get_Q_induced_1(double q_in){
    double ch=q_in;
    if(q_in>1800) q_in = 1800;
    double ratio = cap_charge_1->Eval(q_in)/100;
    if(ratio>0.5) ratio = 0.5; 
    ch *= ratio;
    return ch;
  }

  double Readout::Get_Q_induced_2(double q_in){
    double ch=q_in;
    if(q_in>1800) q_in = 1800;
    double ratio = cap_charge_2->Eval(q_in)/100;
    if(ratio>0.5) ratio = 0.5; 
    ch *= ratio;
    return ch;
  }


  void Readout::Filtering(){
    if(channel.empty()) return;
    const double fs_hz = 1e9;
    const double nyquist_hz = 0.5 * fs_hz;
    const double freq_cut_min = FFT_fmin; // Hz
    const double freq_cut_max = FFT_fmax; // Hz
    // Bypass FFT when disabled or when the passband covers the entire [0, Nyquist] range
    const bool bypass_fft = NO_FFT ||
                            (freq_cut_min <= 0.0 && (freq_cut_max <= 0.0 || freq_cut_max >= nyquist_hz));
    if(bypass_fft){
      for(size_t ich = 0; ich < channel.size(); ich++){
        const Waveform* h_in  = channel[ich]->Get_Histo_cur_buffer();
        Waveform*       h_out = channel[ich]->Get_Histo_cur_buffer_FFT();
        const int nbins = h_in->GetNbinsX();
        const double* __restrict__ src = h_in->GetArray();
        double*       __restrict__ dst = h_out->GetArray();
        std::copy(src + 1, src + nbins + 1, dst + 1);
      }
      return;
    }
    // Lazily allocate and reuse persistent FFT plans across all events and channels
    int nbin_histo_cur = channel[0]->Get_Histo_cur_buffer()->GetNbinsX();
    const int n_freq_bins = (nbin_histo_cur / 2) + 1;
    if(!fft_r2c_plan || !fft_c2r_plan || fft_plan_nbin != nbin_histo_cur){
      delete fft_r2c_plan;
      delete fft_c2r_plan;
      fft_r2c_plan = TVirtualFFT::FFT(1, &nbin_histo_cur, "R2C EX");
      fft_c2r_plan = TVirtualFFT::FFT(1, &nbin_histo_cur, "C2R EX");
      fft_plan_nbin = nbin_histo_cur;
      fft_in_buf.resize(nbin_histo_cur);
      fft_re_buf.resize(n_freq_bins);
      fft_im_buf.resize(n_freq_bins);
      fft_out_buf.resize(nbin_histo_cur);
    }

    const double df_hz = fs_hz / static_cast<double>(nbin_histo_cur);
    const double inv_n = 1.0 / static_cast<double>(nbin_histo_cur);
    for(size_t ich = 0; ich < channel.size(); ich++){
      const Waveform* h_in  = channel[ich]->Get_Histo_cur_buffer();
      Waveform*       h_out = channel[ich]->Get_Histo_cur_buffer_FFT();
      const double* __restrict__ src = h_in->GetArray();
      double*       __restrict__ dst = h_out->GetArray();
      std::copy(src + 1, src + nbin_histo_cur + 1, fft_in_buf.data());
      // Forward FFT
      fft_r2c_plan->SetPoints(fft_in_buf.data());
      fft_r2c_plan->Transform();
      fft_r2c_plan->GetPointsComplex(fft_re_buf.data(), fft_im_buf.data());
      // Frequency-domain bandpass filter
      for (int k = 0; k < n_freq_bins; k++) {
        const double current_freq_hz = static_cast<double>(k) * df_hz;
        if (current_freq_hz < freq_cut_min ||   // High-pass
            current_freq_hz > freq_cut_max ) {  // Low-pass
          fft_re_buf[k] = 0.0;
          fft_im_buf[k] = 0.0;
        }
      }
      // Inverse FFT and ROOT 1/N normalization
      fft_c2r_plan->SetPointsComplex(fft_re_buf.data(), fft_im_buf.data());
      fft_c2r_plan->Transform();
      fft_c2r_plan->GetPoints(fft_out_buf.data());
      for(int ii = 0; ii < nbin_histo_cur; ii++){
        dst[ii + 1] = fft_out_buf[ii] * inv_n;
      }
    }
  }

  void Readout::Extract_Charge_Time(){
    for(size_t ich = 0; ich < channel.size(); ich++){

      if(Get_Electronics()==0){ // APV
        // Per-channel saturation ceiling sampled once per event in Sample_Channel_Params()
        const double q_sat_apv = channel.at(ich)->Get_Saturation_APV();

        // Evaluate threshold condition on clipped waveform amplitude and mean
        Waveform *h_apv = channel.at(ich)->Get_Histo_apv();
        const int maxbin_raw = h_apv->GetMaximumBin();
        const double q_peak_raw = (maxbin_raw > 1) ? h_apv->GetBinContent(maxbin_raw) : 0.0;
        const double q_charge_adc = (!NO_Saturation && q_peak_raw > q_sat_apv) ? q_sat_apv : q_peak_raw;
        float SumQ = 0;
        const int nbins_apv = h_apv->GetNbinsX();
        for(int ii = 1; ii <= nbins_apv; ii++) {
          double val = h_apv->GetBinContent(ii);
          if(!NO_Saturation && val > q_sat_apv) val = q_sat_apv;
          SumQ += static_cast<float>(val);
        }
        // MMDAQ v1 zero suppression: Sum(Q_tb)/N_tb > Pedestal_stddev * user_factor.
        // When APV_ped <= 0, automatically tie Pedestal_stddev to Noise_fC (sigma_noise_fC).
        const double apv_ped_eff = (mmdaq_ped > 0.0f) ? static_cast<double>(mmdaq_ped) : sigma_noise_fC;
        const bool is_above = (maxbin_raw > 1 &&
                               SumQ / nbins_apv > mmdaq_thr_factor * apv_ped_eff * fC_to_ADC &&
                               (q_charge_adc / fC_to_ADC) > threshold_fC);
        channel.at(ich)->Set_AboveThr(is_above);

        // Run Fermi-Dirac time fit on the unclipped rising edge BEFORE saturation clipping
        // so saturated strips keep constant-fraction timing without -15..-35 ns time-walk
        if(is_above){
          channel.at(ich)->Set_Time(Get_Time_APV(channel.at(ich)));
          channel.at(ich)->Set_dTime(Get_dTime_APV(channel.at(ich)));
        } else {
          channel.at(ich)->Set_Time(-1);
          channel.at(ich)->Set_dTime(-1);
        }
        // Apply flat per-channel ADC saturation clipping and store final charge [fC]
        channel.at(ich)->Set_Charge(Get_Charge_APV(channel.at(ich)));
      }
      if(Get_Electronics()==1){ // TIGER
        // Per-channel saturation ceiling and threshold spread sampled in Sample_Channel_Params()
        // Set channel charge and time
        channel.at(ich)->Set_Charge(Get_Charge_TIGER(channel.at(ich)));
        channel.at(ich)->Set_Time(Get_Time_TIGER(channel.at(ich)));
        channel.at(ich)->Set_dTime(Get_dTime_TIGER(channel.at(ich)));
        // Set threshold flag
        if(channel.at(ich)->Get_AboveThr_E() && channel.at(ich)->Get_AboveThr_T()) channel.at(ich)->Set_AboveThr(true);
        else channel.at(ich)->Set_AboveThr(false);
        if(channel.at(ich)->Get_AboveThr() && (channel.at(ich)->Get_Charge()==0 || channel.at(ich)->Get_Time()==0)) cout<<"ich: "<<ich<<" Q: "<<channel.at(ich)->Get_Charge()<<" T: "<<channel.at(ich)->Get_Time()<<endl;
      }
      if(Get_Electronics()==2){ // TORA
        // Per-channel saturation ceiling sampled in Sample_Channel_Params()
        // Set channel charge and time
        channel.at(ich)->Set_Charge(Get_Charge_TORA(channel.at(ich)));
        channel.at(ich)->Set_Time(Get_Time_TORA(channel.at(ich)));
        channel.at(ich)->Set_dTime(Get_dTime_TORA(channel.at(ich)));
        // Require both charge and time branches above threshold so rejected channels (-1) never form hits
        if(channel.at(ich)->Get_AboveThr_E() && channel.at(ich)->Get_AboveThr_T()) channel.at(ich)->Set_AboveThr(true);
        else channel.at(ich)->Set_AboveThr(false);
        if(channel.at(ich)->Get_AboveThr() && (channel.at(ich)->Get_Charge()==0 || channel.at(ich)->Get_Time()==0)) cout<<"ich: "<<ich<<" Q: "<<channel.at(ich)->Get_Charge()<<" T: "<<channel.at(ich)->Get_Time()<<endl;
      }
    }
    return;
  }
  
  double Readout::Get_Charge_APV(ElectronicChannel *ch){
    // Fixed per-channel APV25 saturation ceiling
    Waveform *h_apv = ch->Get_Histo_apv();
    if(h_apv->GetMaximumBin()==1) {
      return 0;
    }
    const double q_sat = ch->Get_Saturation_APV();
    double q_peak = h_apv->GetMaximum(); // ADC
    if(q_peak > q_sat && !NO_Saturation) {
      if(Enable_FE_Coupling && Enable_APV_Sat_Undershoot){
        // Causal rail-bounded APV25-S1 AC-coupled saturation undershoot recovery:
        // excess above q_sat charges a bounded baseline-droop state (U_max = 0.135 * q_sat)
        // lagged through the shaper RC (tau_lag = 75 ns) and recovering on tau_rec = 1500 ns.
        // Applying U_l from the prior 25 ns bin keeps the first saturated peak bin equal to q_sat.
        const double dt      = timestep_APV; // 25 ns
        const double u_max   = 0.150 * q_sat;
        const double tau_chg = 4.0;
        const double a_rec   = std::exp(-dt / 1500.0);
        const double a_lag   = std::exp(-dt / 55.0);
        double u_fast = 0.0;
        double u_lag  = 0.0;
        for(int ibin = 1; ibin <= timebin_APV; ibin++) {
          const double v_raw  = h_apv->GetBinContent(ibin);
          const double v_clip = (v_raw > q_sat) ? q_sat : v_raw;
          h_apv->SetBinContent(ibin, v_clip - u_lag);
          const double exc = (v_raw > q_sat) ? ((v_raw - q_sat) / q_sat) : 0.0;
          if(exc > 0.0){
            u_fast = u_max - (u_max - u_fast * a_rec) * std::exp(-dt * exc / tau_chg);
          } else {
            u_fast *= a_rec;
          }
          u_lag = a_lag * u_lag + (1.0 - a_lag) * u_fast;
        }
      } else {
        for(int ibin=1; ibin<=timebin_APV; ibin++) {
          if(h_apv->GetBinContent(ibin) > q_sat) h_apv->SetBinContent(ibin, q_sat);
        }
      }
    }
    return (h_apv->GetBinContent(h_apv->GetMaximumBin())/fC_to_ADC);
  }

  double Readout::Get_Time_APV(ElectronicChannel *ch){
    Measure_Time_APV(ch);
    return Get_Time();
  }
  
  double Readout::Get_dTime_APV(ElectronicChannel *ch){
    //Measure_Time_APV(ch); --> already measured in the function Get_Time_APV
    return Get_dTime(); 
 }

  void Readout::Measure_Time_APV(ElectronicChannel *ch){
    Waveform *h_time = ch->Get_Histo_apv();
    const int maxbin = h_time->GetMaximumBin();
    if(maxbin <= 1 || h_time->GetBinContent(maxbin) <= 1) {
      Set_Time(-1);
      Set_dTime(-1);
      return;
    }
    const double QMaxHisto = h_time->GetBinContent(maxbin);
    int minbin = 1;
    for(int ibin = maxbin; ibin >= 1; ibin--){
      if(h_time->GetBinContent(ibin) < 0.1 * QMaxHisto) {
        minbin = ibin;
        break;
      }
    }
    // Bin centers: bin k (1-based) spans [(k-1)*25, k*25] ns with center (k-0.5)*25 ns
    const double t_min = (minbin - 0.5) * timestep_APV;
    const double t_max = (maxbin - 0.5) * timestep_APV;
    const double start_p2 = 0.5 * (t_min + t_max);
    const double low_p2   = std::max(0.0, (minbin - 1.0) * timestep_APV);
    const double up_p2    = maxbin * timestep_APV;

    // Fit Fermi-Dirac rising edge up to the peak bin using fast bounded Levenberg-Marquardt
    const double minFD = std::max(0.0, (minbin - 20.0) * timestep_APV);
    const double maxFD = (maxbin + 0.5) * timestep_APV;
    const int nbins = h_time->GetNbinsX();
    const double* __restrict__ y_arr = h_time->GetArray();

    int i_first = 1;
    while (i_first <= nbins && (i_first - 0.5) * timestep_APV < minFD) ++i_first;
    int i_last = nbins;
    while (i_last >= 1 && (i_last - 0.5) * timestep_APV > maxFD) --i_last;
    const int npts = i_last - i_first + 1;
    if (npts < 2 || QMaxHisto <= 0.0) {
      Set_Time(start_p2);
      Set_dTime(0.5 * timestep_APV);
      return;
    }

    double p[4]  = {0.0, QMaxHisto, start_p2, 0.5 * timestep_APV};
    const double lo[4] = {-0.1, 0.7 * QMaxHisto, low_p2, 0.1 * timestep_APV};
    const double hi[4] = { 0.1, 1.1 * QMaxHisto, up_p2,  0.9 * timestep_APV};

    auto eval_chi2 = [&](const double par[4]) -> double {
      double chi2 = 0.0;
      const double inv_p3 = 1.0 / par[3];
      for (int ib = i_first; ib <= i_last; ++ib) {
        const double x = (ib - 0.5) * timestep_APV;
        const double z = std::max(-60.0, std::min(60.0, -(x - par[2]) * inv_p3));
        const double sig = 1.0 / (1.0 + std::exp(z));
        const double res = y_arr[ib] - (par[0] + par[1] * sig);
        chi2 += res * res;
      }
      return chi2;
    };

    // Solve 4x4 linear system A * x = b via Gaussian elimination with partial pivoting
    auto solve4x4 = [](double A[4][4], double b[4], double x[4]) -> bool {
      for (int col = 0; col < 4; ++col) {
        int piv = col;
        double max_v = std::abs(A[col][col]);
        for (int row = col + 1; row < 4; ++row) {
          const double v = std::abs(A[row][col]);
          if (v > max_v) { max_v = v; piv = row; }
        }
        if (max_v < 1e-18) return false;
        if (piv != col) {
          for (int k = col; k < 4; ++k) std::swap(A[col][k], A[piv][k]);
          std::swap(b[col], b[piv]);
        }
        const double inv_diag = 1.0 / A[col][col];
        for (int row = col + 1; row < 4; ++row) {
          const double f = A[row][col] * inv_diag;
          for (int k = col + 1; k < 4; ++k) A[row][k] -= f * A[col][k];
          b[row] -= f * b[col];
        }
      }
      for (int row = 3; row >= 0; --row) {
        double sum = b[row];
        for (int k = row + 1; k < 4; ++k) sum -= A[row][k] * x[k];
        x[row] = sum / A[row][row];
      }
      return true;
    };

    double chi2 = eval_chi2(p);
    double lambda = 1e-3;
    double H_final[4][4] = {{0}};

    for (int iter = 0; iter < 40; ++iter) {
      double H[4][4] = {{0}};
      double g[4]    = {0};
      const double inv_p3 = 1.0 / p[3];
      for (int ib = i_first; ib <= i_last; ++ib) {
        const double x = (ib - 0.5) * timestep_APV;
        const double u = (x - p[2]) * inv_p3;
        const double z = std::max(-60.0, std::min(60.0, -u));
        const double sig = 1.0 / (1.0 + std::exp(z));
        const double dsig = sig * (1.0 - sig);
        const double res = y_arr[ib] - (p[0] + p[1] * sig);
        const double J[4] = {1.0, sig, -p[1] * inv_p3 * dsig, -p[1] * inv_p3 * u * dsig};
        for (int a = 0; a < 4; ++a) {
          g[a] += J[a] * res;
          for (int b = a; b < 4; ++b) H[a][b] += J[a] * J[b];
        }
      }
      for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < a; ++b) H[a][b] = H[b][a];
        for (int b = 0; b < 4; ++b) H_final[a][b] = H[a][b];
      }

      double A[4][4];
      double rhs[4];
      for (int a = 0; a < 4; ++a) {
        rhs[a] = g[a];
        for (int b = 0; b < 4; ++b) A[a][b] = H[a][b];
        A[a][a] += lambda * std::max(H[a][a], 1e-6);
      }

      double dp[4] = {0};
      if (!solve4x4(A, rhs, dp)) {
        lambda *= 10.0;
        if (lambda > 1e12) break;
        continue;
      }

      double p_try[4];
      for (int a = 0; a < 4; ++a) {
        p_try[a] = std::max(lo[a], std::min(hi[a], p[a] + dp[a]));
      }
      const double chi2_try = eval_chi2(p_try);
      if (chi2_try < chi2) {
        const double dchi2 = chi2 - chi2_try;
        const double dt = std::abs(p_try[2] - p[2]);
        for (int a = 0; a < 4; ++a) p[a] = p_try[a];
        chi2 = chi2_try;
        lambda = std::max(1e-7, lambda * 0.3);
        if (dt < 1e-4 && dchi2 <= 1e-8 * std::max(1.0, chi2)) break;
      } else {
        lambda *= 5.0;
        if (lambda > 1e12) break;
      }
    }

    // Estimate 1-sigma uncertainty on p[2] from (J^T J)^{-1}_{22}
    double A_cov[4][4];
    double e2[4] = {0.0, 0.0, 1.0, 0.0};
    double col2[4] = {0.0, 0.0, 0.0, 0.0};
    for (int a = 0; a < 4; ++a) {
      for (int b = 0; b < 4; ++b) A_cov[a][b] = H_final[a][b];
      A_cov[a][a] += 1e-12;
    }
    double dtFD = 0.0;
    if (solve4x4(A_cov, e2, col2) && col2[2] > 0.0) {
      dtFD = std::sqrt(col2[2]);
    }

    // Event-common 40 MHz clock phase is already applied in Integration(); do not add per-strip jitter
    Set_Time(p[2]);
    Set_dTime(dtFD);
    return;
  }

  double Readout::Get_Charge_TIGER(ElectronicChannel *ch){
    Waveform *h_time = ch->Get_Histo_tiger_E();
    const int maxbin = h_time->GetNbinsX();
    const float thr_E = ch->Get_V_thr_E();
    float time_thr = -999; // leading edge
    float time_falling = -999; // falling edge
    ch->Set_AboveThr_E(false);
    for(int i=1;i<maxbin-1;i++) {
      if(h_time->GetBinContent(i)>thr_E) {
        time_thr = i;
        break;
      }
    }
    if(time_thr > 0){
      for(int i = static_cast<int>(time_thr); i < maxbin; i++) {
        if(i == maxbin - 1) time_falling = 2 * maxbin;
        if(h_time->GetBinContent(i) < thr_E) {
          time_falling = i - 1;
          break;
        }
      }
    }
    ch->Set_t_thr_E(time_thr);
    ch->Set_t_rising_E(time_thr);
    ch->Set_t_falling_E(time_falling);
    // Fixed per-channel TIGER saturation ceiling (compare against q_peak, not nominal saturation_TIGER)
    const float q_peak = ch->Get_Saturation_TIGER();
    if(!NO_Saturation){
      for(int i = 1; i <= maxbin; i++) {
        if(h_time->GetBinContent(i) > q_peak) h_time->SetBinContent(i, q_peak);
      }
    }
    time_thr = ((int)(time_thr/timestep_TIGER))*timestep_TIGER;
    float time_peak = time_thr + 4*6.25*(integration_time_TIGER+0.5);
    if(time_thr<0 || time_peak>=maxbin) return -1;
    ch->Set_AboveThr_E(true);
    time_peak = ((int)(time_peak/timestep_TIGER))*timestep_TIGER;
    ch->Set_t_Q_E(time_peak);
    float charge = h_time->GetBinContent((int)time_peak)/gain_TIGER;
    if(TIGER_Get_Maximum) charge = h_time->GetMaximum()/gain_TIGER;
    return charge;
  }

  double Readout::Get_Time_TIGER(ElectronicChannel *ch){
    Waveform *h_time = ch->Get_Histo_tiger_T();
    const int maxbin = h_time->GetNbinsX();
    const float thr_T = ch->Get_V_thr_T();
    int   bin_thr       = -1;   // leading edge bin (1 ns step)
    float time_falling  = -999; // falling edge
    ch->Set_AboveThr_T(false);
    for(int i=1;i<maxbin-1;i++) {
      if(h_time->GetBinContent(i)>thr_T) {
        bin_thr = i;
        ch->Set_AboveThr_T(true);
        break;
      }
    }
    if(bin_thr > 0){
      for(int i = bin_thr + 1; i < maxbin; i++) {
        if(i == maxbin - 1) time_falling = 2 * maxbin;
        if(h_time->GetBinContent(i) < thr_T) {
          time_falling = i - 1;
          break;
        }
      }
    }
    ch->Set_t_rising_T(bin_thr);
    ch->Set_t_falling_T(time_falling);
    // Fixed per-channel TIGER saturation ceiling (compare against q_peak)
    const float q_peak = ch->Get_Saturation_TIGER();
    if(!NO_Saturation){
      for(int i = 1; i <= maxbin; i++) {
        if(h_time->GetBinContent(i) > q_peak) h_time->SetBinContent(i, q_peak);
      }
    }
    if(bin_thr < 0) return -1.0;
    if(enable_tfine_tiger && bin_thr > 1){
      // Linear sub-ns interpolation on the 1 ns waveform grid, quantized to TIGER's 50 ps fine TDC
      const double v_prev = h_time->GetBinContent(bin_thr - 1);
      const double v_curr = h_time->GetBinContent(bin_thr);
      const double denom  = v_curr - v_prev;
      double frac = 0.0;
      if(denom > 0.0){
        frac = (thr_T - v_prev) / denom;
        if(frac < 0.0) frac = 0.0;
        if(frac > 1.0) frac = 1.0;
      }
      const double t_exact = (bin_thr - 1.0) + frac;
      constexpr double tfine_lsb_ns = 0.05; // 50 ps TIGER fine TDC LSB
      return std::round(t_exact / tfine_lsb_ns) * tfine_lsb_ns;
    }
    // Coarse-only digitization in 6.25 ns TIGER clock steps
    return std::floor(bin_thr / timestep_TIGER) * timestep_TIGER;
  }

  double Readout::Get_dTime_TIGER(ElectronicChannel *ch){
    // 1-sigma single-hit timing uncertainty: electronic jitter when T_fine (50 ps LSB) is enabled,
    // or uniform quantization sigma (6.25 / sqrt(12) ns) in coarse-only mode.
    if(enable_tfine_tiger) return std::max(jitter_TIGER, 0.05 / std::sqrt(12.0));
    return timestep_TIGER / std::sqrt(12.0);
  }

  double Readout::Get_Charge_TORA(ElectronicChannel *ch){
    Waveform *h_time = ch->Get_Histo_int_tora();
    const int maxbin = h_time->GetNbinsX();
    float time_thr     = -999; // leading edge
    float time_falling = -999; // falling edge
    ch->Set_AboveThr_E(false);
    for(int i = 1; i < maxbin - 1; i++) {
      if(h_time->GetBinContent(i) > thrRise_TORA) {
        time_thr = i;
        break;
      }
    }
    ch->Set_t_thr_E(time_thr);
    ch->Set_t_rising_E(time_thr);

    // Optional ballistic linear-ToT integral computed before saturation clipping
    // so dynamic range extends above saturation_TORA without ballistic deficit.
    double q_ballistic = -1.0;
    const int raw_peak_bin = h_time->GetMaximumBin();
    const double raw_peak_val = h_time->GetBinContent(raw_peak_bin);
    if(TORA_ToT_Charge && time_thr > 0 && gain_TORA > 0 && tora_shaper_pos_area_ns > 0.0){
      const int thr_bin = static_cast<int>(time_thr);
      const int left_seed  = std::min(thr_bin, raw_peak_bin);
      const int right_seed = std::max(thr_bin, raw_peak_bin);
      const int left_lim   = std::max(1, static_cast<int>(left_seed - 3.0 * tau_TORA));
      const int right_lim  = std::min(maxbin, static_cast<int>(right_seed + 6.0 * tau_TORA));
      int i_start = left_seed;
      while(i_start > left_lim && h_time->GetBinContent(i_start - 1) > 0.0) i_start--;
      int i_end = right_seed;
      while(i_end < right_lim && h_time->GetBinContent(i_end + 1) > 0.0) i_end++;
      double pulse_area_mVns = 0.0;
      for(int i = i_start; i <= i_end; i++){
        const double v = h_time->GetBinContent(i);
        if(v > 0.0) pulse_area_mVns += v;
      }
      q_ballistic = pulse_area_mVns / (static_cast<double>(gain_TORA) * tora_shaper_pos_area_ns);
    }

    // Fixed per-channel TORA saturation ceiling; advance peak index to plateau end
    const float q_peak = ch->Get_Saturation_TORA();
    int timestamp_at_peak = raw_peak_bin;
    if(!NO_Saturation){
      for(int i = 1; i <= maxbin; i++) {
        if(h_time->GetBinContent(i) > q_peak) {
          h_time->SetBinContent(i, q_peak);
          timestamp_at_peak = i;
        }
      }
    }
    if(time_thr < 0 || gain_TORA <= 0) {
      ch->Set_t_falling_E(time_falling);
      return -1;
    }
    time_thr = static_cast<int>(time_thr / timestep_TORA) * timestep_TORA;
    float time_peak = static_cast<int>(timestamp_at_peak / timestep_TORA) * timestep_TORA;

    // Falling edge search starting from the signal peak (or end of saturation plateau);
    // if the slow tail stays above thrTrail_TORA until the end of the window, clamp to maxbin
    // instead of discarding a valid high-charge signal hit.
    time_falling = static_cast<float>(maxbin);
    for(int i = timestamp_at_peak; i <= maxbin; i++) {
      if(h_time->GetBinContent(i) < thrTrail_TORA) {
        time_falling = static_cast<float>(i - 1);
        break;
      }
    }
    ch->Set_t_falling_E(time_falling);

    if(time_peak >= maxbin) return -1;

    if(TORA_ToT_Charge){
      // Enforce the high validation threshold on the pulse peak, then convert ballistic charge
      // via constant-current linear ToT quantized in timestep_TORA (5 ns) TDC bins.
      if(raw_peak_val <= thrTrail_TORA || q_ballistic <= 0.0) return -1;
      constexpr double kToT_Slope_fC_per_ns = 0.25; // 1.25 fC per 5 ns TDC step (400 ns at 100 fC)
      const double tot_raw_ns   = q_ballistic / kToT_Slope_fC_per_ns;
      const double tot_quant_ns = std::max(timestep_TORA,
                                           std::round(tot_raw_ns / timestep_TORA) * timestep_TORA);
      const double q_tot_meas   = tot_quant_ns * kToT_Slope_fC_per_ns;
      ch->Set_t_falling_E(time_thr + tot_quant_ns);
      ch->Set_AboveThr_E(true);
      ch->Set_t_Q_E(time_peak);
      return q_tot_meas;
    }

    float charge = h_time->GetBinContent(h_time->GetMaximumBin()) / gain_TORA;
    if(charge <= thrTrail_TORA / gain_TORA) return -1;

    ch->Set_AboveThr_E(true);
    ch->Set_t_Q_E(time_peak);
    return charge;
  }

  double Readout::Get_Time_TORA(ElectronicChannel *ch){
    Waveform *h_time = ch->Get_Histo_int_tora();
    const int maxbin = h_time->GetNbinsX();
    float time_thr      = -1;  // leading edge
    float time_falling  = -999; // falling edge
    ch->Set_AboveThr_T(false);
    for(int i = 1; i < maxbin - 1; i++) {
      if(h_time->GetBinContent(i) > thrRise_TORA) {
        time_thr = i;
        ch->Set_AboveThr_T(true);
        break;
      }
    }
    if(time_thr > 0){
      // Advance peak_bin to the end of any saturation plateau before searching the falling edge
      int peak_bin = h_time->GetMaximumBin();
      const double peak_val = h_time->GetBinContent(peak_bin);
      while(peak_bin < maxbin && h_time->GetBinContent(peak_bin + 1) >= peak_val) {
        peak_bin++;
      }
      if(peak_val > thrTrail_TORA) {
        time_falling = static_cast<float>(maxbin);
        for(int i = peak_bin; i <= maxbin; i++) {
          if(h_time->GetBinContent(i) < thrTrail_TORA) {
            time_falling = static_cast<float>(i - 1);
            break;
          }
        }
      }
    }
    ch->Set_t_rising_T(time_thr);
    ch->Set_t_falling_T(time_falling);

    if(time_thr < 0 || time_falling < 0) return -1;
    // Digitize time in TORA timestep (5 ns)
    time_thr = (static_cast<int>(1 + time_thr / timestep_TORA)) * timestep_TORA;
    return time_thr;
  }

  double Readout::Get_dTime_TORA(ElectronicChannel *ch){
    // 1-sigma uniform quantization uncertainty for TORA 5 ns TDC step
    return timestep_TORA / std::sqrt(12.0);
  }


  void Readout::Measure_Signal_Lenght(){
    for(size_t ich=0;ich<channel.size();ich++){
      double t_first = -999;
      double t_last = 999;
      if(channel.at(ich)->Get_Histo_raw()->GetMaximum()==0) {
        channel.at(ich)->Set_t_rising_raw(-999);
        channel.at(ich)->Set_t_falling_raw(-999);
        continue;
      }
      for(int it = 0; it < n_ns; it++) {
        int timebin = channel.at(ich)->Get_Histo_raw()->FindBin(it);
        float qt = channel.at(ich)->Get_Histo_raw()->GetBinContent(timebin);
        if(qt && t_first<0) t_first = it;
        if(qt) t_last=it;
      }
      channel.at(ich)->Set_t_rising_raw(t_first);
      channel.at(ich)->Set_t_falling_raw(t_last);
    }
  }

}


