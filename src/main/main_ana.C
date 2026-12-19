#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "TMath.h"
#include "TH1D.h"
#include "TF1.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;

const int NSIGMA_SIGNAL = 5;

// Find a smoothed mode center (5-bin sliding sum) to prevent single-bin
// Poisson spikes on fine (10 um) histograms from anchoring the fit off-peak.
static int FindSmoothedPeakBin(const TH1* h) {
  const int nb = h->GetNbinsX();
  if (nb <= 0) return 1;
  int best_bin = h->GetMaximumBin();
  double best_sum = -1.0;
  for (int b = 1; b <= nb; ++b) {
    double s = 0.0;
    const int lo = std::max(1, b - 2);
    const int hi = std::min(nb, b + 2);
    for (int k = lo; k <= hi; ++k) s += h->GetBinContent(k);
    if (s > best_sum) {
      best_sum = s;
      best_bin = b;
    }
  }
  return best_bin;
}

// Compute unbiased sample standard deviation [same units as input vector].
static double ComputeSampleStd(const std::vector<double>& vals) {
  const size_t n = vals.size();
  if (n < 2) return 0.0;
  double mean = 0.0;
  for (double v : vals) mean += v;
  mean /= static_cast<double>(n);
  double s2 = 0.0;
  for (double v : vals) {
    const double d = v - mean;
    s2 += d * d;
  }
  return std::sqrt(s2 / static_cast<double>(n - 1));
}

// Robust Gaussian fit using Poisson log-likelihood ("L") so fine-binned
// histograms (10 um/bin) and low-statistics runs converge without empty-bin bias.
static void FitBoundedGaussian(TH1* h, TF1* f, double min_sigma, double max_sigma) {
  if (!h || !f) return;
  const double n_ent = h->GetEntries();
  if (n_ent <= 0) {
    f->SetParameters(0.0, 0.0, max_sigma);
    return;
  }

  const double bin_w = h->GetBinWidth(1);
  double probs[3] = {0.15865, 0.50, 0.84135};
  double q[3] = {0.0, 0.0, 0.0};
  h->GetQuantiles(3, q, probs);
  const double median = q[1];
  const double q_sigma = 0.5 * (q[2] - q[0]);
  const double rms = h->GetRMS();

  const int peak_bin = (n_ent >= 25.0) ? FindSmoothedPeakBin(h) : h->FindBin(median);
  const double peak_x = (n_ent >= 25.0) ? h->GetBinCenter(peak_bin) : median;
  const double peak_y = std::max(1.0, h->GetMaximum());

  double init_sigma = (q_sigma >= min_sigma) ? q_sigma : rms;
  if (init_sigma < min_sigma) init_sigma = min_sigma;
  init_sigma = std::clamp(init_sigma, min_sigma, max_sigma);

  const double x_lo_hist = h->GetXaxis()->GetXmin();
  const double x_hi_hist = h->GetXaxis()->GetXmax();
  const double mean_tol = std::max(3.0 * bin_w, 0.75 * init_sigma);
  const double mean_lo = std::max(x_lo_hist, peak_x - mean_tol);
  const double mean_hi = std::min(x_hi_hist, peak_x + mean_tol);

  const double amp_init = std::max(1.0, n_ent * bin_w / (std::sqrt(2.0 * TMath::Pi()) * init_sigma));
  const double amp_hi = std::max(peak_y * 5.0, amp_init * 5.0) + 1.0;

  // Stage 1: peak-centered core Poisson likelihood fit (isolates Gaussian core from distant tails)
  double fit_lo = x_lo_hist;
  double fit_hi = x_hi_hist;
  if (n_ent >= 25.0) {
    const double core_half = std::max(5.0 * bin_w, 3.0 * init_sigma);
    fit_lo = std::max(x_lo_hist, peak_x - core_half);
    fit_hi = std::min(x_hi_hist, peak_x + core_half);
  }
  f->SetRange(fit_lo, fit_hi);
  f->SetParameters(amp_init, peak_x, init_sigma);
  f->SetParLimits(0, 0.0, amp_hi);
  f->SetParLimits(1, mean_lo, mean_hi);
  f->SetParLimits(2, min_sigma, max_sigma);

  int status = h->Fit(f, "LQRBN0");
  double fit_mean = f->GetParameter(1);
  double fit_sigma = std::fabs(f->GetParameter(2));
  if (status % 1000 == 0 && fit_sigma >= min_sigma && fit_sigma <= max_sigma &&
      fit_mean >= mean_lo && fit_mean <= mean_hi) {
    f->SetParameter(2, fit_sigma);
    return;
  }

  // Stage 2: full-range Poisson likelihood recovery
  f->SetRange(x_lo_hist, x_hi_hist);
  f->SetParameters(amp_init, median, init_sigma);
  f->SetParLimits(0, 0.0, amp_hi);
  f->SetParLimits(1, std::max(x_lo_hist, median - mean_tol), std::min(x_hi_hist, median + mean_tol));
  f->SetParLimits(2, min_sigma, max_sigma);

  status = h->Fit(f, "LQBN0");
  fit_mean = f->GetParameter(1);
  fit_sigma = std::fabs(f->GetParameter(2));
  if (status % 1000 != 0 || fit_sigma < min_sigma || fit_sigma > max_sigma) {
    f->SetParameters(amp_init, median, init_sigma);
  } else {
    f->SetParameter(2, fit_sigma);
  }
}

// Measure uTPC T0 (rising edge) and Tmax (falling edge) directly from the hit_time
// distribution via a double Fermi-Dirac (boxcar) fit, mirroring experimental calibration.
static void MeasureHitTimeT0(TTree* intree) {
  if (!intree || intree->GetEntries() <= 0) return;
  TH1D h_ht("h_hit_time_t0", "h_hit_time_t0", 250, 0.0, 500.0);
  intree->Draw("hit_time>>h_hit_time_t0", "hit_type==1 && hit_time>0 && hit_time<500", "goff");
  // Detach stack histogram from gDirectory after Draw so TFile::Close never deletes it
  h_ht.SetDirectory(nullptr);
  if (h_ht.GetEntries() < 50) return;

  double probs[3] = {0.10, 0.50, 0.90};
  double q[3] = {0.0, 0.0, 0.0};
  h_ht.GetQuantiles(3, q, probs);
  const double span = std::max(20.0, q[2] - q[0]);
  const double lo = std::max(0.0, q[0] - span);
  const double hi = std::min(500.0, q[2] + span);
  const double hmax = h_ht.GetMaximum();

  TF1 fbox("f_hit_time_box", "[0]/((1+exp(-(x-[1])/[2]))*(1+exp((x-[3])/[4])))+[5]", lo, hi);
  fbox.SetParameters(hmax, q[0], 5.0, q[2], 5.0, 0.5);
  fbox.SetParLimits(0, 0.1 * hmax, 3.0 * hmax + 1.0);
  fbox.SetParLimits(1, lo, q[1]);
  fbox.SetParLimits(2, 0.5, 25.0);
  fbox.SetParLimits(3, q[1], hi);
  fbox.SetParLimits(4, 0.5, 25.0);
  fbox.SetParLimits(5, 0.0, 0.25 * hmax + 1.0);

  int status = h_ht.Fit(&fbox, "QBN0");
  if (status == 0) {
    const double t0 = fbox.GetParameter(1);
    const double tmax = fbox.GetParameter(3);
    const double dt = tmax - t0;
    TH1D h_gap_est("h_gap_est", "h_gap_est", 200, 0.0, 50.0);
    intree->Draw("ionio_posF[2]-ionio_posI[2]>>h_gap_est", "", "goff");
    h_gap_est.SetDirectory(nullptr);
    const double gap_est = (h_gap_est.GetEntries() > 0 && h_gap_est.GetMean() > 0.2) ? h_gap_est.GetMean() : 6.0;
    cout << Form("Hit-time boxcar fit: T0=%.2f ns (sig=%.2f), Tmax=%.2f ns (sig=%.2f), Tmid=%.2f ns, dT=%.2f ns, v_eff=%.4f mm/ns (gap=%.1f mm)",
                 t0, fbox.GetParameter(2), tmax, fbox.GetParameter(4),
                 0.5 * (t0 + tmax), dt, (dt > 1.0 ? gap_est / dt : 0.0), gap_est) << endl;
  }
}

static string GetDataDir() {
  const char* env = getenv("PARSIFAL_data");
  return (env && env[0] != '\0') ? string(env) : string("data");
}

bool Check_File(TString name, TTree* tree, TFile* file);

struct SignalCandidate {
  double res_cc;
  double res_tpc;
  bool has_tpc;
  double charge;
  int size;
  double time0;
  int tot_e;
};

void Run_i(string ifolder, int iangle, bool append = false) {
  const int folder = atoi(ifolder.c_str());
  const string data_dir = GetDataDir();
  ofstream outfile;
  outfile.open(Form("%s/%i/summary.txt", data_dir.c_str(), folder), append ? ios::app : ios::trunc);
  TString name_ang = Form("%s/%i/run_angle%i.root", data_dir.c_str(), folder, static_cast<int>(iangle));
  TFile* infile = new TFile(name_ang);
  TTree* intree = static_cast<TTree*>(infile->Get("tree"));

  if (Check_File(name_ang, intree, infile)) {
    const Long64_t n_total = intree->GetEntries();
    if (n_total > 0) {
      // Read detector pitch (and number of views) directly from the tree;
      // fall back to info_sim_angle*.txt when geo_pitch1 is not stored in tree.
      double geo_pitch1 = 0.4;
      int geo_numview = 1;
      const bool has_pitch_branch = (intree->GetBranch("geo_pitch1") != nullptr);
      if (has_pitch_branch) intree->SetBranchAddress("geo_pitch1", &geo_pitch1);
      if (intree->GetBranch("geo_numview")) intree->SetBranchAddress("geo_numview", &geo_numview);
      if (!has_pitch_branch) {
        ifstream info_in(Form("%s/%i/info_sim_angle%i.txt", data_dir.c_str(), folder, static_cast<int>(iangle)));
        string line;
        while (getline(info_in, line)) {
          if (line.find("Strip Pitch") != string::npos) {
            const size_t colon = line.find(':');
            if (colon != string::npos) {
              istringstream iss(line.substr(colon + 1));
              double val = 0.0;
              if (iss >> val && val > 0.0) {
                geo_pitch1 = val;
                break;
              }
            }
          }
        }
      }

      double ionio_posI[4] = {0.0, 0.0, 0.0, 0.0};
      double ionio_posF[4] = {0.0, 0.0, 0.0, 0.0};
      int tot_electron_gained = 0;
      std::vector<int>* cl_type = nullptr;
      std::vector<int>* cl_size = nullptr;
      std::vector<double>* cl_charge = nullptr;
      std::vector<double>* cl_time0 = nullptr;
      std::vector<double>* cl_posCC_X = nullptr;
      std::vector<double>* cl_posTPC_X = nullptr;
      std::vector<bool>* cl_high_Q = nullptr;

      intree->SetBranchAddress("ionio_positionI", ionio_posI);
      intree->SetBranchAddress("ionio_positionF", ionio_posF);
      intree->SetBranchAddress("tot_electron_gained", &tot_electron_gained);
      intree->SetBranchAddress("cluster1d_type", &cl_type);
      intree->SetBranchAddress("cluster1d_size", &cl_size);
      intree->SetBranchAddress("cluster1d_charge", &cl_charge);
      intree->SetBranchAddress("cluster1d_time0", &cl_time0);
      intree->SetBranchAddress("cluster1d_positionCC_X", &cl_posCC_X);
      intree->SetBranchAddress("cluster1d_positionTPC_X", &cl_posTPC_X);
      intree->SetBranchAddress("cluster1d_high_Q", &cl_high_Q);

      intree->GetEntry(0);
      const double pitch_mm = (geo_pitch1 > 0.0) ? geo_pitch1 : 0.4;
      const double pre_win_mm = std::max(5.0, 4.0 * pitch_mm);
      // Fine 10 um/bin histogram eliminates the legacy 35 um Gaussian sigma floor
      constexpr double res_bin_mm = 0.010;
      const int n_res_bins = static_cast<int>(std::llround(2.0 * pre_win_mm / res_bin_mm));
      const double cc_min_sigma = 0.5 * res_bin_mm; // 0.005 mm = 5 um

      TH1D h_CC_pre("h_CC_pre", "h_CC_pre", n_res_bins, -pre_win_mm, pre_win_mm);
      h_CC_pre.SetDirectory(nullptr);

      std::vector<SignalCandidate> cands;
      cands.reserve(static_cast<size_t>(n_total));
      double max_e_cand = 0.0;

      for (Long64_t ievt = 0; ievt < n_total; ++ievt) {
        intree->GetEntry(ievt);
        if (!cl_type || !cl_size || !cl_charge || !cl_time0 || !cl_posCC_X || !cl_posTPC_X || !cl_high_Q) {
          continue;
        }
        const double x_true = 0.5 * (ionio_posI[0] + ionio_posF[0]);
        const size_t ncl = cl_type->size();
        for (size_t ic = 0; ic < ncl; ++ic) {
          if (cl_type->at(ic) != 1) continue;
          if (cl_size->at(ic) <= 0) continue;
          if (!cl_high_Q->at(ic)) continue;
          const double res_cc = cl_posCC_X->at(ic) - x_true;
          if (std::fabs(res_cc) >= pre_win_mm) continue;
          const bool has_tpc = (cl_size->at(ic) >= 3 && cl_posTPC_X->at(ic) > -9000.0);
          const double res_tpc = has_tpc ? (cl_posTPC_X->at(ic) - x_true) : -9999.0;
          h_CC_pre.Fill(res_cc);
          cands.push_back({res_cc, res_tpc, has_tpc, cl_charge->at(ic), cl_size->at(ic), cl_time0->at(ic), tot_electron_gained});
          if (tot_electron_gained > max_e_cand) max_e_cand = static_cast<double>(tot_electron_gained);
        }
      }

      // Stage 1: fit pre-selected CC residual distribution to define signal window
      TF1 f_gaus_CC("f_gaus_CC", "gaus", -pre_win_mm, pre_win_mm);
      FitBoundedGaussian(&h_CC_pre, &f_gaus_CC, cc_min_sigma, 2.0);
      const double cc_mean_pre = f_gaus_CC.GetParameter(1);
      const double cc_sig_pre = std::fabs(f_gaus_CC.GetParameter(2));
      // Pure 5-sigma signal window around the pre-selected CC peak
      const double half_win_cc = NSIGMA_SIGNAL * cc_sig_pre;
      cout << Form("Signal cut (pitch=%.2f mm): abs(res_cc - %.4f) < %.4f mm (5sig=%.4f mm)",
                   pitch_mm, cc_mean_pre, half_win_cc, NSIGMA_SIGNAL * cc_sig_pre) << endl;

      // Stage 2: accumulate overflow-free exact statistics and fine-binned signal histograms
      const double max_e = (max_e_cand > 0.0) ? (1.05 * max_e_cand) : 1.0;
      TH1D h_tot_e("tot_e", "tot_e", 400, 0.0, max_e);
      h_tot_e.SetDirectory(nullptr);
      TH1D h_time0("h_time0", "h_time0", 250, 0.0, 500.0);
      h_time0.SetDirectory(nullptr);
      TH1D h_CC("h_CC", "h_CC", n_res_bins, -pre_win_mm, pre_win_mm);
      h_CC.SetDirectory(nullptr);
      TH1D h_TPC("h_TPC", "h_TPC", n_res_bins, -pre_win_mm, pre_win_mm);
      h_TPC.SetDirectory(nullptr);

      Long64_t n_sig = 0;
      Long64_t n_size1 = 0;
      Long64_t n_tpc = 0;
      Long64_t n_ratio = 0;
      double sum_qread = 0.0;
      double sum_ratioq = 0.0;
      double sum_size = 0.0;
      std::vector<double> sig_res_cc;
      sig_res_cc.reserve(cands.size());

      for (const auto& c : cands) {
        if (std::fabs(c.res_cc - cc_mean_pre) >= half_win_cc) continue;
        ++n_sig;
        if (c.size == 1) ++n_size1;
        sum_qread += c.charge;
        sum_size += static_cast<double>(c.size);
        if (c.tot_e > 0) {
          sum_ratioq += c.charge / (static_cast<double>(c.tot_e) * 1.6e-4);
          ++n_ratio;
        }
        h_tot_e.Fill(static_cast<double>(c.tot_e));
        if (c.time0 > 0.0 && c.time0 < 500.0) h_time0.Fill(c.time0);
        h_CC.Fill(c.res_cc);
        sig_res_cc.push_back(c.res_cc);
        if (c.has_tpc) {
          ++n_tpc;
          if (std::fabs(c.res_tpc) < pre_win_mm) h_TPC.Fill(c.res_tpc);
        }
      }

      const double mean_qread = (n_sig > 0) ? (sum_qread / static_cast<double>(n_sig)) : 0.0;
      const double mean_ratioq = (n_ratio > 0) ? (sum_ratioq / static_cast<double>(n_ratio)) : 0.0;
      const double mean_size = (n_sig > 0) ? (sum_size / static_cast<double>(n_sig)) : 0.0;

      // Induced charge MPV via bounded Poisson-likelihood Landau fit (accurate from N=10 to N=10^5)
      double qind_mpv = 0.0;
      if (h_tot_e.GetEntries() > 0) {
        TF1 f_landau("f_landau", "landau", 0.0, max_e);
        double lprobs[3] = {0.25, 0.50, 0.75};
        double lq[3] = {0.0, 0.0, 0.0};
        h_tot_e.GetQuantiles(3, lq, lprobs);
        const double bin_w_e = h_tot_e.GetBinWidth(1);
        const double init_scale = std::clamp((lq[2] - lq[0]) / 3.1, bin_w_e, 0.5 * max_e);
        const double init_mpv = (h_tot_e.GetEntries() >= 50 && h_tot_e.GetMaximum() >= 5.0)
                                    ? h_tot_e.GetBinCenter(FindSmoothedPeakBin(&h_tot_e))
                                    : std::clamp(lq[1] - 1.0 * init_scale, 0.05 * max_e, 0.95 * max_e);
        const double init_amp = std::max(1.0, h_tot_e.GetEntries() * bin_w_e / init_scale);
        f_landau.SetParameters(init_amp, init_mpv, init_scale);
        f_landau.SetParLimits(0, 0.0, std::max(init_amp, h_tot_e.GetMaximum()) * 20.0 + 1.0);
        f_landau.SetParLimits(1, 0.0, max_e);
        f_landau.SetParLimits(2, 0.5 * bin_w_e, max_e);
        const int fit_status = h_tot_e.Fit(&f_landau, "LQBN0");
        const double mpv_e = f_landau.GetParameter(1);
        if (fit_status % 1000 == 0 && mpv_e > 0.0 && mpv_e < max_e) qind_mpv = mpv_e * 1.6e-4;
        else qind_mpv = init_mpv * 1.6e-4;
      }

      // Time0 resolution
      TF1 f_gaus_time0("f_gaus_time0", "gaus", 0.0, 500.0);
      if (h_time0.GetEntries() >= 20) {
        const double pk_t0 = h_time0.GetBinCenter(h_time0.GetMaximumBin());
        const double lo_t0 = std::max(0.0, pk_t0 - 40.0);
        const double hi_t0 = std::min(500.0, pk_t0 + 40.0);
        f_gaus_time0.SetRange(lo_t0, hi_t0);
        f_gaus_time0.SetParameters(h_time0.GetMaximum(), pk_t0, 10.0);
        f_gaus_time0.SetParLimits(0, 0.0, h_time0.GetMaximum() * 5.0 + 1.0);
        f_gaus_time0.SetParLimits(1, std::max(lo_t0, pk_t0 - 15.0), std::min(hi_t0, pk_t0 + 15.0));
        f_gaus_time0.SetParLimits(2, 0.5 * h_time0.GetBinWidth(1), 40.0);
        const int t0_status = h_time0.Fit(&f_gaus_time0, "QBRN0");
        if (t0_status % 1000 != 0) {
          f_gaus_time0.SetRange(0.0, 500.0);
          FitBoundedGaussian(&h_time0, &f_gaus_time0, 0.5 * h_time0.GetBinWidth(1), 100.0);
        }
      } else {
        FitBoundedGaussian(&h_time0, &f_gaus_time0, 0.5 * h_time0.GetBinWidth(1), 100.0);
      }

      // Final CC (Gaussian core, double-Gaussian effective sigma, and exact unbinned RMS) and uTPC Gaussian core
      FitBoundedGaussian(&h_CC, &f_gaus_CC, cc_min_sigma, 2.0);
      TF1 f_gaus_TPC("f_gaus_TPC", "gaus", -pre_win_mm, pre_win_mm);
      FitBoundedGaussian(&h_TPC, &f_gaus_TPC, cc_min_sigma, 2.0);

      const double cc_res_um = std::fabs(f_gaus_CC.GetParameter(2)) * 1000.0;
      const double tpc_res_um = std::fabs(f_gaus_TPC.GetParameter(2)) * 1000.0;
      const double t0_res_ns = std::fabs(f_gaus_time0.GetParameter(2));
      const double cc_rms_um = (sig_res_cc.size() >= 2) ? (ComputeSampleStd(sig_res_cc) * 1000.0) : cc_res_um;

      // Double-Gaussian fit (shared mean) on pre-cut h_CC_pre within a fiducial +/-max(0.6 mm, 2*pitch)
      // window, paired with an unbinned distribution-shape study (size=1 fraction, excess kurtosis,
      // skewness, chi2/ndf). When residuals are flat-topped/box-like (wide pitch, size=1 dominated)
      // or the double-Gaussian fit fails, fall back cleanly to the fiducial RMS.
      double cc_dg_um = cc_res_um;
      if (h_CC_pre.GetEntries() >= 20) {
        const double h_max = std::max(1.0, h_CC_pre.GetMaximum());
        const double mu_init = f_gaus_CC.GetParameter(1);
        const double sigma_core_mm = std::fabs(f_gaus_CC.GetParameter(2));
        const double dg_half = std::min(pre_win_mm, std::max({0.8, 2.0 * pitch_mm, 4.0 * sigma_core_mm}));
        const double dg_lo = std::max(-pre_win_mm, mu_init - dg_half);
        const double dg_hi = std::min(pre_win_mm, mu_init + dg_half);

        // Unbinned fiducial residual moments and single-strip fraction in [dg_lo, dg_hi]
        std::vector<double> fid_res_cc;
        fid_res_cc.reserve(cands.size());
        Long64_t n_fid_size1 = 0;
        for (const auto& c : cands) {
          if (c.res_cc >= dg_lo && c.res_cc <= dg_hi) {
            fid_res_cc.push_back(c.res_cc);
            if (c.size == 1) ++n_fid_size1;
          }
        }
        const size_t n_fid = fid_res_cc.size();
        const double f_size1_fid = (n_fid > 0)
                                       ? (static_cast<double>(n_fid_size1) / static_cast<double>(n_fid))
                                       : ((n_sig > 0) ? (static_cast<double>(n_size1) / static_cast<double>(n_sig)) : 0.0);
        double fid_rms_um = cc_rms_um;
        double fid_skew = 0.0;
        double fid_kurt_ex = 0.0;
        if (n_fid >= 4) {
          double sum_x = 0.0;
          for (double x : fid_res_cc) sum_x += x;
          const double mean_x = sum_x / static_cast<double>(n_fid);
          double m2 = 0.0, m3 = 0.0, m4 = 0.0;
          for (double x : fid_res_cc) {
            const double d = x - mean_x;
            const double d2 = d * d;
            m2 += d2;
            m3 += d2 * d;
            m4 += d2 * d2;
          }
          const double inv_n = 1.0 / static_cast<double>(n_fid);
          const double var_sample = m2 / static_cast<double>(n_fid - 1);
          const double mu2 = m2 * inv_n;
          fid_rms_um = std::sqrt(std::max(0.0, var_sample)) * 1000.0;
          if (mu2 > 1e-18) {
            fid_skew = (m3 * inv_n) / std::pow(mu2, 1.5);
            fid_kurt_ex = (m4 * inv_n) / (mu2 * mu2) - 3.0; // Uniform box = -1.2, Gaussian = 0.0
          }
        }
        const double box_rms_um = pitch_mm * 1000.0 / std::sqrt(12.0);

        const double s_core_init = std::clamp(std::fabs(f_gaus_CC.GetParameter(2)), cc_min_sigma, 0.2);
        const double s_tail_init = std::clamp(std::max(3.0 * s_core_init, 0.090), 0.040, 0.350);
        const double s_tail_max  = std::max(std::max(1.5 * s_core_init, 0.040) + 0.020, std::min(0.400, dg_half));
        TF1 f_dg_CC("f_dg_CC",
                    "[0]*exp(-0.5*pow((x-[1])/[2],2)) + [3]*exp(-0.5*pow((x-[1])/[4],2)) + [5]",
                    dg_lo, dg_hi);
        f_dg_CC.SetParameters(0.8 * h_max, mu_init, s_core_init, 0.15 * h_max, s_tail_init, 0.02);
        f_dg_CC.SetParLimits(0, 0.0, 3.0 * h_max + 1.0);
        f_dg_CC.SetParLimits(1, std::max(dg_lo, mu_init - 0.1), std::min(dg_hi, mu_init + 0.1));
        f_dg_CC.SetParLimits(2, cc_min_sigma, std::max(3.0 * s_core_init, 0.100));
        f_dg_CC.SetParLimits(3, 0.0, 3.0 * h_max + 1.0);
        f_dg_CC.SetParLimits(4, std::max(1.5 * s_core_init, 0.040), s_tail_max);
        f_dg_CC.SetParLimits(5, 0.0, 0.5 * h_max + 1.0);
        const int dg_status = h_CC_pre.Fit(&f_dg_CC, "LQRN0");

        bool dg_converged = false;
        double dg_fit_um = -1.0;
        double dg_s1_um = 0.0, dg_s2_um = 0.0, dg_f1 = 0.0, dg_bg = 0.0;
        const int dg_ndf = f_dg_CC.GetNDF();
        const double dg_chi2_ndf = (dg_ndf > 0) ? (f_dg_CC.GetChisquare() / static_cast<double>(dg_ndf)) : -1.0;

        if (dg_status % 1000 == 0) {
          double a1 = f_dg_CC.GetParameter(0);
          double s1 = std::fabs(f_dg_CC.GetParameter(2));
          double a2 = f_dg_CC.GetParameter(3);
          double s2 = std::fabs(f_dg_CC.GetParameter(4));
          dg_bg = f_dg_CC.GetParameter(5);
          if (s1 > s2) {
            std::swap(s1, s2);
            std::swap(a1, a2);
          }
          const double area1 = a1 * s1;
          const double area2 = a2 * s2;
          const double area_tot = area1 + area2;
          if (area_tot > 0.0 && std::isfinite(s1) && std::isfinite(s2)) {
            const double f1 = area1 / area_tot;
            const double sig_eff = std::sqrt(f1 * s1 * s1 + (1.0 - f1) * s2 * s2);
            if (std::isfinite(sig_eff) && sig_eff > 0.0) {
              dg_converged = true;
              dg_fit_um = sig_eff * 1000.0;
              dg_s1_um = s1 * 1000.0;
              dg_s2_um = s2 * 1000.0;
              dg_f1 = f1;
            }
          }
        }

        const bool is_flat_top = (n_fid >= 20 && fid_kurt_ex < -0.50 && f_size1_fid >= 0.40);
        const bool is_dg_poor  = (!dg_converged) ||
                                 (dg_ndf > 0 && dg_chi2_ndf > 3.0 && (fid_kurt_ex < -0.35 || f_size1_fid >= 0.50));
        const char* dg_mode = "DG";
        if (is_flat_top) {
          cc_dg_um = fid_rms_um;
          dg_mode = "RMS_flat";
        } else if (is_dg_poor) {
          cc_dg_um = fid_rms_um;
          dg_mode = "RMS_dg_fail";
        } else {
          cc_dg_um = dg_fit_um;
        }

        cout << Form("[CCres_DG] angle=%d mode=%s N_fid=%zu f_size1=%.2f kurt=%.2f skew=%.2f "
                     "chi2/ndf=%.2f dg=%.1f um bg=%.3f rms_fid=%.1f um box=%.1f um",
                     iangle, dg_mode, n_fid, f_size1_fid, fid_kurt_ex, fid_skew,
                     dg_chi2_ndf, dg_fit_um, dg_bg, fid_rms_um, box_rms_um)
             << endl;
        if (std::string(dg_mode) != "DG") {
          cout << Form("  -> Distribution study: status=%d (f1=%.2f, s1=%.1f um, s2=%.1f um), "
                       "rms_fid/box=%.2f -> using fiducial RMS %.1f um",
                       dg_status, dg_f1, dg_s1_um, dg_s2_um,
                       (box_rms_um > 0.0 ? fid_rms_um / box_rms_um : 0.0), cc_dg_um)
               << endl;
        }
      }

      // Hit-time boxcar fit for T0 / Tmax diagnostic calibration (detach branch addresses first)
      intree->ResetBranchAddresses();
      MeasureHitTimeT0(intree);

      // Pitch-aware normal-incidence noise guard
      const double cc_noise_guard_um = std::max(500.0, 2.0 * pitch_mm * 1000.0 / std::sqrt(12.0));
      const float eff_pre_guard = static_cast<float>(n_sig) / static_cast<float>(n_total);
      float eff = eff_pre_guard;
      if (iangle == 0 && cc_res_um > cc_noise_guard_um) {
        cout << Form("  [NoiseGuard] run %i angle 0: CCres=%.1f um > %.1f um -> Eff %.3f -> 0.000",
                     folder, cc_res_um, cc_noise_guard_um, eff_pre_guard)
             << endl;
        eff = 0.0f;
      }
      const float tpc_frac = (n_sig > 0) ? static_cast<float>(n_tpc) / static_cast<float>(n_sig) : 0.0f;
      const float eff_tpc = eff * tpc_frac;

      // 12-column summary format (backward-compatible with 9-, 10-, and 11-column parsers):
      // Angle  QindMPV  Qread  RatioQ  Size  CCres  TPCres  T0res  Eff  Eff_TPC  CCres_RMS  CCres_DG
      outfile << Form("%i \t %.4f \t %.4f \t %.4f \t %.4f \t %.0f \t \t %.0f \t \t %.1f \t \t %.2f \t %.3f \t %.0f \t %.0f",
                      iangle, qind_mpv, mean_qread, mean_ratioq, mean_size,
                      cc_res_um, tpc_res_um, t0_res_ns, eff, eff_tpc, cc_rms_um, cc_dg_um)
              << endl;
    } else {
      cout << name_ang << " has no entries" << endl;
    }
  }
  delete infile;
}

int main(int argc, const char* argv[]) {
  if (argc < 2) {
    cerr << "RUN the analysis with the configuration ID" << endl;
    return 1;
  }
  if (argc < 3) {
    string folder = argv[1];
    const int n_angle = 7;
    int angles[n_angle] = {0, 5, 7, 10, 15, 20, 30};
    // Truncate summary file once before running all angles sequentially to avoid write races
    string data_dir = GetDataDir();
    ofstream(Form("%s/%i/summary.txt", data_dir.c_str(), atoi(folder.c_str())), ios::trunc).close();
    for (int iangle = 0; iangle < n_angle; iangle++) {
      cout << "RUN " << folder << " angle: " << angles[iangle] << endl;
      Run_i(folder, angles[iangle], true);
    }
  } else {
    string folder = argv[1];
    int angle = atoi(argv[2]);
    Run_i(folder, angle, false);
  }
  return 0;
}

bool Check_File(TString name, TTree* tree, TFile* file) {
  bool b1 = file->IsOpen();
  bool b2 = (tree != nullptr);
  bool b3 = b2 ? tree->IsFolder() : false;
  if (b1 && b2 && b3) {
    cout << "Init file " << name << endl;
    return true;
  }
  cout << "ERROR in file " << name << " " << b1 << b2 << b3 << endl;
  return false;
}
