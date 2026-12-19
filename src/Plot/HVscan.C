#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TMultiGraph.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

using namespace std;

// Global containers shared with Add_scan helpers
TMultiGraph *mg_QS, *mg_QE, *mg_QR, *mg_QT;
TMultiGraph *mg_gainQ, *mg_gainS, *mg_gainE, *mg_gainR, *mg_gainT;
TMultiGraph *mg_hvQ, *mg_hvS, *mg_hvE, *mg_hvR, *mg_hvT;
TLegend *leg, *leg_sim;

// Experimental reference datasets
const int kSizeAPV = 10;
const double q_exp_apv[kSizeAPV]   = {7.53333, 15.9, 20.2667, 32.75, 50.6, 60.5667, 83.9333, 97.6333, 124.217, 140.533};
const double s_exp_apv[kSizeAPV]   = {1.375, 1.83, 2.015, 2.405, 2.945, 3.215, 4.03, 4.45, 5.26, 5.75};
const double e_exp_apv[kSizeAPV]   = {0.52, 0.86, 0.93, 0.96, 0.95, 0.95, 0.94, 0.94, 0.94, 0.94};
const double r_exp_apv[kSizeAPV]   = {112, 68, 58, 56, 57, 59, 50, 50, 50, 50};
const double g_exp_apv[kSizeAPV]   = {460, 880, 1100, 1700, 2600, 3250, 5000, 6250, 9700, 12000};
const double hv_exp_apv[kSizeAPV]  = {520, 550, 560, 580, 600, 610, 630, 640, 660, 670};
const double eq_exp_apv[kSizeAPV]  = {0.7, 1.6, 2.0, 3.2, 5.1, 6.0, 8.4, 9.7, 12.4, 14.0};
const double es_exp_apv[kSizeAPV]  = {0.14, 0.18, 0.2, 0.24, 0.29, 0.32, 0.4, 0.45, 0.526, 0.575};
const double ee_exp_apv[kSizeAPV]  = {0.02, 0.02, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01};
const double er_exp_apv[kSizeAPV]  = {8, 3, 3, 3, 3, 2, 1, 1, 1, 1};
const double ehv_exp_apv[kSizeAPV] = {0};

const int kSizeTIGER = 15;
const double q_exp_tiger[kSizeTIGER]   = {10.53, 10.2, 9.9, 9.96, 10.35, 11.54, 14.56, 19.45, 27.14, 37.39, 50.32, 62.23, 73.54, 84.53, 97.87};
const double s_exp_tiger[kSizeTIGER]   = {1.08, 1.08, 1.1, 1.12, 1.12, 1.14, 1.23, 1.39, 1.58, 1.77, 2.01, 2.22, 2.5, 2.99, 3.77};
const double e_exp_tiger[kSizeTIGER]   = {0.049, 0.065, 0.102, 0.2, 0.37, 0.616, 0.816, 0.91, 0.943, 0.959, 0.968, 0.972, 0.973, 0.975, 0.974};
const double r_exp_tiger[kSizeTIGER]   = {255, 222, 121, 110, 108, 110, 108, 96, 71, 68, 64, 61, 66, 58, 75};
const double g_exp_tiger[kSizeTIGER]   = {33.1818, 51.3402, 79.4357, 122.906, 190.166, 294.232, 455.249, 704.38, 1089.85, 1686.26, 2609.04, 4036.82, 6245.94, 9663.98, 14952.5};
const double hv_exp_tiger[kSizeTIGER]  = {400, 420, 440, 460, 480, 500, 520, 540, 560, 580, 600, 620, 640, 660, 680};
const double ehv_exp_tiger[kSizeTIGER] = {0};

// TB2021 R_sq scan (APV25, p = 0.4 mm, HV = 660 V, G = 9700)
const int kSizeTB2021 = 3;
const double x_exp_tb2021[kSizeTB2021]  = {10.0, 40.0, 80.0}; // R_sq [MOhm/sq]
const double ex_exp_tb2021[kSizeTB2021] = {0.0, 0.0, 0.0};
const double q_exp_tb2021[kSizeTB2021]  = {124.2, 124.2, 124.2}; // Nominal 660 V APV25 cluster charge [fC]
const double eq_exp_tb2021[kSizeTB2021] = {12.4, 12.4, 12.4};
const double s_exp_tb2021[kSizeTB2021]  = {5.70, 5.20, 5.20};
const double es_exp_tb2021[kSizeTB2021] = {0.50, 0.50, 0.50};
const double e_exp_tb2021[kSizeTB2021]  = {0.94, 0.94, 0.94};
const double ee_exp_tb2021[kSizeTB2021] = {0.02, 0.02, 0.02};
const double r_exp_tb2021[kSizeTB2021]  = {45.0, 45.0, 45.0}; // Total resolution with sigma_tel = 30 um [um]
const double er_exp_tb2021[kSizeTB2021] = {5.0, 5.0, 5.0};

// TB2022 strip pitch scan (APV25, HV = 680 V, R_sq ~ 32.5 MOhm/sq)
const int kSizeTB2022 = 4;
const double x_exp_tb2022[kSizeTB2022]  = {0.4, 0.8, 1.2, 1.6}; // Strip pitch [mm]
const double ex_exp_tb2022[kSizeTB2022] = {0.0, 0.0, 0.0, 0.0};
const double q_exp_tb2022[kSizeTB2022]  = {175.0, 120.0, 100.0, 84.0};
const double eq_exp_tb2022[kSizeTB2022] = {17.5, 12.0, 10.0, 8.4};
const double s_exp_tb2022[kSizeTB2022]  = {6.00, 3.35, 2.45, 1.85};
const double es_exp_tb2022[kSizeTB2022] = {0.60, 0.34, 0.25, 0.19};
const double e_exp_tb2022[kSizeTB2022]  = {0.94, 0.95, 0.96, 0.96};
const double ee_exp_tb2022[kSizeTB2022] = {0.02, 0.02, 0.02, 0.02};
const double r_exp_tb2022[kSizeTB2022]  = {56.0, 124.0, 225.0, 310.0}; // Total resolution with telescope [um]
const double er_exp_tb2022[kSizeTB2022] = {5.0, 10.0, 15.0, 20.0};

// TB2021 full HV scan (4 chambers: 10, 40, 80(1), 80(2) MOhm/sq; HV = 520..660 V; Q converted via 30 ADC/fC)
const int kSizeTB2021HV = 6;
const double hv_exp_tb2021_hv[kSizeTB2021HV]  = {520, 550, 610, 630, 640, 660};
const double ehv_exp_tb2021_hv[kSizeTB2021HV] = {0};
const double q_exp_tb2021_hv[4][kSizeTB2021HV] = {
  {7.0, 19.0, 54.3, 80.0,  92.3, 126.0}, // 10 MOhm/sq
  {6.7, 19.3, 55.0, 80.0,  91.7, 119.3}, // 40 MOhm/sq
  {7.0, 21.0, 63.7, 88.3, 102.0, 129.3}, // 80 MOhm/sq (1)
  {6.7, 19.7, 58.7, 80.0,  94.0, 120.0}  // 80 MOhm/sq (2)
};
const double s_exp_tb2021_hv[4][kSizeTB2021HV] = {
  {1.57, 2.50, 4.03, 4.76, 5.06, 5.75},
  {1.48, 2.11, 3.24, 4.11, 4.43, 5.15},
  {1.38, 2.02, 3.24, 4.16, 4.57, 5.36},
  {1.37, 2.02, 3.21, 3.92, 4.36, 5.16}
};
const double e_exp_tb2021_hv[4][kSizeTB2021HV] = {
  {0.585, 0.960, 0.960, 0.940, 0.955, 0.945},
  {0.895, 0.975, 0.960, 0.950, 0.950, 0.945},
  {0.920, 0.975, 0.960, 0.945, 0.940, 0.940},
  {0.920, 0.960, 0.960, 0.945, 0.950, 0.935}
};
const double r_exp_tb2021_hv[4][kSizeTB2021HV] = {
  {89.0, 52.0, 34.0, 29.0, 29.0, 29.0},
  {79.0, 40.0, 42.0, 35.0, 32.0, 29.0},
  {86.0, 46.0, 48.0, 41.0, 37.0, 35.0},
  {86.0, 43.0, 46.0, 40.0, 38.0, 36.0}
};
const char* lbl_tb2021_hv[4] = {"EXP 10 M#Omega", "EXP 40 M#Omega", "EXP 80 M#Omega (1)", "EXP 80 M#Omega (2)"};
const int col_tb2021_hv[4]   = {kBlack, kBlue + 1, kMagenta + 1, kOrange + 1};

// TB2022 full HV scan (4 pitches: 0.4, 0.8, 1.2, 1.6 mm; HV = 520..680 V)
const int kSizeTB2022HV = 9;
const double hv_exp_tb2022_hv[kSizeTB2022HV]  = {520, 540, 560, 580, 600, 620, 640, 660, 680};
const double ehv_exp_tb2022_hv[kSizeTB2022HV] = {0};
const double q_exp_tb2022_hv[4][kSizeTB2022HV] = {
  { 8.5, 13.0, 20.0, 33.5, 52.0, 77.0, 105.0, 133.5, 176.5}, // p = 0.4 mm
  { 8.5, 10.0, 15.0, 23.0, 37.0, 55.0,  76.5,  98.5, 120.5}, // p = 0.8 mm
  {13.5, 14.0, 15.0, 21.5, 33.5, 49.0,  66.0,  84.5, 100.5}, // p = 1.2 mm
  {15.0, 15.0, 15.0, 19.0, 27.0, 39.5,  54.5,  70.0,  84.0}  // p = 1.6 mm
};
const double s_exp_tb2022_hv[4][kSizeTB2022HV] = {
  {1.48, 1.73, 2.15, 2.70, 3.24, 3.76, 4.25, 4.68, 6.00},
  {1.16, 1.18, 1.24, 1.42, 1.68, 1.98, 2.43, 2.88, 3.35},
  {1.15, 1.15, 1.13, 1.20, 1.34, 1.50, 1.71, 2.02, 2.45},
  {1.17, 1.16, 1.12, 1.12, 1.19, 1.30, 1.43, 1.57, 1.80}
};
const double e_exp_tb2022_hv[4][kSizeTB2022HV] = {
  {0.510, 0.800, 0.940, 0.970, 0.980, 0.980, 0.980, 0.980, 0.980},
  {0.285, 0.605, 0.850, 0.950, 0.975, 0.980, 0.980, 0.975, 0.970},
  {0.140, 0.390, 0.705, 0.895, 0.970, 0.975, 0.980, 0.975, 0.970},
  {0.080, 0.200, 0.515, 0.815, 0.940, 0.955, 0.975, 0.970, 0.965}
};
const double r_exp_tb2022_hv[4][kSizeTB2022HV] = {
  {110.0,  86.0,  68.0,  60.0,  59.0,  57.0,  55.0,  55.0,  55.0},
  {215.0, 210.0, 205.0, 190.0, 155.0, 139.0, 130.0, 127.0, 124.0},
  {325.0, 290.0, 283.0, 279.0, 264.0, 265.0, 250.0, 240.0, 232.0},
  {453.0, 388.0, 362.0, 372.0, 370.0, 360.0, 336.0, 320.0, 314.0}
};
const char* lbl_tb2022_hv[4] = {"EXP p=0.4 mm", "EXP p=0.8 mm", "EXP p=1.2 mm", "EXP p=1.6 mm"};
const int col_tb2022_hv[4]   = {kBlue + 1, kRed + 1, kMagenta + 1, kOrange + 1};

static string TrimStr(const string& s) {
  size_t a = s.find_first_not_of(" \t\r\n");
  if (a == string::npos) return "";
  size_t b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

static bool TryParseInt(const string& s, int& out) {
  try {
    size_t pos = 0;
    int val = stoi(s, &pos);
    if (pos == s.size()) {
      out = val;
      return true;
    }
  } catch (...) {
  }
  return false;
}

static vector<string> SplitStr(const string& s, char delim) {
  vector<string> out;
  stringstream ss(s);
  string item;
  while (getline(ss, item, delim)) {
    string t = TrimStr(item);
    if (!t.empty()) out.push_back(t);
  }
  return out;
}

// Parse run specification such as "2750-2759" or "2750,2751,2752"
static vector<int> ParseRunList(const string& spec) {
  vector<int> runs;
  for (const string& part : SplitStr(spec, ',')) {
    size_t dash = part.find('-');
    if (dash != string::npos) {
      int r0 = stoi(part.substr(0, dash));
      int r1 = stoi(part.substr(dash + 1));
      int step = (r1 >= r0) ? 1 : -1;
      for (int r = r0; r != r1 + step; r += step) runs.push_back(r);
    } else {
      runs.push_back(stoi(part));
    }
  }
  return runs;
}

// Auto-detect number of simulated events from info_sim_angle0.txt if available
static int DetectEventCount(const TString& data_dir, int run_id, int fallback_nevt) {
  TString info_path = Form("%s/%d/info_sim_angle0.txt", data_dir.Data(), run_id);
  ifstream f(info_path.Data());
  if (!f.good()) return fallback_nevt;
  string line;
  while (getline(f, line)) {
    if (line.find("Number of Events") != string::npos) {
      size_t col = line.find(':');
      if (col != string::npos) {
        try {
          int n = stoi(TrimStr(line.substr(col + 1)));
          if (n > 0) return n;
        } catch (...) {
        }
      }
    }
  }
  return fallback_nevt;
}

// Auto-detect strip pitch [mm] from info_sim_angle0.txt if available
static double DetectStripPitch(const TString& data_dir, int run_id, double fallback_pitch) {
  TString info_path = Form("%s/%d/info_sim_angle0.txt", data_dir.Data(), run_id);
  ifstream f(info_path.Data());
  if (!f.good()) return fallback_pitch;
  string line;
  while (getline(f, line)) {
    if (line.find("Strip Pitch") != string::npos) {
      size_t col = line.find(':');
      if (col != string::npos) {
        try {
          double p = stod(TrimStr(line.substr(col + 1)));
          if (p > 0.0) return p;
        } catch (...) {
        }
      }
    }
  }
  return fallback_pitch;
}

// Statistical uncertainties measured directly from run_angle0.root for a single run
struct RunStatErrors {
  bool valid = false;
  int n_total = 0;
  int n_sig = 0;
  double eq_read = 0.0;   // SEM of cluster1d_charge [fC]
  double esize = 0.0;     // SEM of cluster1d_size
  double erms_um = 0.0;   // Unbinned sample-std error (kurtosis-aware) [um]
  double rms_um = 0.0;    // Unbinned residual RMS [um]
};

// Single-pass measurement of statistical error bars from run_angle0.root
// using the same signal selection as main_ana.C (cluster1d_size>0, type==1, high_Q, |dx|<cut_mm)
static RunStatErrors MeasureRunErrors(const TString& data_dir, int run_id, int min_entries = 5) {
  RunStatErrors out;
  TString root_path = Form("%s/%d/run_angle0.root", data_dir.Data(), run_id);
  TFile f(root_path.Data(), "READ");
  if (f.IsZombie()) return out;
  TTree* t = dynamic_cast<TTree*>(f.Get("tree"));
  if (!t || t->GetEntries() <= 0) return out;

  const double pitch = DetectStripPitch(data_dir, run_id, 0.4);
  const double cut_mm = max(0.5, 0.75 * pitch);

  double ionio_posI[3] = {0, 0, 0};
  double ionio_posF[3] = {0, 0, 0};
  vector<int>* cl_type = nullptr;
  vector<int>* cl_size = nullptr;
  vector<double>* cl_charge = nullptr;
  vector<double>* cl_posCC_X = nullptr;
  vector<bool>* cl_high_Q = nullptr;

  t->SetBranchAddress("ionio_positionI", ionio_posI);
  t->SetBranchAddress("ionio_positionF", ionio_posF);
  t->SetBranchAddress("cluster1d_type", &cl_type);
  t->SetBranchAddress("cluster1d_size", &cl_size);
  t->SetBranchAddress("cluster1d_charge", &cl_charge);
  t->SetBranchAddress("cluster1d_positionCC_X", &cl_posCC_X);
  t->SetBranchAddress("cluster1d_high_Q", &cl_high_Q);

  vector<double> v_q, v_s, v_dx;
  const Long64_t n_entries = t->GetEntries();
  out.n_total = static_cast<int>(n_entries);
  v_q.reserve(n_entries);
  v_s.reserve(n_entries);
  v_dx.reserve(n_entries);

  for (Long64_t i = 0; i < n_entries; ++i) {
    t->GetEntry(i);
    if (!cl_type || !cl_size || !cl_charge || !cl_posCC_X || !cl_high_Q) continue;
    const double x_true = 0.5 * (ionio_posI[0] + ionio_posF[0]);
    const size_t ncl = cl_size->size();
    for (size_t c = 0; c < ncl; ++c) {
      if ((*cl_size)[c] <= 0 || (*cl_type)[c] != 1 || !(*cl_high_Q)[c]) continue;
      const double dx = (*cl_posCC_X)[c] - x_true;
      if (fabs(dx) < cut_mm) {
        v_q.push_back((*cl_charge)[c]);
        v_s.push_back(static_cast<double>((*cl_size)[c]));
        v_dx.push_back(dx);
      }
      break;
    }
  }
  t->ResetBranchAddresses();

  const size_t n = v_q.size();
  out.n_sig = static_cast<int>(n);
  if (static_cast<int>(n) < min_entries) return out;

  auto calc_sem = [](const vector<double>& v) -> double {
    const size_t m = v.size();
    if (m < 2) return 0.0;
    double mean = 0.0;
    for (double x : v) mean += x;
    mean /= static_cast<double>(m);
    double sum2 = 0.0;
    for (double x : v) {
      const double d = x - mean;
      sum2 += d * d;
    }
    const double var = sum2 / static_cast<double>(m - 1);
    return sqrt(max(0.0, var) / static_cast<double>(m));
  };

  out.eq_read = calc_sem(v_q);
  out.esize   = calc_sem(v_s);

  // Unbinned residual RMS and kurtosis-aware standard error: SE(s) = s * sqrt((2 + kurt_ex) / (4*n))
  double mean_dx = 0.0;
  for (double x : v_dx) mean_dx += x;
  mean_dx /= static_cast<double>(n);
  double m2 = 0.0, m4 = 0.0;
  for (double x : v_dx) {
    const double d = x - mean_dx;
    const double d2 = d * d;
    m2 += d2;
    m4 += d2 * d2;
  }
  const double var_dx = m2 / static_cast<double>(n - 1);
  const double mu2 = m2 / static_cast<double>(n);
  const double s_mm = sqrt(max(0.0, var_dx));
  double kurt_ex = 0.0;
  if (mu2 > 1e-18) {
    kurt_ex = (m4 / static_cast<double>(n)) / (mu2 * mu2) - 3.0;
  }
  const double factor = max(0.2, 2.0 + kurt_ex) / (4.0 * static_cast<double>(n));
  out.rms_um  = s_mm * 1000.0;
  out.erms_um = out.rms_um * sqrt(factor);
  out.valid   = true;
  return out;
}

static TGraphErrors* MakeStyledGraph(int n, const double* x, const double* y,
                                     const double* ex, const double* ey,
                                     int color, int marker_style = 20) {
  TGraphErrors* g = new TGraphErrors(n, x, y, ex, ey);
  g->SetLineColor(color);
  g->SetLineWidth(2);
  g->SetMarkerStyle(marker_style);
  g->SetMarkerSize(1.2);
  g->SetMarkerColor(color);
  return g;
}

static void Add_scan_runs(const vector<int>& runs,
                          const double* g_ref, const double* hv_ref,
                          const double* q_exp, const double* s_exp,
                          const double* e_exp, const double* r_exp,
                          int n_ref, int n_evt_override,
                          int color, int marker_style,
                          const string& legenda, const TString& data_dir,
                          double& t0_max,
                          double min_hv_res = 0.0,
                          bool use_res_rms = false,
                          bool use_res_dg = false,
                          double sigma_tel_um = 30.0) {
  cout << "---------------------" << endl;
  cout << legenda << endl;
  vector<double> v_g, v_eg, v_hv, v_ehv;
  vector<double> v_q, v_s, v_e, v_eq, v_es, v_ee;
  vector<double> v_rq, v_req, v_rg, v_reg, v_rhv, v_rehv, v_r, v_er;
  vector<double> v_tq, v_teq, v_tg, v_teg, v_thv, v_tehv, v_t0, v_et0;

  double sum_q_rel2 = 0.0, sum_s2 = 0.0, sum_e2 = 0.0, sum_r2 = 0.0;
  int n_q_rel = 0, n_pts = 0, n_r = 0;

  int limit = min(static_cast<int>(runs.size()), n_ref);
  for (int idx = 0; idx < limit; ++idx) {
    int i_run = runs[idx];
    TString filename = Form("%s/%i/summary.txt", data_dir.Data(), i_run);
    ifstream file(filename.Data());
    if (!file.good()) {
      cout << "WARNING: missing " << filename << ", skipping run " << i_run << endl;
      continue;
    }
    float Angle, Qind_MPV, Qread, RatioQ, Size, CCres, TPCres, T0res, Eff;
    float Eff_TPC = -1.0f, CCres_RMS = -1.0f, CCres_DG = -1.0f;
    if (!(file >> Angle >> Qind_MPV >> Qread >> RatioQ >> Size >> CCres >> TPCres >> T0res >> Eff)) {
      cout << "WARNING: malformed " << filename << ", skipping run " << i_run << endl;
      continue;
    }
    bool has_summary_rms = false;
    bool has_summary_dg = false;
    if (file >> Eff_TPC >> CCres_RMS) {
      has_summary_rms = (CCres_RMS > 0.0f && CCres_RMS < 1999.0f);
      if (file >> CCres_DG) {
        has_summary_dg = (CCres_DG > 0.0f && CCres_DG < 1999.0f);
      }
    }
    RunStatErrors stat = MeasureRunErrors(data_dir, i_run);
    int n_evt = (n_evt_override > 0)
                    ? n_evt_override
                    : (stat.n_total > 0 ? stat.n_total : DetectEventCount(data_dir, i_run, 1000));
    const double n_eff = (stat.n_sig > 1)
                             ? static_cast<double>(stat.n_sig)
                             : max(static_cast<double>(Eff) * max(n_evt, 1), 1.0);

    // Measured statistical uncertainties (fallback to analytic estimates if ROOT tree unavailable)
    const double eq_val = stat.valid ? stat.eq_read : (Qread * 0.05);
    const double es_val = stat.valid ? stat.esize : (Size * 0.05);
    const double ee_val = sqrt(max(Eff * (1.0f - Eff), 0.0f) / max(n_evt, 1));
    const double et0_val = (Eff > 0.0f && T0res > 0.0f) ? (T0res / sqrt(2.0 * max(n_eff - 1.0, 1.0))) : 0.0;

    // Compute active resolution metric (Gaussian core, double-Gaussian effective sigma, or RMS)
    double res_val = CCres;
    double res_err = CCres / sqrt(2.0 * max(n_eff - 1.0, 1.0));
    bool res_ok = (Eff > 0.0f && CCres > 0.0f && CCres < 1999.0f);
    if (use_res_dg && Eff > 0.0f) {
      if (has_summary_dg) {
        res_val = CCres_DG;
        res_err = res_val / sqrt(2.0 * max(n_eff - 1.0, 1.0));
        res_ok = true;
      } else if (has_summary_rms) {
        res_val = CCres_RMS;
        res_err = stat.valid ? stat.erms_um : (res_val / sqrt(2.0 * max(n_eff - 1.0, 1.0)));
        res_ok = true;
      }
    } else if (use_res_rms && Eff > 0.0f) {
      if (has_summary_rms) {
        res_val = CCres_RMS;
        res_err = stat.valid ? stat.erms_um : (res_val / sqrt(2.0 * max(n_eff - 1.0, 1.0)));
        res_ok = true;
      } else if (stat.valid) {
        res_val = stat.rms_um;
        res_err = stat.erms_um;
        res_ok = true;
      }
    }
    if (res_ok && sigma_tel_um > 0.0) {
      const double res_raw = res_val;
      res_val = sqrt(res_raw * res_raw + sigma_tel_um * sigma_tel_um);
      res_err = (res_val > 0.0) ? (res_err * res_raw / res_val) : res_err;
    }

    const char* res_lbl = use_res_dg ? "  R_dg=" : (use_res_rms ? "  R_rms=" : "  R=");
    cout << i_run << " (HV=" << fixed << setprecision(0) << hv_ref[idx] << " V)"
         << "  Q=" << setprecision(2) << Qread << "+/-" << eq_val
         << "  S=" << setprecision(3) << Size << "+/-" << es_val
         << res_lbl << setprecision(1) << (res_ok ? res_val : CCres) << "+/-" << res_err
         << "  T0=" << setprecision(1) << T0res << "+/-" << et0_val << " ns"
         << "  E=" << setprecision(3) << Eff << "+/-" << ee_val << endl;

    v_g.push_back(g_ref[idx]);
    v_eg.push_back(0.0);
    v_hv.push_back(hv_ref[idx]);
    v_ehv.push_back(0.0);
    v_q.push_back(Qread);
    v_eq.push_back(eq_val);
    v_s.push_back(Size);
    v_es.push_back(es_val);
    v_e.push_back(Eff);
    v_ee.push_back(ee_val);
    if (hv_ref[idx] >= min_hv_res && res_ok) {
      v_rq.push_back(Qread);
      v_req.push_back(eq_val);
      v_rg.push_back(g_ref[idx]);
      v_reg.push_back(0.0);
      v_rhv.push_back(hv_ref[idx]);
      v_rehv.push_back(0.0);
      v_r.push_back(res_val);
      v_er.push_back(res_err);
    }

    if (Eff > 0.0f && T0res > 0.0f) {
      v_tq.push_back(Qread);
      v_teq.push_back(eq_val);
      v_tg.push_back(g_ref[idx]);
      v_teg.push_back(0.0);
      v_thv.push_back(hv_ref[idx]);
      v_tehv.push_back(0.0);
      v_t0.push_back(T0res);
      v_et0.push_back(et0_val);
      t0_max = max(t0_max, static_cast<double>(T0res));
    }

    if (q_exp && s_exp && e_exp && r_exp) {
      if (q_exp[idx] > 0 && Eff > 0.0f) {
        double dq = (Qread - q_exp[idx]) / q_exp[idx];
        sum_q_rel2 += dq * dq;
        n_q_rel++;
      }
      sum_s2 += (Size - s_exp[idx]) * (Size - s_exp[idx]);
      sum_e2 += (Eff - e_exp[idx]) * (Eff - e_exp[idx]);
      if (hv_ref[idx] >= min_hv_res && res_ok) {
        sum_r2 += (res_val - r_exp[idx]) * (res_val - r_exp[idx]);
        n_r++;
      }
      n_pts++;
    }
  }

  int n = static_cast<int>(v_q.size());
  if (n == 0) {
    cout << "ERROR: no valid runs found for '" << legenda << "'" << endl;
    return;
  }

  if (q_exp && n_pts > 0) {
    cout << "  -> RMSE vs Exp (" << n_pts << " pts" << (n_r != n_pts ? Form(", %d R-pts", n_r) : "") << "): "
         << "Q_rel=" << fixed << setprecision(2) << (n_q_rel ? 100.0 * sqrt(sum_q_rel2 / n_q_rel) : 0.0) << "%  "
         << "S_RMSE=" << setprecision(3) << sqrt(sum_s2 / n_pts) << "  "
         << "R_RMSE=" << setprecision(1) << (n_r > 0 ? sqrt(sum_r2 / n_r) : 0.0) << " um  "
         << "E_RMSE=" << setprecision(3) << sqrt(sum_e2 / n_pts) << endl;
  }

  TGraphErrors* g_QS = MakeStyledGraph(n, v_q.data(), v_s.data(), v_eq.data(), v_es.data(), color, marker_style);
  mg_QS->Add(g_QS);
  mg_QE->Add(MakeStyledGraph(n, v_q.data(), v_e.data(), v_eq.data(), v_ee.data(), color, marker_style));
  mg_gainQ->Add(MakeStyledGraph(n, v_g.data(), v_q.data(), v_eg.data(), v_eq.data(), color, marker_style));
  mg_gainS->Add(MakeStyledGraph(n, v_g.data(), v_s.data(), v_eg.data(), v_es.data(), color, marker_style));
  mg_gainE->Add(MakeStyledGraph(n, v_g.data(), v_e.data(), v_eg.data(), v_ee.data(), color, marker_style));
  mg_hvQ->Add(MakeStyledGraph(n, v_hv.data(), v_q.data(), v_ehv.data(), v_eq.data(), color, marker_style));
  mg_hvS->Add(MakeStyledGraph(n, v_hv.data(), v_s.data(), v_ehv.data(), v_es.data(), color, marker_style));
  mg_hvE->Add(MakeStyledGraph(n, v_hv.data(), v_e.data(), v_ehv.data(), v_ee.data(), color, marker_style));

  int nr = static_cast<int>(v_r.size());
  if (nr > 0) {
    mg_QR->Add(MakeStyledGraph(nr, v_rq.data(), v_r.data(), v_req.data(), v_er.data(), color, marker_style));
    mg_gainR->Add(MakeStyledGraph(nr, v_rg.data(), v_r.data(), v_reg.data(), v_er.data(), color, marker_style));
    mg_hvR->Add(MakeStyledGraph(nr, v_rhv.data(), v_r.data(), v_rehv.data(), v_er.data(), color, marker_style));
  }

  int nt = static_cast<int>(v_t0.size());
  if (nt > 0) {
    TGraphErrors* g_QT = MakeStyledGraph(nt, v_tq.data(), v_t0.data(), v_teq.data(), v_et0.data(), color, marker_style);
    mg_QT->Add(g_QT);
    mg_gainT->Add(MakeStyledGraph(nt, v_tg.data(), v_t0.data(), v_teg.data(), v_et0.data(), color, marker_style));
    mg_hvT->Add(MakeStyledGraph(nt, v_thv.data(), v_t0.data(), v_tehv.data(), v_et0.data(), color, marker_style));
    leg_sim->AddEntry(g_QT, legenda.c_str(), "lp");
  }

  leg->AddEntry(g_QS, legenda.c_str(), "lp");
}

static void DrawPage(TCanvas* c1, TMultiGraph* mg, const char* title,
                     const char* xtitle, const char* ytitle,
                     double xmin, double xmax, double ymin, double ymax,
                     const TString& pdf_arg, bool legend_left = false,
                     TLegend* active_leg = nullptr) {
  if (!active_leg) active_leg = leg;
  mg->Draw("APL");
  mg->GetXaxis()->SetLimits(xmin, xmax);
  mg->GetXaxis()->SetRangeUser(xmin, xmax);
  mg->GetYaxis()->SetRangeUser(ymin, ymax);
  mg->SetTitle(title);
  mg->GetXaxis()->SetTitle(xtitle);
  mg->GetYaxis()->SetTitle(ytitle);
  mg->GetXaxis()->SetNdivisions(16);
  mg->GetYaxis()->SetNdivisions(16);
  if (legend_left) {
    active_leg->SetX1NDC(0.13);
    active_leg->SetX2NDC(0.51);
  } else {
    active_leg->SetX1NDC(0.50);
    active_leg->SetX2NDC(0.88);
  }
  active_leg->Draw();
  c1->Modified();
  c1->Update();
  c1->SaveAs(pdf_arg, "pdf");
}

// Run from repository root or from src/Plot/:
//   Default scan (APV 30-39, TIGER 10-24, or TORA 50-59):
//     root -l -b -q 'src/Plot/HVscan.C("APV")'
//     root -l -b -q 'src/Plot/HVscan.C("TORA")'
//   Single custom scan:
//     root -l -b -q 'src/Plot/HVscan.C("APV", "2750-2759:Riegler8 (1k)", "Riegler8_1k")'
//   Overlay multiple scans (semicolon-separated "runs[:label[:rootColor]]"):
//     root -l -b -q 'src/Plot/HVscan.C("APV", "30-39:Baseline;2750-2759:Riegler8 (1k)", "cmp")'
void HVscan(TString mode = "APV",
            TString scans = "",
            TString tag = "",
            TString data_dir = "",
            TString out_dir = "",
            int n_evt_err = 0,
            bool plot_exp = true,
            double min_hv_res = 0.0,
            double res_ymax = 400.0,
            bool use_res_rms = false,
            double hv_xmin = 380.0,
            bool use_res_dg = false,
            double sigma_tel_um = 30.0) {
  mode.ToUpper();
  // Disable experimental data overlay automatically when no exp dataset exists (TORA)
  if (mode == "TORA") plot_exp = false;
  // Use pitch-aware double-Gaussian resolution by default for wide-pitch TB2022 scans
  if ((mode == "TB2022" || mode == "TB2022_HV") && !use_res_rms) use_res_dg = true;
  cout << "HV scan plot macro - mode: " << mode
       << " (plot_exp=" << (plot_exp ? "true" : "false") << ")" << endl;

  // Auto-resolve data/ and pdf/ whether invoked from repo root or from src/Plot/
  if (data_dir.IsNull()) {
    data_dir = (gSystem->AccessPathName("data") == 0) ? "data" : "../../data";
  }
  if (out_dir.IsNull()) {
    out_dir = (gSystem->AccessPathName("data") == 0) ? "pdf" : "../../pdf";
  }
  gSystem->mkdir(out_dir.Data(), true);

  mg_QS = new TMultiGraph();
  mg_QE = new TMultiGraph();
  mg_QR = new TMultiGraph();
  mg_QT = new TMultiGraph();
  mg_gainQ = new TMultiGraph();
  mg_gainS = new TMultiGraph();
  mg_gainE = new TMultiGraph();
  mg_gainR = new TMultiGraph();
  mg_gainT = new TMultiGraph();
  mg_hvQ = new TMultiGraph();
  mg_hvS = new TMultiGraph();
  mg_hvE = new TMultiGraph();
  mg_hvR = new TMultiGraph();
  mg_hvT = new TMultiGraph();

  // Parse scan specs upfront to size the legends cleanly
  if (scans.IsNull()) {
    if (mode == "APV") {
      scans = "30-39:Simulated data - APV (30-39)";
    } else if (mode == "TIGER") {
      scans = "10-24:Simulated data - TIGER (10-24)";
    } else if (mode == "TORA") {
      scans = "50-59:Simulated data - TORA (50-59)";
    }
  }
  vector<string> scan_specs = SplitStr(scans.Data(), ';');
  int n_leg_entries = static_cast<int>(scan_specs.size()) + (plot_exp ? 1 : 0);
  double leg_y1 = max(0.55, 0.88 - 0.055 * max(1, n_leg_entries));
  leg = new TLegend(0.50, leg_y1, 0.88, 0.88);
  leg->SetFillColorAlpha(kWhite, 0.85);

  double leg_sim_y1 = max(0.58, 0.88 - 0.055 * max(1, static_cast<int>(scan_specs.size())));
  leg_sim = new TLegend(0.50, leg_sim_y1, 0.88, 0.88);
  leg_sim->SetFillColorAlpha(kWhite, 0.85);

  const double *g_ref = nullptr, *hv_ref = nullptr;
  const double *q_exp = nullptr, *s_exp = nullptr, *e_exp = nullptr, *r_exp = nullptr;
  int n_ref = 0;
  TString plot_title;

  if (mode == "APV") {
    if (plot_exp) {
      double eg_apv[kSizeAPV];
      for (int i = 0; i < kSizeAPV; i++) eg_apv[i] = 0.1 * g_exp_apv[i];

      TGraphErrors* g_QS_exp = MakeStyledGraph(kSizeAPV, q_exp_apv, s_exp_apv, eq_exp_apv, es_exp_apv, kBlack, 20);
      mg_QS->Add(g_QS_exp);
      mg_QE->Add(MakeStyledGraph(kSizeAPV, q_exp_apv, e_exp_apv, eq_exp_apv, ee_exp_apv, kBlack, 20));
      mg_gainQ->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, q_exp_apv, eg_apv, eq_exp_apv, kBlack, 20));
      mg_gainS->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, s_exp_apv, eg_apv, es_exp_apv, kBlack, 20));
      mg_gainE->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, e_exp_apv, eg_apv, ee_exp_apv, kBlack, 20));
      mg_hvQ->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, q_exp_apv, ehv_exp_apv, eq_exp_apv, kBlack, 20));
      mg_hvS->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, s_exp_apv, ehv_exp_apv, es_exp_apv, kBlack, 20));
      mg_hvE->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, e_exp_apv, ehv_exp_apv, ee_exp_apv, kBlack, 20));
      vector<double> erq, ereq, erg, ereg, erhv, erehv, err, erer;
      for (int i = 0; i < kSizeAPV; i++) {
        if (hv_exp_apv[i] < min_hv_res) continue;
        erq.push_back(q_exp_apv[i]); ereq.push_back(eq_exp_apv[i]);
        erg.push_back(g_exp_apv[i]); ereg.push_back(eg_apv[i]);
        erhv.push_back(hv_exp_apv[i]); erehv.push_back(ehv_exp_apv[i]);
        err.push_back(r_exp_apv[i]); erer.push_back(er_exp_apv[i]);
      }
      if (!err.empty()) {
        int nr_exp = static_cast<int>(err.size());
        mg_QR->Add(MakeStyledGraph(nr_exp, erq.data(), err.data(), ereq.data(), erer.data(), kBlack, 20));
        mg_gainR->Add(MakeStyledGraph(nr_exp, erg.data(), err.data(), ereg.data(), erer.data(), kBlack, 20));
        mg_hvR->Add(MakeStyledGraph(nr_exp, erhv.data(), err.data(), erehv.data(), erer.data(), kBlack, 20));
      }
      leg->AddEntry(g_QS_exp, "Experimental data - APV", "lp");
      q_exp = q_exp_apv; s_exp = s_exp_apv; e_exp = e_exp_apv; r_exp = r_exp_apv;
    }

    g_ref = g_exp_apv; hv_ref = hv_exp_apv;
    n_ref = kSizeAPV;
    plot_title = plot_exp ? "HV scan SIM + EXP (APV)" : "HV scan SIM (APV)";
  } else if (mode == "TIGER") {
    if (plot_exp) {
      double eq_tiger[kSizeTIGER], es_tiger[kSizeTIGER], ee_tiger[kSizeTIGER], er_tiger[kSizeTIGER], eg_tiger[kSizeTIGER];
      for (int i = 0; i < kSizeTIGER; i++) {
        eq_tiger[i] = 0.1 * q_exp_tiger[i];
        es_tiger[i] = 0.1 * s_exp_tiger[i];
        ee_tiger[i] = 0.01 * e_exp_tiger[i];
        er_tiger[i] = 0.05 * r_exp_tiger[i];
        eg_tiger[i] = 0.1 * g_exp_tiger[i];
      }

      TGraphErrors* g_QS_exp = MakeStyledGraph(kSizeTIGER, q_exp_tiger, s_exp_tiger, eq_tiger, es_tiger, kBlack, 20);
      mg_QS->Add(g_QS_exp);
      mg_QE->Add(MakeStyledGraph(kSizeTIGER, q_exp_tiger, e_exp_tiger, eq_tiger, ee_tiger, kBlack, 20));
      mg_gainQ->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, q_exp_tiger, eg_tiger, eq_tiger, kBlack, 20));
      mg_gainS->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, s_exp_tiger, eg_tiger, es_tiger, kBlack, 20));
      mg_gainE->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, e_exp_tiger, eg_tiger, ee_tiger, kBlack, 20));
      mg_hvQ->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, q_exp_tiger, ehv_exp_tiger, eq_tiger, kBlack, 20));
      mg_hvS->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, s_exp_tiger, ehv_exp_tiger, es_tiger, kBlack, 20));
      mg_hvE->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, e_exp_tiger, ehv_exp_tiger, ee_tiger, kBlack, 20));
      vector<double> erq, ereq, erg, ereg, erhv, erehv, err, erer;
      for (int i = 0; i < kSizeTIGER; i++) {
        if (hv_exp_tiger[i] < min_hv_res) continue;
        erq.push_back(q_exp_tiger[i]); ereq.push_back(eq_tiger[i]);
        erg.push_back(g_exp_tiger[i]); ereg.push_back(eg_tiger[i]);
        erhv.push_back(hv_exp_tiger[i]); erehv.push_back(ehv_exp_tiger[i]);
        err.push_back(r_exp_tiger[i]); erer.push_back(er_tiger[i]);
      }
      if (!err.empty()) {
        int nr_exp = static_cast<int>(err.size());
        mg_QR->Add(MakeStyledGraph(nr_exp, erq.data(), err.data(), ereq.data(), erer.data(), kBlack, 20));
        mg_gainR->Add(MakeStyledGraph(nr_exp, erg.data(), err.data(), ereg.data(), erer.data(), kBlack, 20));
        mg_hvR->Add(MakeStyledGraph(nr_exp, erhv.data(), err.data(), erehv.data(), erer.data(), kBlack, 20));
      }
      leg->AddEntry(g_QS_exp, "Experimental data - TIGER", "lp");
      q_exp = q_exp_tiger; s_exp = s_exp_tiger; e_exp = e_exp_tiger; r_exp = r_exp_tiger;
    }

    g_ref = g_exp_tiger; hv_ref = hv_exp_tiger;
    n_ref = kSizeTIGER;
    plot_title = plot_exp ? "HV scan SIM + EXP (TIGER)" : "HV scan SIM (TIGER)";
  } else if (mode == "TORA") {
    // TORA uses the same 10 HV/Gain grid as APV (520-670 V), without experimental overlay
    g_ref = g_exp_apv; hv_ref = hv_exp_apv;
    n_ref = kSizeAPV;
    plot_title = "HV scan SIM (TORA)";
  } else if (mode == "TB2021") {
    if (plot_exp) {
      TGraphErrors* g_xQ_exp = MakeStyledGraph(kSizeTB2021, x_exp_tb2021, q_exp_tb2021, ex_exp_tb2021, eq_exp_tb2021, kBlack, 20);
      mg_hvQ->Add(g_xQ_exp);
      mg_hvS->Add(MakeStyledGraph(kSizeTB2021, x_exp_tb2021, s_exp_tb2021, ex_exp_tb2021, es_exp_tb2021, kBlack, 20));
      mg_hvE->Add(MakeStyledGraph(kSizeTB2021, x_exp_tb2021, e_exp_tb2021, ex_exp_tb2021, ee_exp_tb2021, kBlack, 20));
      mg_hvR->Add(MakeStyledGraph(kSizeTB2021, x_exp_tb2021, r_exp_tb2021, ex_exp_tb2021, er_exp_tb2021, kBlack, 20));
      leg->AddEntry(g_xQ_exp, "Experimental data - TB2021 (660 V)", "lp");
      q_exp = q_exp_tb2021; s_exp = s_exp_tb2021; e_exp = e_exp_tb2021; r_exp = r_exp_tb2021;
    }
    g_ref = x_exp_tb2021; hv_ref = x_exp_tb2021;
    n_ref = kSizeTB2021;
    plot_title = plot_exp ? "R_{sq} scan SIM + EXP (TB2021, 660 V)" : "R_{sq} scan SIM (TB2021)";
  } else if (mode == "TB2022") {
    if (plot_exp) {
      TGraphErrors* g_xQ_exp = MakeStyledGraph(kSizeTB2022, x_exp_tb2022, q_exp_tb2022, ex_exp_tb2022, eq_exp_tb2022, kBlack, 20);
      mg_hvQ->Add(g_xQ_exp);
      mg_hvS->Add(MakeStyledGraph(kSizeTB2022, x_exp_tb2022, s_exp_tb2022, ex_exp_tb2022, es_exp_tb2022, kBlack, 20));
      mg_hvE->Add(MakeStyledGraph(kSizeTB2022, x_exp_tb2022, e_exp_tb2022, ex_exp_tb2022, ee_exp_tb2022, kBlack, 20));
      mg_hvR->Add(MakeStyledGraph(kSizeTB2022, x_exp_tb2022, r_exp_tb2022, ex_exp_tb2022, er_exp_tb2022, kBlack, 20));
      leg->AddEntry(g_xQ_exp, "Experimental data - TB2022 (680 V)", "lp");
      q_exp = q_exp_tb2022; s_exp = s_exp_tb2022; e_exp = e_exp_tb2022; r_exp = r_exp_tb2022;
    }
    g_ref = x_exp_tb2022; hv_ref = x_exp_tb2022;
    n_ref = kSizeTB2022;
    plot_title = plot_exp ? "Pitch scan SIM + EXP (TB2022, 680 V)" : "Pitch scan SIM (TB2022)";
  } else if (mode == "TB2021_HV") {
    if (plot_exp) {
      double eq_tmp[kSizeTB2021HV], es_tmp[kSizeTB2021HV], ee_tmp[kSizeTB2021HV], er_tmp[kSizeTB2021HV];
      for (int c = 0; c < 4; ++c) {
        for (int j = 0; j < kSizeTB2021HV; ++j) {
          eq_tmp[j] = 0.05 * q_exp_tb2021_hv[c][j];
          es_tmp[j] = 0.05 * s_exp_tb2021_hv[c][j];
          ee_tmp[j] = 0.015;
          er_tmp[j] = 3.0;
        }
        TGraphErrors* gq = MakeStyledGraph(kSizeTB2021HV, hv_exp_tb2021_hv, q_exp_tb2021_hv[c], ehv_exp_tb2021_hv, eq_tmp, col_tb2021_hv[c], 20);
        mg_hvQ->Add(gq);
        mg_hvS->Add(MakeStyledGraph(kSizeTB2021HV, hv_exp_tb2021_hv, s_exp_tb2021_hv[c], ehv_exp_tb2021_hv, es_tmp, col_tb2021_hv[c], 20));
        mg_hvE->Add(MakeStyledGraph(kSizeTB2021HV, hv_exp_tb2021_hv, e_exp_tb2021_hv[c], ehv_exp_tb2021_hv, ee_tmp, col_tb2021_hv[c], 20));
        mg_hvR->Add(MakeStyledGraph(kSizeTB2021HV, hv_exp_tb2021_hv, r_exp_tb2021_hv[c], ehv_exp_tb2021_hv, er_tmp, col_tb2021_hv[c], 20));
        leg->AddEntry(gq, lbl_tb2021_hv[c], "lp");
      }
    }
    g_ref = hv_exp_tb2021_hv; hv_ref = hv_exp_tb2021_hv;
    n_ref = kSizeTB2021HV;
    plot_title = plot_exp ? "R_{sq} HV scan SIM + EXP (TB2021)" : "R_{sq} HV scan SIM (TB2021)";
  } else if (mode == "TB2022_HV") {
    if (plot_exp) {
      double eq_tmp[kSizeTB2022HV], es_tmp[kSizeTB2022HV], ee_tmp[kSizeTB2022HV], er_tmp[kSizeTB2022HV];
      for (int c = 0; c < 4; ++c) {
        for (int j = 0; j < kSizeTB2022HV; ++j) {
          eq_tmp[j] = 0.05 * q_exp_tb2022_hv[c][j];
          es_tmp[j] = 0.05 * s_exp_tb2022_hv[c][j];
          ee_tmp[j] = 0.015;
          er_tmp[j] = max(5.0, 0.05 * r_exp_tb2022_hv[c][j]);
        }
        TGraphErrors* gq = MakeStyledGraph(kSizeTB2022HV, hv_exp_tb2022_hv, q_exp_tb2022_hv[c], ehv_exp_tb2022_hv, eq_tmp, col_tb2022_hv[c], 20);
        mg_hvQ->Add(gq);
        mg_hvS->Add(MakeStyledGraph(kSizeTB2022HV, hv_exp_tb2022_hv, s_exp_tb2022_hv[c], ehv_exp_tb2022_hv, es_tmp, col_tb2022_hv[c], 20));
        mg_hvE->Add(MakeStyledGraph(kSizeTB2022HV, hv_exp_tb2022_hv, e_exp_tb2022_hv[c], ehv_exp_tb2022_hv, ee_tmp, col_tb2022_hv[c], 20));
        mg_hvR->Add(MakeStyledGraph(kSizeTB2022HV, hv_exp_tb2022_hv, r_exp_tb2022_hv[c], ehv_exp_tb2022_hv, er_tmp, col_tb2022_hv[c], 20));
        leg->AddEntry(gq, lbl_tb2022_hv[c], "lp");
      }
    }
    g_ref = hv_exp_tb2022_hv; hv_ref = hv_exp_tb2022_hv;
    n_ref = kSizeTB2022HV;
    plot_title = plot_exp ? "Pitch HV scan SIM + EXP (TB2022)" : "Pitch HV scan SIM (TB2022)";
  } else {
    cout << "ERROR: unknown mode '" << mode << "'. Use \"APV\", \"TIGER\", \"TORA\", \"TB2021\", \"TB2022\", \"TB2021_HV\", or \"TB2022_HV\"." << endl;
    return;
  }

  const int palette[] = {kRed, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kViolet + 1, kTeal + 2, kPink + 7, kAzure + 2};
  const int markers[] = {20, 21, 22, 23, 24, 25, 26, 27, 28, 32};
  const int n_pal = sizeof(palette) / sizeof(palette[0]);

  double t0_max = 0.0;
  for (size_t i = 0; i < scan_specs.size(); ++i) {
    vector<string> parts = SplitStr(scan_specs[i], ':');
    if (parts.empty()) continue;
    vector<int> runs = ParseRunList(parts[0]);
    int color = palette[i % n_pal];
    size_t label_end = parts.size();
    if (parts.size() >= 3 && TryParseInt(parts.back(), color)) {
      label_end = parts.size() - 1;
    }
    string label;
    if (label_end >= 2) {
      for (size_t p = 1; p < label_end; ++p) {
        if (p > 1) label += ":";
        label += parts[p];
      }
    }
    if (label.empty()) label = Form("Simulated %s (%s)", mode.Data(), parts[0].c_str());
    int mstyle = markers[i % n_pal];
    const double* q_e = q_exp;
    const double* s_e = s_exp;
    const double* e_e = e_exp;
    const double* r_e = r_exp;
    if (mode == "TB2021_HV") {
      color = col_tb2021_hv[i % 4];
      mstyle = 24 + (i % 4);
      if (plot_exp && i < 4) {
        q_e = q_exp_tb2021_hv[i]; s_e = s_exp_tb2021_hv[i];
        e_e = e_exp_tb2021_hv[i]; r_e = r_exp_tb2021_hv[i];
      }
    } else if (mode == "TB2022_HV") {
      color = col_tb2022_hv[i % 4];
      mstyle = 24 + (i % 4);
      if (plot_exp && i < 4) {
        q_e = q_exp_tb2022_hv[i]; s_e = s_exp_tb2022_hv[i];
        e_e = e_exp_tb2022_hv[i]; r_e = r_exp_tb2022_hv[i];
      }
    }
    Add_scan_runs(runs, g_ref, hv_ref, q_e, s_e, e_e, r_e,
                  n_ref, n_evt_err, color, mstyle, label, data_dir, t0_max,
                  min_hv_res, use_res_rms, use_res_dg, sigma_tel_um);
  }

  const bool has_t0 = (mg_QT->GetListOfGraphs() != nullptr && mg_QT->GetListOfGraphs()->GetSize() > 0);
  const double t0_ymax = max(20.0, ceil(t0_max * 1.30 / 5.0) * 5.0);
  TString t0_title = Form("HV scan SIM (%s) - Time Resolution", mode.Data());

  TString out_pdf = tag.IsNull()
      ? Form("%s/HVscan_%s.pdf", out_dir.Data(), mode.Data())
      : Form("%s/HVscan_%s_%s.pdf", out_dir.Data(), mode.Data(), tag.Data());

  TCanvas* c1 = new TCanvas("c1", "", 1200, 600);
  c1->SetGrid();
  c1->SetGridx();
  c1->SetGridy();

  const char* res_ytitle = "Spatial resolution [#mum]";

  if (mode == "TB2021" || mode == "TB2022" || mode == "TB2021_HV" || mode == "TB2022_HV") {
    const char* xtitle = (mode == "TB2021") ? "DLC Resistivity R_{sq} [M#Omega/sq]"
                       : (mode == "TB2022") ? "Strip Pitch [mm]"
                       : "HV [V]";
    const double xmin  = (mode == "TB2021") ? 0.0
                       : (mode == "TB2022") ? 0.2
                       : 510.0;
    const double xmax  = (mode == "TB2021") ? 90.0
                       : (mode == "TB2022") ? 1.8
                       : (mode == "TB2021_HV" ? 675.0 : 695.0);
    const double rmax  = (mode == "TB2022")    ? max(res_ymax, 450.0)
                       : (mode == "TB2022_HV") ? max(res_ymax, 550.0)
                       : res_ymax;
    DrawPage(c1, mg_hvQ, plot_title, xtitle, "Charge [fC]",   xmin, xmax, 0, 220,  out_pdf + "(", true);
    DrawPage(c1, mg_hvS, plot_title, xtitle, "Cluster Size",  xmin, xmax, 0, 8,    out_pdf,       true);
    DrawPage(c1, mg_hvE, plot_title, xtitle, "Efficiency",    xmin, xmax, 0, 1.2,  out_pdf,       true);
    DrawPage(c1, mg_hvR, plot_title, xtitle, res_ytitle,      xmin, xmax, 0, rmax, out_pdf + ")", false);
  } else {
    DrawPage(c1, mg_QS,    plot_title, "Charge [fC]", "Cluster Size",                       0,   200, 0,   8,       out_pdf + "(", true);
    DrawPage(c1, mg_QE,    plot_title, "Charge [fC]", "Efficiency",                         0,   200, 0,   1.2,     out_pdf,       false);
    DrawPage(c1, mg_QR,    plot_title, "Charge [fC]", res_ytitle,                           0,   200, 0,   res_ymax, out_pdf,       false);
    if (has_t0) {
      DrawPage(c1, mg_QT,  t0_title,   "Charge [fC]", "Time resolution (Fastest Hit #sigma_{t0}) [ns]", 0, 200, 0, t0_ymax, out_pdf, false, leg_sim);
    }
    DrawPage(c1, mg_gainQ, plot_title, "Gain",        "Charge [fC]",                        0, 16000, 0,   200,     out_pdf,       true);
    DrawPage(c1, mg_gainS, plot_title, "Gain",        "Cluster Size",                       0, 16000, 0,   8,       out_pdf,       true);
    DrawPage(c1, mg_gainE, plot_title, "Gain",        "Efficiency",                         0, 16000, 0,   1.2,     out_pdf,       false);
    DrawPage(c1, mg_gainR, plot_title, "Gain",        res_ytitle,                           0, 16000, 0,   res_ymax, out_pdf,       false);
    if (has_t0) {
      DrawPage(c1, mg_gainT, t0_title, "Gain",        "Time resolution (Fastest Hit #sigma_{t0}) [ns]", 0, 16000, 0, t0_ymax, out_pdf, false, leg_sim);
    }
    DrawPage(c1, mg_hvQ,   plot_title, "HV [V]",      "Charge [fC]",                   hv_xmin,   700, 0,   200,     out_pdf,       true);
    DrawPage(c1, mg_hvS,   plot_title, "HV [V]",      "Cluster Size",                  hv_xmin,   700, 0,   8,       out_pdf,       true);
    DrawPage(c1, mg_hvE,   plot_title, "HV [V]",      "Efficiency",                    hv_xmin,   700, 0,   1.2,     out_pdf,       true);
    DrawPage(c1, mg_hvR,   plot_title, "HV [V]",      res_ytitle,                      hv_xmin,   700, 0,   res_ymax, has_t0 ? out_pdf : (out_pdf + ")"), false);
    if (has_t0) {
      DrawPage(c1, mg_hvT, t0_title,   "HV [V]",      "Time resolution (Fastest Hit #sigma_{t0}) [ns]", hv_xmin, 700, 0, t0_ymax, out_pdf + ")", false, leg_sim);
    }
  }

  cout << "Saved multi-page PDF: " << out_pdf << endl;
  delete c1;
  delete mg_QS;    mg_QS = nullptr;
  delete mg_QE;    mg_QE = nullptr;
  delete mg_QR;    mg_QR = nullptr;
  delete mg_QT;    mg_QT = nullptr;
  delete mg_gainQ; mg_gainQ = nullptr;
  delete mg_gainS; mg_gainS = nullptr;
  delete mg_gainE; mg_gainE = nullptr;
  delete mg_gainR; mg_gainR = nullptr;
  delete mg_gainT; mg_gainT = nullptr;
  delete mg_hvQ;   mg_hvQ = nullptr;
  delete mg_hvS;   mg_hvS = nullptr;
  delete mg_hvE;   mg_hvE = nullptr;
  delete mg_hvR;   mg_hvR = nullptr;
  delete mg_hvT;   mg_hvT = nullptr;
  delete leg;      leg = nullptr;
  delete leg_sim;  leg_sim = nullptr;
}
