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
#include "TLegend.h"
#include "TMultiGraph.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

using namespace std;

// Global containers shared with Add_angle_scan helper
TMultiGraph *mg_angQ, *mg_angS, *mg_angE, *mg_angE_tpc;
TMultiGraph *mg_angCC, *mg_angTPC, *mg_angResCmp, *mg_angT0, *mg_angRatio;
TLegend *leg_ang, *leg_res, *leg_eff;

static string TrimStr(const string& s) {
  size_t a = s.find_first_not_of(" \t\r\n");
  if (a == string::npos) return "";
  size_t b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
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

// Auto-detect number of simulated events from info_sim_angle<deg>.txt (falling back to angle0)
static int DetectEventCount(const TString& data_dir, int run_id, int angle_deg, int fallback_nevt) {
  auto read_nevt = [](const TString& info_path) -> int {
    ifstream f(info_path.Data());
    if (!f.good()) return -1;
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
    return -1;
  };
  int n = read_nevt(Form("%s/%d/info_sim_angle%d.txt", data_dir.Data(), run_id, angle_deg));
  if (n > 0) return n;
  if (angle_deg != 0) {
    n = read_nevt(Form("%s/%d/info_sim_angle0.txt", data_dir.Data(), run_id));
    if (n > 0) return n;
  }
  return fallback_nevt;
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

static TGraphErrors* MakeStyledGraph(int n, const double* x, const double* y,
                                     const double* ex, const double* ey,
                                     int color, int marker_style = 20, int line_style = 1) {
  TGraphErrors* g = new TGraphErrors(n, x, y, ex, ey);
  g->SetLineColor(color);
  g->SetLineStyle(line_style);
  g->SetLineWidth(2);
  g->SetMarkerStyle(marker_style);
  g->SetMarkerSize(1.2);
  g->SetMarkerColor(color);
  return g;
}

struct AngleBounds {
  double ang_min = 1e9, ang_max = -1e9;
  double q_max = 0.0, s_max = 0.0, cc_max = 0.0, tpc_max = 0.0, t0_max = 0.0;
  bool has_eff_tpc = false;
};

// Statistical uncertainties measured directly from run_angle<ang>.root
struct AngleRunStatErrors {
  bool valid = false;
  int n_total = 0;
  int n_sig = 0;
  double eq_read = 0.0;
  double esize = 0.0;
  double eratio = 0.0;
};

static AngleRunStatErrors MeasureAngleRunErrors(const TString& data_dir, int run_id, int angle_deg, int min_entries = 5) {
  AngleRunStatErrors out;
  TString root_path = Form("%s/%d/run_angle%d.root", data_dir.Data(), run_id, angle_deg);
  TFile f(root_path.Data(), "READ");
  if (f.IsZombie()) return out;
  TTree* t = dynamic_cast<TTree*>(f.Get("tree"));
  if (!t || t->GetEntries() <= 0) return out;

  double tot_electron_gained = 0.0;
  vector<int>* cl_type = nullptr;
  vector<int>* cl_size = nullptr;
  vector<double>* cl_charge = nullptr;
  vector<bool>* cl_high_Q = nullptr;

  if (t->GetBranch("tot_electron_gained")) t->SetBranchAddress("tot_electron_gained", &tot_electron_gained);
  t->SetBranchAddress("cluster1d_type", &cl_type);
  t->SetBranchAddress("cluster1d_size", &cl_size);
  t->SetBranchAddress("cluster1d_charge", &cl_charge);
  t->SetBranchAddress("cluster1d_high_Q", &cl_high_Q);

  vector<double> v_q, v_s, v_rat;
  const Long64_t n_entries = t->GetEntries();
  out.n_total = static_cast<int>(n_entries);
  v_q.reserve(n_entries);
  v_s.reserve(n_entries);
  v_rat.reserve(n_entries);

  for (Long64_t i = 0; i < n_entries; ++i) {
    t->GetEntry(i);
    if (!cl_type || !cl_size || !cl_charge || !cl_high_Q) continue;
    const size_t ncl = cl_size->size();
    for (size_t c = 0; c < ncl; ++c) {
      if ((*cl_size)[c] <= 0 || (*cl_type)[c] != 1 || !(*cl_high_Q)[c]) continue;
      const double q = (*cl_charge)[c];
      v_q.push_back(q);
      v_s.push_back(static_cast<double>((*cl_size)[c]));
      const double q_ind = tot_electron_gained * 1.602176634e-4; // fC
      if (q_ind > 0.0) v_rat.push_back(q / q_ind);
      break;
    }
  }
  t->ResetBranchAddresses();

  out.n_sig = static_cast<int>(v_q.size());
  if (out.n_sig < min_entries) return out;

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
    return sqrt(max(0.0, sum2 / static_cast<double>(m - 1)) / static_cast<double>(m));
  };

  out.eq_read = calc_sem(v_q);
  out.esize   = calc_sem(v_s);
  out.eratio  = (v_rat.size() >= 2) ? calc_sem(v_rat) : 0.0;
  out.valid   = true;
  return out;
}

static bool Add_angle_scan(int run_id, int n_evt_override,
                           int color, int marker_style, int open_marker,
                           const string& label, const TString& data_dir,
                           AngleBounds& bounds, double sigma_tel_um = 30.0) {
  TString filename = Form("%s/%d/summary.txt", data_dir.Data(), run_id);
  ifstream file(filename.Data());
  if (!file.good()) {
    cout << "WARNING: missing " << filename << ", skipping run " << run_id << endl;
    return false;
  }

  int n_evt_default = (n_evt_override > 0) ? n_evt_override : DetectEventCount(data_dir, run_id, 0, 1000);
  cout << "---------------------" << endl;
  cout << label << " (run " << run_id << ", nEvt=" << n_evt_default << ")" << endl;

  vector<double> v_ang, v_eang;
  vector<double> v_ang_tpc, v_eang_tpc;
  vector<double> v_q, v_eq, v_s, v_es, v_e, v_ee, v_etpc_eff, v_eetpc_eff;
  vector<double> v_cc, v_ecc, v_tpc, v_etpc, v_t0, v_et0, v_rat, v_erat;
  bool run_has_eff_tpc = false;
  const int kMinTpcEvents = 20;

  string line;
  while (getline(file, line)) {
    string trimmed = TrimStr(line);
    if (trimmed.empty() || trimmed[0] == '#') continue;
    istringstream iss(trimmed);
    float Angle, Qind_MPV, Qread, RatioQ, Size, CCres, TPCres, T0res, Eff;
    if (!(iss >> Angle >> Qind_MPV >> Qread >> RatioQ >> Size >> CCres >> TPCres >> T0res >> Eff)) {
      continue;
    }
    const int ang_int = static_cast<int>(round(Angle));
    AngleRunStatErrors stat = MeasureAngleRunErrors(data_dir, run_id, ang_int);
    int n_evt = (n_evt_override > 0)
                    ? n_evt_override
                    : (stat.n_total > 0 ? stat.n_total : DetectEventCount(data_dir, run_id, ang_int, n_evt_default));
    float Eff_TPC = -1.0f;
    if (iss >> Eff_TPC) {
      run_has_eff_tpc = true;
      bounds.has_eff_tpc = true;
    }
    const double n_eff = (stat.n_sig > 1)
                             ? static_cast<double>(stat.n_sig)
                             : max(static_cast<double>(Eff) * max(n_evt, 1), 1.0);
    const int n_tpc_est = (Eff_TPC >= 0.0f) ? static_cast<int>(round(Eff_TPC * n_evt)) : -1;
    const bool tpc_stat_ok = (n_tpc_est < 0 || n_tpc_est >= kMinTpcEvents);
    const double n_tpc_eff = (n_tpc_est > 1) ? static_cast<double>(n_tpc_est) : n_eff;

    double cc_tot = (sigma_tel_um > 0.0) ? hypot(static_cast<double>(CCres), sigma_tel_um)
                                         : static_cast<double>(CCres);
    double tpc_tot = (sigma_tel_um > 0.0) ? hypot(static_cast<double>(TPCres), sigma_tel_um)
                                          : static_cast<double>(TPCres);

    const double eq_val   = stat.valid ? stat.eq_read : (Qread * 0.05);
    const double es_val   = stat.valid ? stat.esize : (Size * 0.05);
    const double ee_val   = sqrt(max(Eff * (1.0f - Eff), 0.0f) / max(n_evt, 1));
    const double eetpc_v  = (Eff_TPC >= 0.0f) ? sqrt(max(Eff_TPC * (1.0f - Eff_TPC), 0.0f) / max(n_evt, 1)) : 0.0;
    const double ecc_intr = CCres / sqrt(2.0 * max(n_eff - 1.0, 1.0));
    const double ecc_val  = (cc_tot > 0.0) ? (ecc_intr * static_cast<double>(CCres) / cc_tot) : ecc_intr;
    const double etpc_int = TPCres / sqrt(2.0 * max(n_tpc_eff - 1.0, 1.0));
    const double etpc_val = (tpc_tot > 0.0) ? (etpc_int * static_cast<double>(TPCres) / tpc_tot) : etpc_int;
    const double et0_val  = T0res / sqrt(2.0 * max(n_eff - 1.0, 1.0));
    const double erat_val = (stat.valid && stat.eratio > 0.0) ? stat.eratio : (RatioQ * 0.05);

    cout << "  Angle=" << setw(2) << fixed << setprecision(0) << Angle << " deg"
         << "  Q=" << setprecision(2) << Qread << "+/-" << eq_val << " fC"
         << "  S=" << setprecision(3) << Size << "+/-" << es_val
         << "  CC=" << setprecision(1) << cc_tot << "+/-" << ecc_val << " um"
         << "  uTPC=" << setprecision(1) << tpc_tot << "+/-" << etpc_val << " um"
         << "  T0res=" << setprecision(1) << T0res << "+/-" << et0_val << " ns"
         << "  Eff=" << setprecision(3) << Eff << "+/-" << ee_val;
    if (Eff_TPC >= 0.0f) {
      cout << "  Eff_uTPC=" << setprecision(3) << Eff_TPC << "+/-" << eetpc_v
           << " (N_uTPC=" << n_tpc_est << (tpc_stat_ok ? "" : ", skipped") << ")";
    }
    cout << endl;

    v_ang.push_back(Angle);
    v_eang.push_back(0.0);
    v_q.push_back(Qread);
    v_eq.push_back(eq_val);
    v_s.push_back(Size);
    v_es.push_back(es_val);
    v_e.push_back(Eff);
    v_ee.push_back(ee_val);
    if (Eff_TPC >= 0.0f) {
      v_etpc_eff.push_back(Eff_TPC);
      v_eetpc_eff.push_back(eetpc_v);
    }
    v_cc.push_back(cc_tot);
    v_ecc.push_back(ecc_val);
    if (tpc_stat_ok) {
      v_ang_tpc.push_back(Angle);
      v_eang_tpc.push_back(0.0);
      v_tpc.push_back(tpc_tot);
      v_etpc.push_back(etpc_val);
      bounds.tpc_max = max(bounds.tpc_max, tpc_tot);
    }
    v_t0.push_back(T0res);
    v_et0.push_back(et0_val);
    v_rat.push_back(RatioQ);
    v_erat.push_back(erat_val);

    bounds.ang_min = min(bounds.ang_min, static_cast<double>(Angle));
    bounds.ang_max = max(bounds.ang_max, static_cast<double>(Angle));
    bounds.q_max   = max(bounds.q_max, static_cast<double>(Qread));
    bounds.s_max   = max(bounds.s_max, static_cast<double>(Size));
    bounds.cc_max  = max(bounds.cc_max, cc_tot);
    bounds.t0_max  = max(bounds.t0_max, static_cast<double>(T0res));
  }

  int n = static_cast<int>(v_ang.size());
  if (n == 0) {
    cout << "ERROR: no valid rows in " << filename << endl;
    return false;
  }

  TGraphErrors* g_q = MakeStyledGraph(n, v_ang.data(), v_q.data(), v_eang.data(), v_eq.data(), color, marker_style);
  mg_angQ->Add(g_q);
  mg_angS->Add(MakeStyledGraph(n, v_ang.data(), v_s.data(), v_eang.data(), v_es.data(), color, marker_style));

  TGraphErrors* g_e = MakeStyledGraph(n, v_ang.data(), v_e.data(), v_eang.data(), v_ee.data(), color, marker_style, 1);
  mg_angE->Add(g_e);
  leg_eff->AddEntry(g_e, Form("%s (Total)", label.c_str()), "lp");
  if (run_has_eff_tpc && static_cast<int>(v_etpc_eff.size()) == n) {
    TGraphErrors* g_etpc = MakeStyledGraph(n, v_ang.data(), v_etpc_eff.data(), v_eang.data(), v_eetpc_eff.data(), color, open_marker, 2);
    mg_angE->Add(g_etpc);
    mg_angE_tpc->Add(MakeStyledGraph(n, v_ang.data(), v_etpc_eff.data(), v_eang.data(), v_eetpc_eff.data(), color, marker_style, 1));
    leg_eff->AddEntry(g_etpc, Form("%s (#muTPC)", label.c_str()), "lp");
  }

  TGraphErrors* g_cc = MakeStyledGraph(n, v_ang.data(), v_cc.data(), v_eang.data(), v_ecc.data(), color, marker_style, 1);
  mg_angCC->Add(g_cc);
  // Create a distinct TGraphErrors for mg_angResCmp so both TMultiGraphs have independent ownership
  mg_angResCmp->Add(MakeStyledGraph(n, v_ang.data(), v_cc.data(), v_eang.data(), v_ecc.data(), color, marker_style, 1));

  mg_angT0->Add(MakeStyledGraph(n, v_ang.data(), v_t0.data(), v_eang.data(), v_et0.data(), color, marker_style));
  mg_angRatio->Add(MakeStyledGraph(n, v_ang.data(), v_rat.data(), v_eang.data(), v_erat.data(), color, marker_style));

  leg_ang->AddEntry(g_q, label.c_str(), "lp");
  leg_res->AddEntry(g_cc, Form("%s (CC)", label.c_str()), "lp");
  const int n_tpc_pts = static_cast<int>(v_ang_tpc.size());
  if (n_tpc_pts > 0) {
    TGraphErrors* g_tpc = MakeStyledGraph(n_tpc_pts, v_ang_tpc.data(), v_tpc.data(), v_eang_tpc.data(), v_etpc.data(), color, open_marker, 2);
    mg_angTPC->Add(MakeStyledGraph(n_tpc_pts, v_ang_tpc.data(), v_tpc.data(), v_eang_tpc.data(), v_etpc.data(), color, marker_style, 1));
    mg_angResCmp->Add(g_tpc);
    leg_res->AddEntry(g_tpc, Form("%s (#muTPC)", label.c_str()), "lp");
  }
  return true;
}

static void StyleMultiGraph(TMultiGraph* mg, const char* title,
                            const char* xtitle, const char* ytitle,
                            double xmin, double xmax, double ymin, double ymax) {
  mg->SetTitle(Form("%s;%s;%s", title, xtitle, ytitle));
  mg->Draw("APL");
  mg->GetXaxis()->SetLimits(xmin, xmax);
  mg->GetXaxis()->SetRangeUser(xmin, xmax);
  mg->GetYaxis()->SetRangeUser(ymin, ymax);
  mg->GetXaxis()->SetNdivisions(510);
  mg->GetYaxis()->SetNdivisions(510);
  mg->GetYaxis()->SetTitleOffset(1.35);
}

static void DrawPage(TCanvas* c1, TMultiGraph* mg, TLegend* leg, const char* title,
                     const char* xtitle, const char* ytitle,
                     double xmin, double xmax, double ymin, double ymax,
                     const TString& pdf_arg,
                     double lx1 = 0.14, double ly1 = 0.72, double lx2 = 0.54, double ly2 = 0.88) {
  c1->Clear();
  c1->SetGrid();
  StyleMultiGraph(mg, title, xtitle, ytitle, xmin, xmax, ymin, ymax);
  leg->SetX1NDC(lx1);
  leg->SetY1NDC(ly1);
  leg->SetX2NDC(lx2);
  leg->SetY2NDC(ly2);
  leg->Draw();
  c1->Modified();
  c1->Update();
  c1->SaveAs(pdf_arg, "pdf");
}

// Run from repository root or from src/Plot/:
//   Single run angle scan:
//     root -l -b -q 'src/Plot/AngleScan.C("36:APV G=5000")'
//     root -l -b -q 'src/Plot/AngleScan.C("36:APV G=5000", "run36_APV")'
//   Overlay multiple runs (semicolon-separated "runID[:label[:rootColor]]"):
//     root -l -b -q 'src/Plot/AngleScan.C("36:APV G=5000;19:TIGER G=5000", "APV_vs_TIGER")'
void AngleScan(TString scans = "36:Run 36 (APV G=5000)",
               TString tag = "",
               TString data_dir = "",
               TString out_dir = "",
               int n_evt_err = 0,
               double sigma_tel_um = 30.0) {
  gStyle->SetOptStat(0);

  // Auto-detect data/ and pdf/ directories whether invoked from repo root or src/Plot/
  if (data_dir.IsNull()) {
    data_dir = (gSystem->AccessPathName("data") == 0) ? "data" : "../../data";
  }
  if (out_dir.IsNull()) {
    out_dir = (gSystem->AccessPathName("data") == 0) ? "pdf" : "../../pdf";
  }
  gSystem->mkdir(out_dir.Data(), kTRUE);

  mg_angQ      = new TMultiGraph();
  mg_angS      = new TMultiGraph();
  mg_angE      = new TMultiGraph();
  mg_angE_tpc  = new TMultiGraph();
  mg_angCC     = new TMultiGraph();
  mg_angTPC    = new TMultiGraph();
  mg_angResCmp = new TMultiGraph();
  mg_angT0     = new TMultiGraph();
  mg_angRatio  = new TMultiGraph();

  leg_ang = new TLegend(0.14, 0.72, 0.54, 0.88);
  leg_ang->SetBorderSize(1);
  leg_ang->SetFillColor(0);

  leg_res = new TLegend(0.14, 0.64, 0.54, 0.88);
  leg_res->SetBorderSize(1);
  leg_res->SetFillColor(0);

  leg_eff = new TLegend(0.50, 0.14, 0.88, 0.40);
  leg_eff->SetBorderSize(1);
  leg_eff->SetFillColor(0);

  const int palette[]      = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2};
  const int markers[]      = {20, 21, 22, 23, 33, 34};
  const int open_markers[] = {24, 25, 26, 32, 27, 28};

  vector<string> entries = SplitStr(scans.Data(), ';');
  AngleBounds bounds;
  int added = 0;
  int first_run = -1;

  for (size_t i = 0; i < entries.size(); ++i) {
    vector<string> parts = SplitStr(entries[i], ':');
    if (parts.empty()) continue;
    int run_id = -1;
    if (!TryParseInt(parts[0], run_id)) {
      cerr << "WARNING: invalid run ID '" << parts[0] << "', skipping entry." << endl;
      continue;
    }
    if (first_run < 0) first_run = run_id;
    int color = palette[i % 6];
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
    if (label.empty()) label = Form("Run %d", run_id);
    int marker = markers[i % 6];
    int open_m = open_markers[i % 6];
    if (Add_angle_scan(run_id, n_evt_err, color, marker, open_m, label, data_dir, bounds, sigma_tel_um)) {
      added++;
    }
  }

  auto cleanup_globals = []() {
    delete mg_angQ;      mg_angQ = nullptr;
    delete mg_angS;      mg_angS = nullptr;
    delete mg_angE;      mg_angE = nullptr;
    delete mg_angE_tpc;  mg_angE_tpc = nullptr;
    delete mg_angCC;     mg_angCC = nullptr;
    delete mg_angTPC;    mg_angTPC = nullptr;
    delete mg_angResCmp; mg_angResCmp = nullptr;
    delete mg_angT0;     mg_angT0 = nullptr;
    delete mg_angRatio;  mg_angRatio = nullptr;
    delete leg_ang;      leg_ang = nullptr;
    delete leg_res;      leg_res = nullptr;
    delete leg_eff;      leg_eff = nullptr;
  };

  if (added == 0) {
    cerr << "ERROR: no valid angle scan data loaded." << endl;
    cleanup_globals();
    return;
  }

  if (tag.IsNull()) {
    tag = (entries.size() == 1 && first_run >= 0) ? Form("run%d", first_run) : "cmp";
  }

  // Use two columns in paired legends when overlaying more than 2 scans
  if (added > 2) {
    leg_res->SetNColumns(2);
    leg_eff->SetNColumns(2);
  }

  double xmin = bounds.ang_min - 2.0;
  double xmax = bounds.ang_max + 2.0;
  double q_ymax   = max(100.0, ceil(bounds.q_max * 1.25 / 10.0) * 10.0);
  double s_ymax   = max(6.0, ceil(bounds.s_max * 1.25));
  double cc_ymax  = max(100.0, ceil(bounds.cc_max * 1.25 / 50.0) * 50.0);
  double tpc_ymax = max(100.0, ceil(bounds.tpc_max * 1.25 / 50.0) * 50.0);
  double res_ymax = max(cc_ymax, tpc_ymax);
  double t0_ymax  = max(15.0, ceil(bounds.t0_max * 1.35 / 5.0) * 5.0);

  TString out_pdf = Form("%s/AngleScan_%s.pdf", out_dir.Data(), tag.Data());

  // Page 1: 3x2 summary canvas (Charge, Size, Efficiency Total vs uTPC,
  // Spatial Resolution CC vs uTPC, Time Resolution sigma_t0, Charge Ratio)
  TCanvas* c_sum = new TCanvas("c_sum", "Angle Scan Summary", 1500, 900);
  c_sum->Divide(3, 2);

  c_sum->cd(1);
  gPad->SetLeftMargin(0.14);
  gPad->SetGrid();
  StyleMultiGraph(mg_angQ, "Cluster Charge vs Angle", "Angle [deg]", "Cluster Charge [fC]", xmin, xmax, 0.0, q_ymax);
  leg_ang->SetX1NDC(0.16); leg_ang->SetY1NDC(0.70); leg_ang->SetX2NDC(0.58); leg_ang->SetY2NDC(0.88);
  leg_ang->Draw();

  c_sum->cd(2);
  gPad->SetLeftMargin(0.14);
  gPad->SetGrid();
  StyleMultiGraph(mg_angS, "Cluster Size vs Angle", "Angle [deg]", "Cluster Size [strips]", xmin, xmax, 0.0, s_ymax);

  c_sum->cd(3);
  gPad->SetLeftMargin(0.14);
  gPad->SetGrid();
  StyleMultiGraph(mg_angE, bounds.has_eff_tpc ? "Efficiency (Total vs #muTPC) vs Angle" : "Efficiency vs Angle",
                  "Angle [deg]", "Efficiency", xmin, xmax, 0.0, 1.12);
  if (bounds.has_eff_tpc) {
    leg_eff->SetX1NDC(0.38); leg_eff->SetY1NDC(0.22); leg_eff->SetX2NDC(0.89); leg_eff->SetY2NDC(0.44);
    leg_eff->Draw();
  }

  c_sum->cd(4);
  gPad->SetLeftMargin(0.14);
  gPad->SetGrid();
  StyleMultiGraph(mg_angResCmp, "Spatial Resolution (CC vs #muTPC) vs Angle", "Angle [deg]", "Spatial Resolution [#mum]", xmin, xmax, 0.0, res_ymax);
  leg_res->SetX1NDC(0.16); leg_res->SetY1NDC(0.68); leg_res->SetX2NDC(0.86); leg_res->SetY2NDC(0.88);
  leg_res->Draw();

  c_sum->cd(5);
  gPad->SetLeftMargin(0.14);
  gPad->SetGrid();
  StyleMultiGraph(mg_angT0, "Time Resolution (Fastest Hit #sigma_{t0}) vs Angle", "Angle [deg]", "Time Resolution [ns]", xmin, xmax, 0.0, t0_ymax);

  c_sum->cd(6);
  gPad->SetLeftMargin(0.14);
  gPad->SetGrid();
  StyleMultiGraph(mg_angRatio, "Charge Ratio (Q_{read}/Q_{ind}) vs Angle", "Angle [deg]", "Q_{read} / Q_{ind}", xmin, xmax, 0.0, 1.10);

  c_sum->Modified();
  c_sum->Update();
  c_sum->SaveAs(out_pdf + "(", "pdf");

  // Individual full-size pages
  TCanvas* c1 = new TCanvas("c1", "Angle Scan", 900, 650);
  c1->SetLeftMargin(0.13);
  c1->SetGrid();

  DrawPage(c1, mg_angQ, leg_ang, "Cluster Charge vs Angle",
           "Angle [deg]", "Cluster Charge [fC]", xmin, xmax, 0.0, q_ymax, out_pdf,
           0.15, 0.72, 0.50, 0.88);
  DrawPage(c1, mg_angS, leg_ang, "Cluster Size vs Angle",
           "Angle [deg]", "Cluster Size [strips]", xmin, xmax, 0.0, s_ymax, out_pdf,
           0.15, 0.72, 0.50, 0.88);
  DrawPage(c1, mg_angE, bounds.has_eff_tpc ? leg_eff : leg_ang,
           bounds.has_eff_tpc ? "Efficiency (Total vs #muTPC) vs Angle" : "Efficiency vs Angle",
           "Angle [deg]", "Efficiency", xmin, xmax, 0.0, 1.12, out_pdf,
           0.40, 0.22, 0.88, 0.44);
  if (bounds.has_eff_tpc) {
    DrawPage(c1, mg_angE_tpc, leg_ang, "#muTPC Efficiency (Eff #times N_{#muTPC}/N_{sig}) vs Angle",
             "Angle [deg]", "#muTPC Efficiency", xmin, xmax, 0.0, 1.12, out_pdf,
             0.54, 0.22, 0.88, 0.40);
  }
  DrawPage(c1, mg_angResCmp, leg_res, "Spatial Resolution (CC vs #muTPC) vs Angle",
           "Angle [deg]", "Spatial Resolution [#mum]", xmin, xmax, 0.0, res_ymax, out_pdf,
           0.14, 0.68, 0.84, 0.88);
  DrawPage(c1, mg_angCC, leg_ang, "Spatial Resolution (CC) vs Angle",
           "Angle [deg]", "CC Resolution [#mum]", xmin, xmax, 0.0, cc_ymax, out_pdf,
           0.14, 0.72, 0.50, 0.88);
  DrawPage(c1, mg_angTPC, leg_ang, "Spatial Resolution (#muTPC) vs Angle",
           "Angle [deg]", "#muTPC Resolution [#mum]", xmin, xmax, 0.0, tpc_ymax, out_pdf,
           0.14, 0.72, 0.50, 0.88);
  DrawPage(c1, mg_angT0, leg_ang, "Time Resolution (Fastest Hit #sigma_{t0}) vs Angle",
           "Angle [deg]", "Time Resolution [ns]", xmin, xmax, 0.0, t0_ymax, out_pdf,
           0.52, 0.72, 0.88, 0.88);
  DrawPage(c1, mg_angRatio, leg_ang, "Charge Ratio (Q_{read}/Q_{ind}) vs Angle",
           "Angle [deg]", "Q_{read} / Q_{ind}", xmin, xmax, 0.0, 1.10, out_pdf + ")",
           0.52, 0.14, 0.88, 0.32);

  cout << "Saved: " << out_pdf << endl;
  delete c_sum;
  delete c1;
  cleanup_globals();
}
