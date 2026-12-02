#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TMultiGraph.h"
#include "TString.h"
#include "TSystem.h"

using namespace std;

// Global containers shared with Add_scan helpers
TMultiGraph *mg_QS, *mg_QE, *mg_QR;
TMultiGraph *mg_gainQ, *mg_gainS, *mg_gainE, *mg_gainR;
TMultiGraph *mg_hvQ, *mg_hvS, *mg_hvE, *mg_hvR;
TLegend *leg;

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
                          const string& legenda, const TString& data_dir) {
  cout << "---------------------" << endl;
  cout << legenda << endl;
  vector<double> v_g, v_eg, v_hv, v_ehv;
  vector<double> v_q, v_s, v_e, v_r, v_eq, v_es, v_ee, v_er;

  double sum_q_rel2 = 0.0, sum_s2 = 0.0, sum_e2 = 0.0, sum_r2 = 0.0;
  int n_q_rel = 0, n_pts = 0;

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
    if (!(file >> Angle >> Qind_MPV >> Qread >> RatioQ >> Size >> CCres >> TPCres >> T0res >> Eff)) {
      cout << "WARNING: malformed " << filename << ", skipping run " << i_run << endl;
      continue;
    }
    int n_evt = (n_evt_override > 0) ? n_evt_override : DetectEventCount(data_dir, i_run, 1000);
    cout << i_run << " (HV=" << fixed << setprecision(0) << hv_ref[idx] << " V)"
         << "  Q=" << setprecision(2) << Qread
         << "  S=" << setprecision(3) << Size
         << "  R=" << setprecision(1) << CCres
         << "  E=" << setprecision(3) << Eff << endl;

    v_g.push_back(g_ref[idx]);
    v_eg.push_back(0.0);
    v_hv.push_back(hv_ref[idx]);
    v_ehv.push_back(0.0);
    v_q.push_back(Qread);
    v_eq.push_back(Qread * 0.05);
    v_s.push_back(Size);
    v_es.push_back(Size * 0.05);
    v_e.push_back(Eff);
    v_ee.push_back(sqrt(max(Eff * (1.0f - Eff), 0.0f) / n_evt));
    v_r.push_back(CCres);
    v_er.push_back(0.05 * CCres);

    if (q_exp && s_exp && e_exp && r_exp) {
      if (q_exp[idx] > 0) {
        double dq = (Qread - q_exp[idx]) / q_exp[idx];
        sum_q_rel2 += dq * dq;
        n_q_rel++;
      }
      sum_s2 += (Size - s_exp[idx]) * (Size - s_exp[idx]);
      sum_e2 += (Eff - e_exp[idx]) * (Eff - e_exp[idx]);
      sum_r2 += (CCres - r_exp[idx]) * (CCres - r_exp[idx]);
      n_pts++;
    }
  }

  int n = static_cast<int>(v_q.size());
  if (n == 0) {
    cout << "ERROR: no valid runs found for '" << legenda << "'" << endl;
    return;
  }

  if (q_exp && n_pts > 0) {
    cout << "  -> RMSE vs Exp (" << n_pts << " pts): "
         << "Q_rel=" << fixed << setprecision(2) << (n_q_rel ? 100.0 * sqrt(sum_q_rel2 / n_q_rel) : 0.0) << "%  "
         << "S_RMSE=" << setprecision(3) << sqrt(sum_s2 / n_pts) << "  "
         << "R_RMSE=" << setprecision(1) << sqrt(sum_r2 / n_pts) << " um  "
         << "E_RMSE=" << setprecision(3) << sqrt(sum_e2 / n_pts) << endl;
  }

  TGraphErrors* g_QS = MakeStyledGraph(n, v_q.data(), v_s.data(), v_eq.data(), v_es.data(), color, marker_style);
  mg_QS->Add(g_QS);
  mg_QE->Add(MakeStyledGraph(n, v_q.data(), v_e.data(), v_eq.data(), v_ee.data(), color, marker_style));
  mg_QR->Add(MakeStyledGraph(n, v_q.data(), v_r.data(), v_eq.data(), v_er.data(), color, marker_style));
  mg_gainQ->Add(MakeStyledGraph(n, v_g.data(), v_q.data(), v_eg.data(), v_eq.data(), color, marker_style));
  mg_gainS->Add(MakeStyledGraph(n, v_g.data(), v_s.data(), v_eg.data(), v_es.data(), color, marker_style));
  mg_gainE->Add(MakeStyledGraph(n, v_g.data(), v_e.data(), v_eg.data(), v_ee.data(), color, marker_style));
  mg_gainR->Add(MakeStyledGraph(n, v_g.data(), v_r.data(), v_eg.data(), v_er.data(), color, marker_style));
  mg_hvQ->Add(MakeStyledGraph(n, v_hv.data(), v_q.data(), v_ehv.data(), v_eq.data(), color, marker_style));
  mg_hvS->Add(MakeStyledGraph(n, v_hv.data(), v_s.data(), v_ehv.data(), v_es.data(), color, marker_style));
  mg_hvE->Add(MakeStyledGraph(n, v_hv.data(), v_e.data(), v_ehv.data(), v_ee.data(), color, marker_style));
  mg_hvR->Add(MakeStyledGraph(n, v_hv.data(), v_r.data(), v_ehv.data(), v_er.data(), color, marker_style));

  leg->AddEntry(g_QS, legenda.c_str(), "lp");
}

static void DrawPage(TCanvas* c1, TMultiGraph* mg, const char* title,
                     const char* xtitle, const char* ytitle,
                     double xmin, double xmax, double ymin, double ymax,
                     const TString& pdf_arg, bool legend_left = false) {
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
    leg->SetX1NDC(0.13);
    leg->SetX2NDC(0.51);
  } else {
    leg->SetX1NDC(0.50);
    leg->SetX2NDC(0.88);
  }
  leg->Draw();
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
            bool plot_exp = true) {
  mode.ToUpper();
  // Disable experimental data overlay automatically when no exp dataset exists (TORA)
  if (mode == "TORA") plot_exp = false;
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
  mg_gainQ = new TMultiGraph();
  mg_gainS = new TMultiGraph();
  mg_gainE = new TMultiGraph();
  mg_gainR = new TMultiGraph();
  mg_hvQ = new TMultiGraph();
  mg_hvS = new TMultiGraph();
  mg_hvE = new TMultiGraph();
  mg_hvR = new TMultiGraph();

  // Parse scan specs upfront to size the legend cleanly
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
      mg_QR->Add(MakeStyledGraph(kSizeAPV, q_exp_apv, r_exp_apv, eq_exp_apv, er_exp_apv, kBlack, 20));
      mg_gainQ->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, q_exp_apv, eg_apv, eq_exp_apv, kBlack, 20));
      mg_gainS->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, s_exp_apv, eg_apv, es_exp_apv, kBlack, 20));
      mg_gainE->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, e_exp_apv, eg_apv, ee_exp_apv, kBlack, 20));
      mg_gainR->Add(MakeStyledGraph(kSizeAPV, g_exp_apv, r_exp_apv, eg_apv, er_exp_apv, kBlack, 20));
      mg_hvQ->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, q_exp_apv, ehv_exp_apv, eq_exp_apv, kBlack, 20));
      mg_hvS->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, s_exp_apv, ehv_exp_apv, es_exp_apv, kBlack, 20));
      mg_hvE->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, e_exp_apv, ehv_exp_apv, ee_exp_apv, kBlack, 20));
      mg_hvR->Add(MakeStyledGraph(kSizeAPV, hv_exp_apv, r_exp_apv, ehv_exp_apv, er_exp_apv, kBlack, 20));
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
      mg_QR->Add(MakeStyledGraph(kSizeTIGER, q_exp_tiger, r_exp_tiger, eq_tiger, er_tiger, kBlack, 20));
      mg_gainQ->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, q_exp_tiger, eg_tiger, eq_tiger, kBlack, 20));
      mg_gainS->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, s_exp_tiger, eg_tiger, es_tiger, kBlack, 20));
      mg_gainE->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, e_exp_tiger, eg_tiger, ee_tiger, kBlack, 20));
      mg_gainR->Add(MakeStyledGraph(kSizeTIGER, g_exp_tiger, r_exp_tiger, eg_tiger, er_tiger, kBlack, 20));
      mg_hvQ->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, q_exp_tiger, ehv_exp_tiger, eq_tiger, kBlack, 20));
      mg_hvS->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, s_exp_tiger, ehv_exp_tiger, es_tiger, kBlack, 20));
      mg_hvE->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, e_exp_tiger, ehv_exp_tiger, ee_tiger, kBlack, 20));
      mg_hvR->Add(MakeStyledGraph(kSizeTIGER, hv_exp_tiger, r_exp_tiger, ehv_exp_tiger, er_tiger, kBlack, 20));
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
  } else {
    cout << "ERROR: unknown mode '" << mode << "'. Use \"APV\", \"TIGER\", or \"TORA\"." << endl;
    return;
  }

  const int palette[] = {kRed, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2};
  const int markers[] = {20, 21, 22, 23, 24, 25};
  const int n_pal = sizeof(palette) / sizeof(palette[0]);

  for (size_t i = 0; i < scan_specs.size(); ++i) {
    vector<string> parts = SplitStr(scan_specs[i], ':');
    if (parts.empty()) continue;
    vector<int> runs = ParseRunList(parts[0]);
    string label = (parts.size() >= 2) ? parts[1]
                                       : Form("Simulated %s (%s)", mode.Data(), parts[0].c_str());
    int color = (parts.size() >= 3) ? stoi(parts[2]) : palette[i % n_pal];
    int mstyle = markers[i % n_pal];
    Add_scan_runs(runs, g_ref, hv_ref, q_exp, s_exp, e_exp, r_exp,
                  n_ref, n_evt_err, color, mstyle, label, data_dir);
  }

  TString out_pdf = tag.IsNull()
      ? Form("%s/HVscan_%s.pdf", out_dir.Data(), mode.Data())
      : Form("%s/HVscan_%s_%s.pdf", out_dir.Data(), mode.Data(), tag.Data());

  TCanvas* c1 = new TCanvas("c1", "", 1200, 600);
  c1->SetGrid();
  c1->SetGridx();
  c1->SetGridy();

  DrawPage(c1, mg_QS,    plot_title, "Charge [fC]", "Cluster Size",             0,   200, 0,   8,   out_pdf + "(", true);
  DrawPage(c1, mg_QE,    plot_title, "Charge [fC]", "Efficiency",               0,   200, 0,   1.2, out_pdf,       false);
  DrawPage(c1, mg_QR,    plot_title, "Charge [fC]", "Spatial resolution [um]",  0,   200, 0,   400, out_pdf,       false);
  DrawPage(c1, mg_gainQ, plot_title, "Gain",        "Charge [fC]",              0, 16000, 0,   200, out_pdf,       true);
  DrawPage(c1, mg_gainS, plot_title, "Gain",        "Cluster Size",             0, 16000, 0,   8,   out_pdf,       true);
  DrawPage(c1, mg_gainE, plot_title, "Gain",        "Efficiency",               0, 16000, 0,   1.2, out_pdf,       false);
  DrawPage(c1, mg_gainR, plot_title, "Gain",        "Spatial resolution [um]",  0, 16000, 0,   400, out_pdf,       false);
  DrawPage(c1, mg_hvQ,   plot_title, "HV [V]",      "Charge [fC]",            380,   700, 0,   200, out_pdf,       true);
  DrawPage(c1, mg_hvS,   plot_title, "HV [V]",      "Cluster Size",           380,   700, 0,   8,   out_pdf,       true);
  DrawPage(c1, mg_hvE,   plot_title, "HV [V]",      "Efficiency",             380,   700, 0,   1.2, out_pdf,       true);
  DrawPage(c1, mg_hvR,   plot_title, "HV [V]",      "Spatial resolution [um]",380,   700, 0,   400, out_pdf + ")", false);

  cout << "Saved multi-page PDF: " << out_pdf << endl;
  delete c1;
}
