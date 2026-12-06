#!/usr/bin/env python3
"""
Generate the official 15-HV TIGER distributions overview PDF
(pdf/compare_TIGER_dists_<tag>_overview.pdf, 15 rows x 3 columns:
Cluster Size, Cluster Charge, Hit Charge) by reading experimental points
directly from src/Plot/exp_HVscan_TIGER.pdf and simulated trees from
data/<run>/run_angle<angle>.root.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import zlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HVS_ORDERED = [400, 420, 440, 460, 480, 500, 520, 540, 560, 580, 600, 620, 640, 660, 680]
GAINS_BY_HV = {
    400: 33, 420: 51, 440: 79, 460: 123, 480: 190,
    500: 294, 520: 455, 540: 704, 560: 1090, 580: 1686,
    600: 2609, 620: 4037, 640: 6246, 660: 9664, 680: 14953,
}


def parse_run_spec(spec):
    """Parse '2760-2774' or comma-separated list of 15 run IDs."""
    runs = []
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = map(int, part.split("-", 1))
            runs.extend(range(a, b + 1))
        else:
            runs.append(int(part))
    if len(runs) != 15:
        raise ValueError(f"Expected 15 TIGER runs matching HVs {HVS_ORDERED}, got {len(runs)}: {runs}")
    return runs


def extract_pdf_page_streams(pdf_path):
    """Decompress all page content streams in exact PDF page order (no external PDF deps)."""
    with open(pdf_path, "rb") as f:
        raw = f.read()
    obj_starts = [(m.start(), m.end(), int(m.group(1)))
                  for m in re.finditer(rb"(?:^|\r|\n)(\d+)\s+0\s+obj\b", raw)]
    objs = {}
    for i, (_, e, oid) in enumerate(obj_starts):
        end = obj_starts[i + 1][0] if i + 1 < len(obj_starts) else len(raw)
        objs[oid] = raw[e:end]

    page_ids = []
    for body in objs.values():
        if re.search(rb"/Type\s*/Pages\b", body):
            km = re.search(rb"/Kids\s*\[([^\]]+)\]", body)
            if km:
                page_ids = [int(x) for x in re.findall(rb"(\d+)\s+0\s+R", km.group(1))]
                break

    streams = []
    for pid in page_ids:
        pbody = objs[pid]
        cm = re.search(rb"/Contents\s+(\d+)\s+0\s+R", pbody)
        if not cm:
            cm = re.search(rb"/Contents\s*\[\s*(\d+)\s+0\s+R", pbody)
        cbody = objs[int(cm.group(1))]
        sm = re.search(rb"stream\r?\n", cbody)
        hdr = cbody[:sm.start()]
        lm_ref = re.search(rb"/Length\s+(\d+)\s+0\s+R", hdr)
        lm_lit = re.search(rb"/Length\s+(\d+)(?!\s+0\s+R)", hdr)
        if lm_ref:
            length = int(re.search(rb"(\d+)", objs[int(lm_ref.group(1))]).group(1))
            data = cbody[sm.end():sm.end() + length]
        elif lm_lit:
            length = int(lm_lit.group(1))
            data = cbody[sm.end():sm.end() + length]
        else:
            em = re.search(rb"\r?\nendstream", cbody[sm.end():])
            data = cbody[sm.end():sm.end() + em.start()]
        streams.append(zlib.decompress(data).decode("latin1"))
    return streams


def parse_exp_tiger_pdf(pdf_path):
    """
    Parse experimental Cluster Size, Cluster Charge, and Hit Charge markers
    directly from src/Plot/exp_HVscan_TIGER.pdf with exact major-tick Y calibration.
    """
    streams = extract_pdf_page_streams(pdf_path)
    x_ranges = {
        "cluster_size": (0.0, 15.0),
        "cluster_charge": (0.0, 300.0),
        "hit_charge": (0.0, 80.0),
    }
    out = {}
    for st in streams:
        m = re.search(r"HV\s*(\d+)\s*V\s*\\?\(Run\s*(\d+)\\?\)", st)
        if not m:
            continue
        hv, exp_run = int(m.group(1)), int(m.group(2))

        frames = []
        for fm in re.finditer(r"([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+re\s+S", st):
            fx, fy, fw, fh = map(float, fm.groups())
            if fw > 100 and fh > 100:
                if not any(abs(fx - a) < 1.0 and abs(fy - b) < 1.0 for a, b, _, _, _ in frames):
                    frames.append((fx, fy, fw, fh, fm.start()))
        frames.sort(key=lambda f: f[4])

        rec = {"exp_run": exp_run, "gain": GAINS_BY_HV.get(hv, 0)}
        for i, (fx, fy, fw, fh, pos) in enumerate(frames):
            end = frames[i + 1][4] if i + 1 < len(frames) else len(st)
            chunk = st[pos:end]
            cl = chunk.lower()
            if "cluster size" in cl:
                key = "cluster_size"
            elif "cluster charge" in cl:
                key = "cluster_charge"
            elif "hit charge" in cl:
                key = "hit_charge"
            else:
                raise RuntimeError(f"Unrecognized panel on HV {hv}")

            # Major Y-axis ticks on left edge of frame
            maj_y = sorted(set(
                round(float(tm.group(2)), 4)
                for tm in re.finditer(r"([\d.]+)\s+([\d.]+)\s+m\s+([\d.]+)\s+([\d.]+)\s+l\s+S", chunk)
                if abs(float(tm.group(2)) - float(tm.group(4))) < 0.05
                and abs(float(tm.group(3)) - fx) < 0.2
                and 3.0 < float(tm.group(1)) - fx < 6.0
                and fy - 0.5 <= float(tm.group(2)) <= fy + fh + 0.5
            ))

            # Y-axis numeric labels left of frame (ty >= fy - 3.5 excludes X-axis '0' label)
            ylabels = []
            for lm in re.finditer(
                r"1\s+0\s+0\s+1\s+([\d.]+)\s+([\d.]+)\s+cm\s+BT\s+/F\d+\s+[\d.]+\s+Tf\s+\(([^)]+)\)\s+Tj\s+ET",
                chunk
            ):
                tx, ty, txt = float(lm.group(1)), float(lm.group(2)), lm.group(3)
                if fx - 25.0 < tx < fx - 0.5 and fy - 3.5 <= ty <= fy + fh + 5.0:
                    try:
                        ylabels.append((ty, float(txt)))
                    except ValueError:
                        pass
            ylabels.sort(key=lambda p: p[0])

            zero_cands = [ty for ty, v in ylabels if abs(v) < 1e-12]
            if len(zero_cands) != 1:
                raise RuntimeError(f"HV {hv} {key}: could not uniquely locate y=0 tick ({ylabels})")
            ty0 = zero_cands[0]

            pts_y = [min(maj_y, key=lambda my: abs(my - (ty + 2.0))) for ty, _ in ylabels]
            pts_v = [-abs(v) if ty < ty0 - 2.0 else abs(v) for ty, v in ylabels]
            ay, by = np.polyfit(pts_y, pts_v, 1)
            fit_err = float(np.max(np.abs(ay * np.array(pts_y) + by - np.array(pts_v))))
            if fit_err > 1e-4:
                raise RuntimeError(f"HV {hv} {key}: Y-axis tick fit residual too large ({fit_err:.2e})")

            # Locate legend box so its marker circle is excluded from data points
            leg_boxes = [
                (float(lb.group(1)), float(lb.group(2)), float(lb.group(3)), float(lb.group(4)))
                for lb in re.finditer(r"([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+re\s+b\*", chunk)
                if 30.0 < float(lb.group(3)) < 90.0 and 10.0 < float(lb.group(4)) < 30.0
            ]

            xmin, xmax = x_ranges[key]
            xs, ys = [], []
            for cm in re.finditer(
                r"([\d.]+)\s+([\d.]+)\s+m\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+([\d.]+)\s+c\s+"
                r"[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+c\s+h\s+f",
                chunk
            ):
                x1, y1, x2, y2 = map(float, cm.groups())
                cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
                in_leg = any(lx <= cx <= lx + lw and ly <= cy <= ly + lh for lx, ly, lw, lh in leg_boxes)
                if not in_leg and fx - 1.0 <= cx <= fx + fw + 1.0 and fy - 1.0 <= cy <= fy + fh + 1.0:
                    xs.append(xmin + (cx - fx) / fw * (xmax - xmin))
                    ys.append(ay * cy + by)
            rec[key] = {"x": xs, "y": ys}

        out[hv] = rec
    return out


def extract_sim_tiger_dists(runs, data_dir, angle):
    """Extract simulated Cluster Size, Cluster Charge, and Hit Charge distributions in one ROOT call."""
    with tempfile.TemporaryDirectory(prefix="tiger_dists_") as tmp:
        macro_path = os.path.join(tmp, "extract_dists.C")
        json_path = os.path.join(tmp, "sim_dists.json")
        run_list_cpp = ", ".join(str(r) for r in runs)
        macro = f"""
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TMath.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <fstream>

static int FindSmoothedPeakBin(const TH1* h) {{
  const int nb = h->GetNbinsX();
  if (nb <= 0) return 1;
  int best_bin = h->GetMaximumBin();
  double best_sum = -1.0;
  for (int b = 1; b <= nb; ++b) {{
    double s = 0.0;
    const int lo = std::max(1, b - 2);
    const int hi = std::min(nb, b + 2);
    for (int k = lo; k <= hi; ++k) s += h->GetBinContent(k);
    if (s > best_sum) {{ best_sum = s; best_bin = b; }}
  }}
  return best_bin;
}}

static void FitBoundedGaussian(TH1* h, TF1* f, double min_sigma, double max_sigma) {{
  const double n_ent = h->GetEntries();
  if (n_ent <= 0) {{ f->SetParameters(0.0, 0.0, max_sigma); return; }}
  const double bin_w = h->GetBinWidth(1);
  double probs[3] = {{0.15865, 0.50, 0.84135}};
  double q[3] = {{0.0, 0.0, 0.0}};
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
  const double x_lo = h->GetXaxis()->GetXmin();
  const double x_hi = h->GetXaxis()->GetXmax();
  const double mean_tol = std::max(3.0 * bin_w, 0.75 * init_sigma);
  const double mean_lo = std::max(x_lo, peak_x - mean_tol);
  const double mean_hi = std::min(x_hi, peak_x + mean_tol);
  const double amp_init = std::max(1.0, n_ent * bin_w / (std::sqrt(2.0 * TMath::Pi()) * init_sigma));
  const double amp_hi = std::max(peak_y * 5.0, amp_init * 5.0) + 1.0;

  double fit_lo = x_lo, fit_hi = x_hi;
  if (n_ent >= 25.0) {{
    const double core_half = std::max(5.0 * bin_w, 3.0 * init_sigma);
    fit_lo = std::max(x_lo, peak_x - core_half);
    fit_hi = std::min(x_hi, peak_x + core_half);
  }}
  f->SetRange(fit_lo, fit_hi);
  f->SetParameters(amp_init, peak_x, init_sigma);
  f->SetParLimits(0, 0.0, amp_hi);
  f->SetParLimits(1, mean_lo, mean_hi);
  f->SetParLimits(2, min_sigma, max_sigma);
  int status = h->Fit(f, "LQRBN0");
  double fit_mean = f->GetParameter(1);
  double fit_sigma = std::fabs(f->GetParameter(2));
  if (status % 1000 == 0 && fit_sigma >= min_sigma && fit_sigma <= max_sigma &&
      fit_mean >= mean_lo && fit_mean <= mean_hi) {{
    f->SetParameter(2, fit_sigma);
    return;
  }}
  f->SetRange(x_lo, x_hi);
  f->SetParameters(amp_init, median, init_sigma);
  f->SetParLimits(0, 0.0, amp_hi);
  f->SetParLimits(1, std::max(x_lo, median - mean_tol), std::min(x_hi, median + mean_tol));
  f->SetParLimits(2, min_sigma, max_sigma);
  status = h->Fit(f, "LQBN0");
  fit_sigma = std::fabs(f->GetParameter(2));
  if (status % 1000 != 0 || fit_sigma < min_sigma || fit_sigma > max_sigma) {{
    f->SetParameters(amp_init, median, init_sigma);
  }} else {{
    f->SetParameter(2, fit_sigma);
  }}
}}

struct SigCand {{
  double res_cc;
  int size;
  double charge;
  std::vector<double> hit_charges;
}};

void extract_dists() {{
  const int runs[15] = {{{run_list_cpp}}};
  std::ofstream out("{json_path}");
  out << "{{\\n";
  for (int ir = 0; ir < 15; ++ir) {{
    int r = runs[ir];
    TFile f(Form("{data_dir}/%d/run_angle{angle}.root", r), "READ");
    TTree *t = f.IsZombie() ? nullptr : (TTree*)f.Get("tree");
    double geo_pitch1 = 0.4;
    double ionio_posI[4] = {{0}}, ionio_posF[4] = {{0}};
    std::vector<double> *clQ = nullptr, *clPosX = nullptr, *hitQ = nullptr;
    std::vector<int> *clID = nullptr, *clS = nullptr, *clType = nullptr;
    std::vector<int> *hitType = nullptr, *hitClID = nullptr;
    std::vector<bool> *clHighQ = nullptr;
    if (t) {{
      if (t->GetBranch("geo_pitch1")) t->SetBranchAddress("geo_pitch1", &geo_pitch1);
      t->SetBranchAddress("ionio_positionI", ionio_posI);
      t->SetBranchAddress("ionio_positionF", ionio_posF);
      t->SetBranchAddress("cluster1d_ID", &clID);
      t->SetBranchAddress("cluster1d_charge", &clQ);
      t->SetBranchAddress("cluster1d_size", &clS);
      t->SetBranchAddress("cluster1d_type", &clType);
      t->SetBranchAddress("cluster1d_positionCC_X", &clPosX);
      t->SetBranchAddress("cluster1d_high_Q", &clHighQ);
      t->SetBranchAddress("hit_charge", &hitQ);
      t->SetBranchAddress("hit_type", &hitType);
      t->SetBranchAddress("hit_clusterID", &hitClID);
    }}
    // Binning matching experimental exp_HVscan_TIGER.pdf:
    // Cluster size: bins 1..14 (width 1)
    // Cluster charge: 30 bins [0, 300] fC (width 10 fC)
    // Hit charge: 26 bins [0, 80] fC (width 80/26 = 3.0769 fC, exact PDF bin centers)
    int hS[15] = {{0}};
    int hQ[30] = {{0}};
    int hH[26] = {{0}};
    int nS = 0, nQ = 0, nH = 0;
    double sumS = 0, sumQ = 0, sumH = 0;
    const double h_bw = 80.0 / 26.0;

    if (t && t->GetEntries() > 0) {{
      t->GetEntry(0);
      const double pitch_mm = (geo_pitch1 > 0.0) ? geo_pitch1 : 0.4;
      const double pre_win_mm = std::max(5.0, 4.0 * pitch_mm);
      const int n_res_bins = static_cast<int>(std::llround(2.0 * pre_win_mm / 0.010));
      TH1D h_CC_pre("h_CC_pre", "h_CC_pre", n_res_bins, -pre_win_mm, pre_win_mm);
      h_CC_pre.SetDirectory(nullptr);

      Long64_t nent = t->GetEntries();
      std::vector<SigCand> cands;
      cands.reserve(static_cast<size_t>(nent));

      for (Long64_t ie = 0; ie < nent; ++ie) {{
        t->GetEntry(ie);
        if (!clQ || !clS || !clType || !clPosX || !clHighQ || !clID) continue;
        const double x_true = 0.5 * (ionio_posI[0] + ionio_posF[0]);
        for (size_t ic = 0; ic < clQ->size(); ++ic) {{
          if ((*clType)[ic] != 1 || (*clS)[ic] <= 0 || !(*clHighQ)[ic]) continue;
          const double res_cc = (*clPosX)[ic] - x_true;
          if (std::fabs(res_cc) >= pre_win_mm) continue;
          h_CC_pre.Fill(res_cc);
          SigCand c{{res_cc, (*clS)[ic], (*clQ)[ic], {{}}}};
          if (hitQ && hitType && hitClID) {{
            const int cid = (*clID)[ic];
            for (size_t ih = 0; ih < hitQ->size(); ++ih) {{
              if ((*hitType)[ih] == 1 && (*hitClID)[ih] == cid) {{
                c.hit_charges.push_back((*hitQ)[ih]);
              }}
            }}
          }}
          cands.push_back(std::move(c));
        }}
      }}

      TF1 f_gaus("f_gaus", "gaus", -pre_win_mm, pre_win_mm);
      FitBoundedGaussian(&h_CC_pre, &f_gaus, 0.005, 2.0);
      const double cc_mean = f_gaus.GetParameter(1);
      const double half_win = 5.0 * std::fabs(f_gaus.GetParameter(2));

      for (const auto& c : cands) {{
        if (std::fabs(c.res_cc - cc_mean) >= half_win) continue;
        sumS += c.size; nS++;
        if (c.size >= 1 && c.size <= 14) hS[c.size]++;
        sumQ += c.charge; nQ++;
        int bq = (int)(c.charge / 10.0);
        if (bq >= 0 && bq < 30) hQ[bq]++;
        for (double hq : c.hit_charges) {{
          sumH += hq; nH++;
          int bh = (int)(hq / h_bw);
          if (bh >= 0 && bh < 26) hH[bh]++;
        }}
      }}
    }}

    out << "  \\"" << r << "\\": {{\\n";
    out << "    \\"nCl\\": " << nS << ", \\"meanS\\": " << (nS ? sumS/nS : 0.0)
        << ", \\"meanQ\\": " << (nQ ? sumQ/nQ : 0.0) << ", \\"meanH\\": " << (nH ? sumH/nH : 0.0) << ",\\n";
    out << "    \\"hS\\": [";
    for (int i = 1; i <= 14; ++i) {{ if (i > 1) out << ","; out << (nS ? (double)hS[i]/nS : 0.0); }}
    out << "],\\n";
    out << "    \\"hQ\\": [";
    for (int i = 0; i < 30; ++i) {{ if (i) out << ","; out << (nQ ? (double)hQ[i]/nQ : 0.0); }}
    out << "],\\n";
    out << "    \\"hH\\": [";
    for (int i = 0; i < 26; ++i) {{ if (i) out << ","; out << (nH ? (double)hH[i]/nH : 0.0); }}
    out << "]\\n";
    out << "  }}" << (ir < 14 ? "," : "") << "\\n";
  }}
  out << "}}\\n";
  out.close();
}}
"""
        with open(macro_path, "w") as mf:
            mf.write(macro)
        res = subprocess.run(
            ["root", "-l", "-b", "-q", macro_path],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        if res.returncode != 0:
            raise RuntimeError(f"ROOT extraction failed:\n{res.stderr}")
        with open(json_path) as jf:
            raw = json.load(jf)
        return {hv: raw[str(r)] for hv, r in zip(HVS_ORDERED, runs)}


def make_tiger_dists_overview(sim_by_hv, exp_by_hv, label, out_pdf):
    """Render 15-row x 3-column overview PDF (all 15 TIGER HVs: 400..680 V)."""
    nrows = len(HVS_ORDERED)
    fig, axes = plt.subplots(nrows, 3, figsize=(15.5, 2.35 * nrows))
    fig.suptitle(
        f"TIGER Distributions Overview (15 HVs) — {label} vs Experimental Data "
        f"(Cluster Size, Cluster Charge, Hit Charge)",
        fontsize=13.5, fontweight="bold", y=0.992
    )

    s_edges = np.arange(1, 16, 1.0)         # bins [1,2), ..., [14,15) matching exp centers 1.5..14.5
    q_edges = np.arange(0, 310, 10.0)       # 30 bins of 10 fC
    h_edges = np.linspace(0.0, 80.0, 27)    # 26 bins on [0, 80] fC (~3.08 fC, matching PDF)

    for row, hv in enumerate(HVS_ORDERED):
        exp_e = exp_by_hv[hv]
        sim_e = sim_by_hv[hv]
        gain = exp_e["gain"]
        ncl = sim_e["nCl"]

        # Col 0: Cluster Size
        ax = axes[row, 0]
        if ncl > 0:
            ax.stairs(sim_e["hS"], s_edges, fill=True, alpha=0.22, color="#1f77b4")
            ax.stairs(sim_e["hS"], s_edges, color="#1f77b4", lw=1.6,
                      label=f"{label} (<S>={sim_e['meanS']:.2f}, N={ncl})")
        else:
            ax.plot([], [], color="#1f77b4", lw=1.6, label=f"{label} (N=0)")
        ax.plot(exp_e["cluster_size"]["x"], exp_e["cluster_size"]["y"], "ko", ms=3.8,
                label=f"Exp Run {exp_e['exp_run']} ({hv} V)")
        ymax_s = max(0.35, 1.15 * max(max(sim_e["hS"], default=0.0),
                                      max(exp_e["cluster_size"]["y"], default=0.0)))
        ax.set_xlim(0, 15)
        ax.set_ylim(0, min(1.08, ymax_s))
        ax.set_ylabel(f"HV {hv} V (G={gain})\nFrequency", fontsize=8.2, fontweight="bold")
        if row == 0:
            ax.set_title("Cluster Size", fontsize=11, fontweight="bold")
        if row == nrows - 1:
            ax.set_xlabel("Cluster size [strips]", fontsize=9)
        ax.grid(True, ls=":", alpha=0.5)
        ax.legend(fontsize=7.0, loc="upper right", framealpha=0.85)

        # Col 1: Cluster Charge
        ax = axes[row, 1]
        if ncl > 0:
            ax.stairs(sim_e["hQ"], q_edges, fill=True, alpha=0.22, color="#1f77b4")
            ax.stairs(sim_e["hQ"], q_edges, color="#1f77b4", lw=1.6,
                      label=f"{label} (<Q>={sim_e['meanQ']:.1f} fC)")
        else:
            ax.plot([], [], color="#1f77b4", lw=1.6, label=f"{label} (N=0)")
        ax.plot(exp_e["cluster_charge"]["x"], exp_e["cluster_charge"]["y"], "ko", ms=3.6,
                label=f"Exp Run {exp_e['exp_run']}")
        ymax_q = max(0.20, 1.15 * max(max(sim_e["hQ"], default=0.0),
                                      max(exp_e["cluster_charge"]["y"], default=0.0)))
        ax.set_xlim(0, 300)
        ax.set_ylim(0, min(1.08, ymax_q))
        ax.set_ylabel("Freq / 10 fC", fontsize=8.2)
        if row == 0:
            ax.set_title("Cluster Charge [fC]", fontsize=11, fontweight="bold")
        if row == nrows - 1:
            ax.set_xlabel("Cluster charge [fC]", fontsize=9)
        ax.grid(True, ls=":", alpha=0.5)
        ax.legend(fontsize=7.0, loc="upper right", framealpha=0.85)

        # Col 2: Hit Charge
        ax = axes[row, 2]
        if ncl > 0:
            ax.stairs(sim_e["hH"], h_edges, fill=True, alpha=0.22, color="#1f77b4")
            ax.stairs(sim_e["hH"], h_edges, color="#1f77b4", lw=1.6,
                      label=f"{label} (<Q_hit>={sim_e['meanH']:.1f} fC)")
        else:
            ax.plot([], [], color="#1f77b4", lw=1.6, label=f"{label} (N=0)")
        ax.plot(exp_e["hit_charge"]["x"], exp_e["hit_charge"]["y"], "ko", ms=3.5,
                label=f"Exp Run {exp_e['exp_run']}")
        ax.set_xlim(0, 80)
        ax.set_ylim(0, 0.35 if hv >= 540 else 0.55)
        ax.set_ylabel("Freq / 3 fC", fontsize=8.2)
        if row == 0:
            ax.set_title("Hit Charge [fC]", fontsize=11, fontweight="bold")
        if row == nrows - 1:
            ax.set_xlabel("Hit charge [fC]", fontsize=9)
        ax.grid(True, ls=":", alpha=0.5)
        ax.legend(fontsize=7.0, loc="upper right", framealpha=0.85)

    plt.tight_layout(rect=[0, 0, 1, 0.980])
    plt.savefig(out_pdf)
    plt.close(fig)
    print(f"[TIGER Dists] Saved {out_pdf} ({nrows} HVs x 3 columns)")


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_pdf = os.path.join(script_dir, "exp_HVscan_TIGER.pdf")

    ap = argparse.ArgumentParser(description="Generate 15-HV TIGER distributions overview PDF.")
    ap.add_argument("--runs", required=True, help="15 TIGER run IDs ordered by HV 400..680 V (e.g. 2760-2774)")
    ap.add_argument("--label", default="Riegler8", help="Legend label for simulated series")
    ap.add_argument("--tag", default="Riegler8", help="Output filename tag (e.g. Riegler8_200)")
    ap.add_argument("--data-dir", default="data", help="Base data directory (default: data)")
    ap.add_argument("--angle", type=int, default=0, help="Angle suffix (default: 0)")
    ap.add_argument("--out-dir", default="pdf", help="Output directory (default: pdf)")
    ap.add_argument("--exp-pdf", default=default_pdf, help="Path to experimental exp_HVscan_TIGER.pdf")
    args = ap.parse_args()

    if not os.path.exists(args.exp_pdf):
        sys.exit(f"ERROR: missing experimental PDF {args.exp_pdf}")

    runs = parse_run_spec(args.runs)
    os.makedirs(args.out_dir, exist_ok=True)

    exp_by_hv = parse_exp_tiger_pdf(args.exp_pdf)
    sim_by_hv = extract_sim_tiger_dists(runs, args.data_dir, args.angle)

    out_pdf = os.path.join(args.out_dir, f"compare_TIGER_dists_{args.tag}_overview.pdf")
    make_tiger_dists_overview(sim_by_hv, exp_by_hv, args.label, out_pdf)


if __name__ == "__main__":
    main()
