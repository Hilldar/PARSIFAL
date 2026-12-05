#!/usr/bin/env python3
"""
Generate the official 10-HV APV25 Q(t) waveform comparison PDF
(pdf/compare_APV_Qt_<tag>_10HV.pdf) by reading experimental waveforms
directly from src/Plot/apv_exp_HVscan.pdf and simulated apv_Qi_0..7
histograms from data/<run>/run_angle<angle>.root.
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
from matplotlib.backends.backend_pdf import PdfPages

HVS_ORDERED = [520, 550, 560, 580, 600, 610, 630, 640, 660, 670]
GAINS_BY_HV = {
    520: 460, 550: 880, 560: 1100, 580: 1700, 600: 2600,
    610: 3250, 630: 5000, 640: 6250, 660: 9700, 670: 12000,
}
QBIN_TITLES = [
    "apv_Qi_0 (0-10 fC)", "apv_Qi_1 (10-20 fC)", "apv_Qi_2 (20-30 fC)", "apv_Qi_3 (30-40 fC)",
    "apv_Qi_4 (40-50 fC)", "apv_Qi_5 (50-60 fC)", "apv_Qi_6 (60-70 fC)", "apv_Qi_7 (70-80 fC)",
]


def parse_run_spec(spec):
    """Parse '2750-2759' or comma-separated list of 10 run IDs."""
    runs = []
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = map(int, part.split("-", 1))
            runs.extend(range(a, b + 1))
        else:
            runs.append(int(part))
    if len(runs) != 10:
        raise ValueError(f"Expected 10 APV runs matching HVs {HVS_ORDERED}, got {len(runs)}: {runs}")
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


def parse_exp_qt_pdf(pdf_path):
    """
    Parse experimental apv_Qi_0..7 waveforms directly from src/Plot/apv_exp_HVscan.pdf.
    Calibrates each panel's Y-axis linearly against its major tick marks and tick labels
    (correctly handling panels where ROOT sets ymin < 0 due to slight undershoot).
    """
    streams = extract_pdf_page_streams(pdf_path)
    out = {}
    for st in streams:
        m = re.search(r"apv_Qi_0\s*-\s*Run\s*(\d+)\s*\\?\(HV\s*(\d+)\s*V\\?\)", st)
        if not m:
            continue
        exp_run, hv = int(m.group(1)), int(m.group(2))

        # Collect unique panel frames (fx, fy, fw, fh, stream_offset)
        frames = []
        for fm in re.finditer(r"([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+re\s+S", st):
            fx, fy, fw, fh = map(float, fm.groups())
            if 90 < fw < 120 and 115 < fh < 150:
                if not any(abs(fx - a) < 1.0 and abs(fy - b) < 1.0 for a, b, _, _, _ in frames):
                    frames.append((fx, fy, fw, fh, fm.start()))
        frames.sort(key=lambda f: f[4])

        panels = {}
        for i, (fx, fy, fw, fh, pos) in enumerate(frames):
            end = frames[i + 1][4] if i + 1 < len(frames) else len(st)
            chunk = st[pos:end]
            qm = re.search(r"apv_Qi_(\d+)", chunk)
            if not qm:
                continue
            qi = int(qm.group(1))

            # Major Y-axis ticks on left edge of frame (length ~3.13 pt vs minor ~1.56 pt)
            maj_y = sorted(set(
                round(float(tm.group(2)), 4)
                for tm in re.finditer(r"([\d.]+)\s+([\d.]+)\s+m\s+([\d.]+)\s+([\d.]+)\s+l\s+S", chunk)
                if abs(float(tm.group(2)) - float(tm.group(4))) < 0.05
                and abs(float(tm.group(3)) - fx) < 0.2
                and 2.2 < float(tm.group(1)) - fx < 5.0
                and fy - 0.5 <= float(tm.group(2)) <= fy + fh + 0.5
            ))

            # Y-axis numeric tick labels placed left of frame
            ylabels = []
            for lm in re.finditer(
                r"1\s+0\s+0\s+1\s+([\d.]+)\s+([\d.]+)\s+cm\s+BT\s+/F\d+\s+[\d.]+\s+Tf\s+\(([^)]+)\)\s+Tj\s+ET",
                chunk
            ):
                tx, ty, txt = float(lm.group(1)), float(lm.group(2)), lm.group(3)
                if fx - 20.0 < tx < fx - 0.5 and fy - 3.5 <= ty <= fy + fh + 5.0:
                    try:
                        ylabels.append((ty, float(txt)))
                    except ValueError:
                        pass
            ylabels.sort(key=lambda p: p[0])

            # Locate the '0' tick label; any label below it corresponds to a negative value
            # (ROOT renders the minus sign separately via Symbol font)
            zero_cands = [ty for ty, v in ylabels if abs(v) < 1e-12]
            if len(zero_cands) != 1:
                raise RuntimeError(f"HV {hv} Qi_{qi}: could not uniquely locate y=0 tick ({ylabels})")
            ty0 = zero_cands[0]

            pts_y, pts_v = [], []
            for ty, v in ylabels:
                nearest_tick = min(maj_y, key=lambda my: abs(my - (ty + 1.5)))
                signed_v = -abs(v) if ty < ty0 - 2.0 else abs(v)
                pts_y.append(nearest_tick)
                pts_v.append(signed_v)
            ay, by = np.polyfit(pts_y, pts_v, 1)
            fit_err = float(np.max(np.abs(ay * np.array(pts_y) + by - np.array(pts_v))))
            if fit_err > 1e-4:
                raise RuntimeError(f"HV {hv} Qi_{qi}: Y-axis tick fit residual too large ({fit_err:.2e})")

            # Red experimental histogram path
            rm = re.search(r"1\s+0\s+0\s+RG\s+1\s+0\s+0\s+rg\s+(.*?)\s+S\b", chunk)
            vals = [0.0] * 27
            if rm:
                pts = [(float(x), float(y)) for x, y in re.findall(r"([\d.]+)\s+([\d.]+)\s+[ml]", rm.group(1))]
                bw = fw / 27.0
                for k in range(len(pts) - 1):
                    x0, y0 = pts[k]
                    x1, y1 = pts[k + 1]
                    if abs(y0 - y1) < 0.05 and abs(x1 - x0) > 0.5 * bw:
                        xc = 0.5 * (x0 + x1)
                        bi = int(round((xc - fx) / bw - 0.5))
                        if 0 <= bi < 27:
                            vals[bi] = float(ay * y0 + by)
            panels[qi] = vals

        out[hv] = {
            "exp_run": exp_run,
            "gain": GAINS_BY_HV.get(hv, 0),
            "apv_Qi": panels,
        }
    return out


def extract_sim_qt(runs, data_dir, angle):
    """Extract simulated apv_Qi_0..7 histograms for 10 runs in a single ROOT batch call."""
    with tempfile.TemporaryDirectory(prefix="apv_qt_") as tmp:
        macro_path = os.path.join(tmp, "extract_qt.C")
        json_path = os.path.join(tmp, "sim_qt.json")
        run_list_cpp = ", ".join(str(r) for r in runs)
        macro = f"""
#include <TFile.h>
#include <TH1F.h>
#include <fstream>

void extract_qt() {{
  const int runs[10] = {{{run_list_cpp}}};
  std::ofstream out("{json_path}");
  out << "{{\\n";
  for (int ir = 0; ir < 10; ++ir) {{
    int r = runs[ir];
    TFile f(Form("{data_dir}/%d/run_angle{angle}.root", r), "READ");
    out << "  \\"" << r << "\\": {{\\n";
    for (int qi = 0; qi < 8; ++qi) {{
      TH1F *h = f.IsZombie() ? nullptr : (TH1F*)f.Get(Form("apv_Qi_%d", qi));
      out << "    \\"" << qi << "\\": [";
      if (h && h->GetNbinsX() >= 27) {{
        for (int b = 1; b <= 27; ++b) {{
          if (b > 1) out << ",";
          out << Form("%.6f", h->GetBinContent(b));
        }}
      }}
      out << "]" << (qi < 7 ? "," : "") << "\\n";
    }}
    out << "  }}" << (ir < 9 ? "," : "") << "\\n";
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


def norm_area(arr):
    """Area-normalize a 27-bin APV waveform so sum(bins) = 1."""
    a = np.asarray(arr, dtype=float)
    s = np.sum(a)
    if s <= 0:
        return np.zeros_like(a)
    return a / s


def shift_array(arr, shift):
    """Shift a 1D array by integer bins, padding with zeros."""
    out = np.zeros_like(arr)
    if shift == 0:
        return arr.copy()
    if shift > 0:
        out[shift:] = arr[:-shift]
    else:
        out[:shift] = arr[-shift:]
    return out


def find_best_shift(sim_by_hv, exp_by_hv):
    """Find single global integer 25-ns bin shift minimizing RMSE over non-empty waveforms."""
    best_s, best_err = 0, 1e9
    for sh in range(-8, 9):
        sq_errs = []
        for hv in HVS_ORDERED:
            for qi in range(7):
                e = np.array(exp_by_hv[hv]["apv_Qi"][qi], dtype=float)
                s = np.array(sim_by_hv[hv][str(qi)], dtype=float)
                if np.max(e) <= 0.01 or np.sum(s) <= 0:
                    continue
                en = norm_area(e)
                sn = shift_array(norm_area(s), sh)
                sq_errs.append(np.mean((sn - en) ** 2))
        if sq_errs:
            rmse = float(np.sqrt(np.mean(sq_errs)))
            if rmse < best_err:
                best_err = rmse
                best_s = sh
    return best_s


def make_qt_pdf(sim_by_hv, exp_by_hv, label, out_pdf, fixed_shift=None):
    """Render the 10-page compare_APV_Qt_<tag>_10HV.pdf comparison."""
    shift = fixed_shift if fixed_shift is not None else find_best_shift(sim_by_hv, exp_by_hv)
    t_edges = np.arange(28) * 25.0  # 0..675 ns (27 bins of 25 ns)

    rmses_all = []
    rmses_groups = {"Q0-1": [], "Q2-4": [], "Q5-7": []}

    with PdfPages(out_pdf) as pdf:
        for hv in HVS_ORDERED:
            exp_e = exp_by_hv[hv]
            sim_e = sim_by_hv[hv]
            fig, axes = plt.subplots(2, 4, figsize=(16, 8.2))
            fig.suptitle(
                f"APV25 Q(t) Waveforms — HV {hv} V (Gain {exp_e['gain']}, Exp Run {exp_e['exp_run']}) | "
                f"{label} (shift={shift:+d} bins = {shift*25:+d} ns)",
                fontsize=12.5, fontweight="bold"
            )
            for qi in range(8):
                ax = axes[qi // 4, qi % 4]
                e_raw = np.array(exp_e["apv_Qi"][qi], dtype=float)
                s_raw = np.array(sim_e[str(qi)], dtype=float)
                has_e = np.max(e_raw) > 0.01
                has_s = np.sum(s_raw) > 0

                if has_e:
                    e_n = norm_area(e_raw)
                    ax.stairs(e_n, t_edges, color="red", lw=1.8, label=f"Exp Run {exp_e['exp_run']} ({hv} V)")
                if has_s:
                    s_n = shift_array(norm_area(s_raw), shift)
                    ax.stairs(s_n, t_edges, color="#1f77b4", lw=1.8, label=label)

                rmse_txt = ""
                if has_e and has_s:
                    rmse = float(np.sqrt(np.mean((s_n - e_n) ** 2)))
                    rmses_all.append(rmse)
                    if qi <= 1:
                        rmses_groups["Q0-1"].append(rmse)
                    elif qi <= 4:
                        rmses_groups["Q2-4"].append(rmse)
                    else:
                        rmses_groups["Q5-7"].append(rmse)
                    rmse_txt = f" | RMSE={rmse:.4f}"

                ax.axhline(0.0, color="gray", lw=0.7, ls="-", alpha=0.5)
                ax.set_title(f"{QBIN_TITLES[qi]}{rmse_txt}", fontsize=9.5, fontweight="bold")
                ax.set_xlabel("Time [ns]", fontsize=8.5)
                ax.set_ylabel("Normalized Q(t)", fontsize=8.5)
                ax.set_xlim(0, 675)
                ax.grid(True, ls=":", alpha=0.5)
                if has_e or has_s:
                    ax.legend(fontsize=7.5, loc="upper right", framealpha=0.85)

            plt.tight_layout(rect=[0, 0, 1, 0.94])
            pdf.savefig(fig, dpi=140)
            plt.close(fig)

    mean_all = float(np.mean(rmses_all)) if rmses_all else 0.0
    g_str = ", ".join(f"{k}={np.mean(v):.4f}" for k, v in rmses_groups.items() if v)
    print(f"[Q(t)] Saved {out_pdf} | shift={shift:+d} bins ({shift*25:+d} ns) | "
          f"RMSE_Qt={mean_all:.4f} ({g_str})")


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_pdf = os.path.join(script_dir, "apv_exp_HVscan.pdf")

    ap = argparse.ArgumentParser(description="Generate 10-HV APV25 Q(t) comparison PDF.")
    ap.add_argument("--runs", required=True, help="10 APV run IDs ordered by HV 520..670 V (e.g. 2750-2759)")
    ap.add_argument("--label", default="Riegler8", help="Legend label for simulated series")
    ap.add_argument("--tag", default="Riegler8", help="Output filename tag (e.g. Riegler8_1k)")
    ap.add_argument("--data-dir", default="data", help="Base data directory (default: data)")
    ap.add_argument("--angle", type=int, default=0, help="Angle suffix (default: 0)")
    ap.add_argument("--out-dir", default="pdf", help="Output directory (default: pdf)")
    ap.add_argument("--exp-pdf", default=default_pdf, help="Path to experimental apv_exp_HVscan.pdf")
    ap.add_argument("--shift", type=int, default=None, help="Optional fixed integer 25-ns bin shift")
    args = ap.parse_args()

    if not os.path.exists(args.exp_pdf):
        sys.exit(f"ERROR: missing experimental PDF {args.exp_pdf}")

    runs = parse_run_spec(args.runs)
    os.makedirs(args.out_dir, exist_ok=True)

    exp_by_hv = parse_exp_qt_pdf(args.exp_pdf)
    sim_by_hv = extract_sim_qt(runs, args.data_dir, args.angle)

    out_pdf = os.path.join(args.out_dir, f"compare_APV_Qt_{args.tag}_10HV.pdf")
    make_qt_pdf(sim_by_hv, exp_by_hv, args.label, out_pdf, fixed_shift=args.shift)


if __name__ == "__main__":
    main()
