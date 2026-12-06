#!/usr/bin/env python3
"""
Thin orchestrator to generate the 3 official PARSIFAL APV25 reference plots
against experimental data:
  1) pdf/HVscan_APV_<tag>.pdf                  (via src/Plot/HVscan.C)
  2) pdf/compare_APV_Qt_<tag>_10HV.pdf         (via src/Plot/plot_APV_Qt.py + apv_exp_HVscan.pdf)
  3) pdf/compare_APV_dists_<tag>_overview.pdf  (via src/Plot/plot_APV_dists.py + exp_HVscan_APV.pdf)
"""
import argparse
import os
import subprocess
import sys


def main():
    ap = argparse.ArgumentParser(description="Generate the 3 official APV25 reference plots.")
    ap.add_argument("--runs", required=True, help="10 APV run IDs ordered by HV 520..670 V (e.g. 2750-2759)")
    ap.add_argument("--label", default="Riegler8", help="Legend label for simulated series")
    ap.add_argument("--tag", default="Riegler8", help="Output filename tag (e.g. Riegler8_1k)")
    ap.add_argument("--data-dir", default="data", help="Base data directory (default: data)")
    ap.add_argument("--angle", type=int, default=0, help="Angle suffix (default: 0)")
    ap.add_argument("--out-dir", default="pdf", help="Output directory (default: pdf)")
    ap.add_argument("--shift", type=int, default=None, help="Optional fixed integer 25-ns bin shift for Q(t)")
    ap.add_argument("--res-mode", choices=["dg", "core", "rms"], default="dg",
                    help="Resolution metric for HVscan.C: dg (double-Gaussian, default), core, or rms")
    ap.add_argument("--sigma-tel", type=float, default=30.0,
                    help="Tracking telescope resolution [um] added in quadrature in HVscan.C (default: 30.0)")
    ap.add_argument("--skip-hvscan", action="store_true", help="Skip running src/Plot/HVscan.C")
    args = ap.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(args.out_dir, exist_ok=True)

    # 1) Official ROOT HVscan multi-page PDF via src/Plot/HVscan.C
    if not args.skip_hvscan:
        hv_macro = os.path.join(script_dir, "HVscan.C")
        scan_spec = f"{args.runs}:{args.label}"
        use_rms = "true" if args.res_mode == "rms" else "false"
        use_dg = "true" if args.res_mode == "dg" else "false"
        root_call = (
            f'{hv_macro}("APV", "{scan_spec}", "{args.tag}", "{args.data_dir}", "{args.out_dir}", '
            f'0, true, 0.0, 400.0, {use_rms}, 380.0, {use_dg}, {args.sigma_tel})'
        )
        subprocess.run(["root", "-l", "-b", "-q", root_call], check=True)

    # 2) Official 10-HV APV Q(t) PDF via src/Plot/plot_APV_Qt.py
    qt_cmd = [
        sys.executable, os.path.join(script_dir, "plot_APV_Qt.py"),
        "--runs", args.runs, "--label", args.label, "--tag", args.tag,
        "--data-dir", args.data_dir, "--angle", str(args.angle), "--out-dir", args.out_dir,
    ]
    if args.shift is not None:
        qt_cmd.extend(["--shift", str(args.shift)])
    subprocess.run(qt_cmd, check=True)

    # 3) Official 10-HV Distributions Overview PDF via src/Plot/plot_APV_dists.py
    dists_cmd = [
        sys.executable, os.path.join(script_dir, "plot_APV_dists.py"),
        "--runs", args.runs, "--label", args.label, "--tag", args.tag,
        "--data-dir", args.data_dir, "--angle", str(args.angle), "--out-dir", args.out_dir,
    ]
    subprocess.run(dists_cmd, check=True)


if __name__ == "__main__":
    main()
