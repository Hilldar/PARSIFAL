#!/usr/bin/env python3
"""
Thin orchestrator to generate the 2 official PARSIFAL TIGER reference plots
against experimental data:
  1) pdf/HVscan_TIGER_<tag>.pdf                  (via src/Plot/HVscan.C)
  2) pdf/compare_TIGER_dists_<tag>_overview.pdf  (via src/Plot/plot_TIGER_dists.py + exp_HVscan_TIGER.pdf)
"""
import argparse
import os
import subprocess
import sys


def main():
    ap = argparse.ArgumentParser(description="Generate the 2 official TIGER reference plots.")
    ap.add_argument("--runs", required=True, help="15 TIGER run IDs ordered by HV 400..680 V (e.g. 2760-2774)")
    ap.add_argument("--label", default="Riegler8", help="Legend label for simulated series")
    ap.add_argument("--tag", default="Riegler8", help="Output filename tag (e.g. Riegler8_200)")
    ap.add_argument("--data-dir", default="data", help="Base data directory (default: data)")
    ap.add_argument("--angle", type=int, default=0, help="Angle suffix (default: 0)")
    ap.add_argument("--out-dir", default="pdf", help="Output directory (default: pdf)")
    ap.add_argument("--extra-scans", default="",
                    help="Optional extra semicolon-separated scans for HVscan.C (e.g. '10-24:0 STD')")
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
        if args.extra_scans:
            scan_spec = f"{args.extra_scans};{scan_spec}"
        use_rms = "true" if args.res_mode == "rms" else "false"
        use_dg = "true" if args.res_mode == "dg" else "false"
        root_call = (
            f'{hv_macro}("TIGER", "{scan_spec}", "{args.tag}", "{args.data_dir}", "{args.out_dir}", '
            f'0, true, 0.0, 400.0, {use_rms}, 380.0, {use_dg}, {args.sigma_tel})'
        )
        subprocess.run(["root", "-l", "-b", "-q", root_call], check=True)

    # 2) Official 15-HV Distributions Overview PDF via src/Plot/plot_TIGER_dists.py
    dists_cmd = [
        sys.executable, os.path.join(script_dir, "plot_TIGER_dists.py"),
        "--runs", args.runs, "--label", args.label, "--tag", args.tag,
        "--data-dir", args.data_dir, "--angle", str(args.angle), "--out-dir", args.out_dir,
    ]
    subprocess.run(dists_cmd, check=True)


if __name__ == "__main__":
    main()
