#!/usr/bin/env python3
"""
Reproducible sweep driver for the PhysiVolt + CBHG v3.0 3D tumor-spheroid
bioelectric expansion ensemble (Bari Onco-Bioelectricity Symposium, Dec 2026).

Runs:
  1. Main 5-arm x 5-seed ensemble (seeds 713..717, R0=75 um, ±360 um, dx=30 um, 24 h):
     - zero_drive_uncoupled (live_current_scale=0.0, uncoupled)
     - full_3d              (live_current_scale=1.0, full_3d, G0=0.75 nS)
     - within_layers        (live_current_scale=1.0, within_layers, dz<=5 um)
     - edge_matched_3d      (live_current_scale=1.0, edge_matched_3d, persistent SplitMix64 hash)
     - gj_off               (live_current_scale=1.0, uncoupled, G0=0)
  2. Ceiling-free (±600 um, dx=50 um) + fixed-CAF-conductance (rule 11 removed)
     stromal polarity sign-flip control (n=3 seeds: 713..715):
     - big600_sink_full_3d   (I_caf = 0.0 pA, full_3d)
     - big600_source_full_3d (I_caf = +0.6 pA, full_3d)
     - big600_gj_off         (I_caf = 0.0 pA, uncoupled)
  3. Steady-state electrical relaxation check (live_step_s = 2.5 s = 5*tau_m, n=3 seeds):
     - tau5_full_3d vs tau5_gj_off

Usage:
  make load PROJ=bioelectric_epi_caf && make CC=/opt/homebrew/bin/g++-15 -j8
  python3 user_projects/bioelectric_epi_caf/run_spread_ensemble.py --out ./ensemble_out
"""

import argparse
import concurrent.futures
import os
import subprocess
import time
import xml.etree.ElementTree as ET


def build_jobs(include_controls=True):
    jobs = []
    for seed in [713, 714, 715, 716, 717]:
        for arm, topo, iscale in [
            ("hyperpolarized",  "uncoupled",       0.0),
            ("full_3d",         "full_3d",         1.0),
            ("edge_matched_3d", "edge_matched_3d", 1.0),
            ("within_layers",   "within_layers",   1.0),
            ("cx43_block",      "uncoupled",       1.0),
        ]:
            jobs.append((arm, seed, topo, iscale, 0.0, 360, 30, 0.25, False))
    if include_controls:
        for seed in [713, 714, 715]:
            jobs.append(("big600_sink_full_3d",   seed, "full_3d",   1.0, 0.0, 600, 50, 0.25, True))
            jobs.append(("big600_source_full_3d", seed, "full_3d",   1.0, 0.6, 600, 50, 0.25, True))
            jobs.append(("big600_gj_off",         seed, "uncoupled", 1.0, 0.0, 600, 50, 0.25, True))
            jobs.append(("tau5_full_3d",          seed, "full_3d",   1.0, 0.0, 360, 30, 2.50, False))
            jobs.append(("tau5_gj_off",           seed, "uncoupled", 1.0, 0.0, 360, 30, 2.50, False))
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=os.getcwd())
    ap.add_argument("--out", default="./ensemble_out")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--main-only", action="store_true")
    args = ap.parse_args()

    out_root = os.path.abspath(args.out)
    os.makedirs(out_root, exist_ok=True)
    base_xml = os.path.join(args.repo, "user_projects/bioelectric_epi_caf/config/PhysiCell_settings.xml")
    base_rules = os.path.join(args.repo, "user_projects/bioelectric_epi_caf/config/cell_rules.csv")
    binary = os.path.join(args.repo, "bioelectric_epi_caf")

    orig_rules = open(base_rules).read().strip().splitlines()
    fixed_caf_rules = [
        ln for ln in orig_rules
        if not ln.startswith("fibroblast,custom:depolarization_mV,increases,custom:gj_conductance_scale")
    ]
    fixed_rules_path = os.path.join(out_root, "cell_rules_fixed_caf_gj.csv")
    with open(fixed_rules_path, "w") as f:
        f.write("\n".join(fixed_caf_rules) + "\n")

    def run_job(job):
        arm, seed, topo, iscale, caf_i, dom_half, dx, step_s, use_fixed_caf = job
        t0 = time.time()
        jdir = os.path.join(out_root, f"{arm}_s{seed}")
        os.makedirs(jdir, exist_ok=True)
        tree = ET.parse(base_xml)
        root = tree.getroot()
        dom = root.find("domain")
        for k, v in [
            ("x_min", f"-{dom_half}"), ("x_max", f"{dom_half}"),
            ("y_min", f"-{dom_half}"), ("y_max", f"{dom_half}"),
            ("z_min", f"-{dom_half}"), ("z_max", f"{dom_half}"),
            ("dx", str(dx)), ("dy", str(dx)), ("dz", str(dx)),
        ]:
            dom.find(k).text = v
        root.find("overall/max_time").text = "1440"
        root.find("parallel/omp_num_threads").text = "1"
        root.find("options/random_seed").text = str(seed)
        root.find("save/folder").text = jdir
        root.find("save/full_data/enable").text = "false"
        root.find("save/SVG/enable").text = "false"
        if use_fixed_caf:
            rs = root.find("cell_rules/rulesets/ruleset")
            rs.find("folder").text = out_root
            rs.find("filename").text = "cell_rules_fixed_caf_gj.csv"
        if caf_i > 0.0:
            for cd in root.findall("cell_definitions/cell_definition"):
                if cd.attrib.get("name") == "fibroblast":
                    cd.find("custom_data/depolarizing_current_pA").text = str(caf_i)
        up = root.find("user_parameters")
        up.find("spheroid_radius_um").text = "75.0"
        up.find("physivolt_live_step_s").text = str(step_s)
        up.find("physivolt_control_seed").text = str(seed)
        ET.SubElement(up, "physivolt_live_topology", {"type": "string", "units": "none"}).text = topo
        ET.SubElement(up, "physivolt_live_current_scale", {"type": "double", "units": "none"}).text = str(iscale)
        skip = "false" if (seed == 713 and arm in ("full_3d", "edge_matched_3d")) else "true"
        ET.SubElement(up, "skip_final_replay", {"type": "bool", "units": "none"}).text = skip
        cfg = os.path.join(jdir, "settings.xml")
        tree.write(cfg)
        subprocess.run([binary, cfg], cwd=args.repo, capture_output=True, text=True, check=True)
        return arm, seed, time.time() - t0

    jobs = build_jobs(include_controls=not args.main_only)
    t_start = time.time()
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            arm, seed, dt = fut.result()
            done += 1
            print(f"[{done:2d}/{len(jobs)}] {arm:22s} s{seed} done in {dt:5.1f}s (elapsed {time.time()-t_start:5.1f}s)", flush=True)


if __name__ == "__main__":
    main()
