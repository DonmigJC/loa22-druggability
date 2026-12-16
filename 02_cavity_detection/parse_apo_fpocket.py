#!/usr/bin/env python3
"""Parse fpocket outputs across static Loa22 models and 3x100 ns apo frames."""
import csv
import glob
import math
import os
import re
import statistics

ENS = "/home/donmigcage/Research/06_MD_apo_v2/fpocket_ensemble"
OUT_DIR = "/mnt/c/Users/donmi/Desktop/Loa22_Research/06_cavity_analysis/apo_ensemble_fpocket"
FUNC_RES = {121, 142}
OMPA_RANGE = range(78, 187)


def parse_info(info_path):
    """Parse fpocket *_info.txt into {pocket_id: metrics_dict}."""
    pockets = {}
    cur = None
    with open(info_path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            m = re.match(r"^Pocket\s+(\d+)\s*:", line)
            if m:
                cur = int(m.group(1))
                pockets[cur] = {}
                continue
            if cur is not None and ":" in line:
                k, v = line.split(":", 1)
                k = k.strip()
                try:
                    pockets[cur][k] = float(v.strip())
                except ValueError:
                    pass
    return pockets


def parse_pdb_atoms(pdb_path):
    """Return list of (resseq, atom_name, element, x, y, z) for ATOM lines."""
    atoms = []
    with open(pdb_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            resseq = int(line[22:26].strip())
            aname = line[12:16].strip()
            elem = line[76:78].strip() or aname[0]
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            atoms.append((resseq, aname, elem, x, y, z))
    return atoms


def parse_pqr_vertices(pqr_path):
    """Return list of (x, y, z) Voronoi vertices from pocketN_vert.pqr."""
    verts = []
    with open(pqr_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                verts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return verts


def min_dist_sq(pts_a, pts_b):
    best = float("inf")
    for ax, ay, az in pts_a:
        for bx, by, bz in pts_b:
            d2 = (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2
            if d2 < best:
                best = d2
    return math.sqrt(best) if best < float("inf") else float("inf")


def analyze_frame(pdb_path, out_dir):
    """Inspect all detected pockets for one structure and classify P4 and OmpA-best."""
    stem = os.path.splitext(os.path.basename(pdb_path))[0]
    info_path = os.path.join(out_dir, f"{stem}_info.txt")
    pockets = parse_info(info_path)

    prot_atoms = parse_pdb_atoms(pdb_path)
    func_heavy = [
        (x, y, z)
        for resseq, _, elem, x, y, z in prot_atoms
        if resseq in FUNC_RES and not elem.startswith("H")
    ]
    res121_heavy = [
        (x, y, z)
        for resseq, _, elem, x, y, z in prot_atoms
        if resseq == 121 and not elem.startswith("H")
    ]
    res142_heavy = [
        (x, y, z)
        for resseq, _, elem, x, y, z in prot_atoms
        if resseq == 142 and not elem.startswith("H")
    ]

    func_matches = []
    ompa_pockets = []

    for pid, meta in sorted(pockets.items()):
        atm_pdb = os.path.join(out_dir, "pockets", f"pocket{pid}_atm.pdb")
        vert_pqr = os.path.join(out_dir, "pockets", f"pocket{pid}_vert.pqr")
        patoms = parse_pdb_atoms(atm_pdb) if os.path.isfile(atm_pdb) else []
        res_set = {r for r, _, _, _, _, _ in patoms}
        verts = parse_pqr_vertices(vert_pqr) if os.path.isfile(vert_pqr) else []

        d_121 = min_dist_sq(verts, res121_heavy) if verts and res121_heavy else float("inf")
        d_142 = min_dist_sq(verts, res142_heavy) if verts and res142_heavy else float("inf")
        d_func = min(d_121, d_142)

        in_ompa = any(r in OMPA_RANGE for r in res_set)
        if in_ompa:
            ompa_pockets.append((meta.get("Druggability Score", 0.0), pid, meta, res_set))

        contacts_func = bool(res_set & FUNC_RES) or (d_func <= 4.5)
        if contacts_func:
            func_matches.append((
                meta.get("Druggability Score", 0.0),
                meta.get("Volume", 0.0),
                pid,
                meta,
                sorted(res_set & FUNC_RES),
                d_121,
                d_142,
            ))

    # Pick functional-site pocket with highest druggability (tie-break: volume)
    if func_matches:
        func_matches.sort(key=lambda x: (x[0], x[1]), reverse=True)
        dscore, vol, pid, meta, cres, d121, d142 = func_matches[0]
        func_row = {
            "func_detected": 1,
            "func_pocket_id": pid,
            "func_drug_score": dscore,
            "func_score": meta.get("Score", 0.0),
            "func_volume": vol,
            "func_total_sasa": meta.get("Total SASA", 0.0),
            "func_polar_sasa": meta.get("Polar SASA", 0.0),
            "func_apolar_sasa": meta.get("Apolar SASA", 0.0),
            "func_alpha_spheres": meta.get("Number of Alpha Spheres", 0.0),
            "func_hydrophobicity": meta.get("Hydrophobicity score", 0.0),
            "func_contact_res": "+".join(str(r) for r in cres) if cres else "dist<=4.5A",
            "dist_asp121_A": round(d121, 2),
            "dist_arg142_A": round(d142, 2),
        }
    else:
        func_row = {
            "func_detected": 0,
            "func_pocket_id": "",
            "func_drug_score": 0.0,
            "func_score": 0.0,
            "func_volume": 0.0,
            "func_total_sasa": 0.0,
            "func_polar_sasa": 0.0,
            "func_apolar_sasa": 0.0,
            "func_alpha_spheres": 0.0,
            "func_hydrophobicity": 0.0,
            "func_contact_res": "none",
            "dist_asp121_A": "",
            "dist_arg142_A": "",
        }

    if ompa_pockets:
        ompa_pockets.sort(key=lambda x: (x[0], x[2].get("Volume", 0.0)), reverse=True)
        odscore, opid, ometa, _ = ompa_pockets[0]
        func_row.update({
            "ompa_best_pid": opid,
            "ompa_best_drug_score": odscore,
            "ompa_best_volume": ometa.get("Volume", 0.0),
            "ompa_best_sasa": ometa.get("Total SASA", 0.0),
        })
    else:
        func_row.update({
            "ompa_best_pid": "",
            "ompa_best_drug_score": 0.0,
            "ompa_best_volume": 0.0,
            "ompa_best_sasa": 0.0,
        })

    func_row["n_total_pockets"] = len(pockets)
    return func_row


def stats_summary(vals):
    if not vals:
        return "n=0"
    if len(vals) == 1:
        return f"{vals[0]:.3f}"
    q = statistics.quantiles(vals, n=4)
    return (
        f"mean={statistics.mean(vals):.3f} +/- {statistics.stdev(vals):.3f}, "
        f"median={statistics.median(vals):.3f} [IQR {q[0]:.3f}-{q[2]:.3f}], "
        f"max={max(vals):.3f}"
    )


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    rows = []

    for label, pdb_name, out_name in [
        ("static_loa22_clean", "loa22_clean.pdb", "loa22_clean_out"),
        ("static_AF_v6", "AF_v6.pdb", "AF_v6_out"),
    ]:
        pdb_p = os.path.join(ENS, "static", pdb_name)
        out_p = os.path.join(ENS, "static", out_name)
        if os.path.isfile(pdb_p) and os.path.isdir(out_p):
            res = analyze_frame(pdb_p, out_p)
            res["system"] = label
            res["frame_ns"] = 0
            rows.append(res)

    rep_rows = {r: [] for r in ("rep1", "rep2", "rep3")}
    for rep in ("rep1", "rep2", "rep3"):
        rdir = os.path.join(ENS, rep)
        pdbs = sorted(
            glob.glob(os.path.join(rdir, "frame_*.pdb")),
            key=lambda p: int(re.search(r"frame_(\d+)\.pdb", p).group(1)),
        )
        for idx, pdb_p in enumerate(pdbs):
            stem = os.path.splitext(os.path.basename(pdb_p))[0]
            out_p = os.path.join(rdir, f"{stem}_out")
            res = analyze_frame(pdb_p, out_p)
            res["system"] = rep
            res["frame_ns"] = idx
            rows.append(res)
            rep_rows[rep].append(res)

    csv_path = os.path.join(OUT_DIR, "apo_ensemble_fpocket_frames.csv")
    fields = [
        "system", "frame_ns", "n_total_pockets",
        "func_detected", "func_pocket_id", "func_drug_score", "func_score",
        "func_volume", "func_total_sasa", "func_polar_sasa", "func_apolar_sasa",
        "func_alpha_spheres", "func_hydrophobicity", "func_contact_res",
        "dist_asp121_A", "dist_arg142_A",
        "ompa_best_pid", "ompa_best_drug_score", "ompa_best_volume", "ompa_best_sasa",
    ]
    with open(csv_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    all_ens = [r for rep in ("rep1", "rep2", "rep3") for r in rep_rows[rep]]
    lines = [
        "=== LOA22 APO-ENSEMBLE POCKET ANALYSIS (fpocket 4.2.4) ===",
        f"Total apo ensemble frames: {len(all_ens)} (3 replicates x 101 frames, 0-100 ns, 1 ns spacing)",
        "",
        "--- Static Reference Structures ---",
    ]
    for r in rows:
        if r["system"].startswith("static_"):
            lines.append(
                f"  {r['system']}: func_detected={r['func_detected']}, "
                f"func_drug={r['func_drug_score']:.3f}, func_vol={r['func_volume']:.1f} A3, "
                f"contact={r['func_contact_res']} | OmpA_best: pid={r['ompa_best_pid']}, "
                f"drug={r['ompa_best_drug_score']:.3f}, vol={r['ompa_best_volume']:.1f} A3"
            )

    lines.append("")
    lines.append("--- Per-Replicate & Pooled Functional Site (Asp121 / Arg142) ---")
    for name, subset in [("rep1", rep_rows["rep1"]), ("rep2", rep_rows["rep2"]), ("rep3", rep_rows["rep3"]), ("POOLED_ALL", all_ens)]:
        det = sum(r["func_detected"] for r in subset)
        n = len(subset)
        druggable_050 = sum(1 for r in subset if r["func_drug_score"] >= 0.50)
        druggable_020 = sum(1 for r in subset if r["func_drug_score"] >= 0.20)
        dscores_all = [r["func_drug_score"] for r in subset]
        dscores_det = [r["func_drug_score"] for r in subset if r["func_detected"]]
        vols_all = [r["func_volume"] for r in subset]
        vols_det = [r["func_volume"] for r in subset if r["func_detected"]]
        ompa_ds = [r["ompa_best_drug_score"] for r in subset]
        ompa_vols = [r["ompa_best_volume"] for r in subset]
        lines.extend([
            f"[{name}] N={n} frames:",
            f"  Functional-site pocket detected (Asp121/Arg142): {det}/{n} ({100*det/n:.1f}%)",
            f"  Frames with functional-site Drug Score >= 0.50 (druggable): {druggable_050}/{n} ({100*druggable_050/n:.1f}%)",
            f"  Frames with functional-site Drug Score >= 0.20: {druggable_020}/{n} ({100*druggable_020/n:.1f}%)",
            f"  Func Drug Score (all frames, undetected=0): {stats_summary(dscores_all)}",
            f"  Func Drug Score (detected frames only)    : {stats_summary(dscores_det)}",
            f"  Func Volume A3  (all frames, undetected=0): {stats_summary(vols_all)}",
            f"  Func Volume A3  (detected frames only)    : {stats_summary(vols_det)}",
            f"  OmpA-domain best pocket Drug Score        : {stats_summary(ompa_ds)}",
            f"  OmpA-domain best pocket Volume A3         : {stats_summary(ompa_vols)}",
        ])

    summary_txt = "\n".join(lines) + "\n"
    sum_path = os.path.join(OUT_DIR, "apo_ensemble_fpocket_summary.txt")
    with open(sum_path, "w", encoding="utf-8") as fh:
        fh.write(summary_txt)
    print(summary_txt)
    print("Wrote:", csv_path)
    print("Wrote:", sum_path)


if __name__ == "__main__":
    main()
