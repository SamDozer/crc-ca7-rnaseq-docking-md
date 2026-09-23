# -*- coding: utf-8 -*-
"""
10_verify_report_numbers.py

Re-derive every headline number the final report will quote, directly from the
result files, and write REPORT_DATA_CHECK.md recording the value AND its source.

Numbers are not copied from earlier drafts or from memory. Where the brief for the
report quotes a value, it is checked here and any disagreement is flagged rather
than silently resolved.

Run:  py -3.11 scripts/10_verify_report_numbers.py
"""
import csv
import glob
import json
import os
import re

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

RNA = os.path.join(REPO_ROOT, "01_RNAseq")
DOCK = os.path.join(REPO_ROOT, "02_Docking")
MDP = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")

rows = []          # (item, value, source, status)


def rec(item, value, source, status="verified"):
    rows.append(dict(item=item, value=str(value), source=source, status=status))
    tag = {"verified": "OK ", "FLAG": "!! ", "note": "-- "}[status]
    print(f"  {tag}{item:<52} {str(value):<26} {source}")


def read_csv(p):
    with open(p, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def zn(r):
    """Zn-N distance, treating a blank as non-coordinating.
    The three decoys carry NO sulfonamide nitrogen, so no distance exists - that is
    a stronger negative than a long distance, and the report must say so."""
    v = fnum(r["minimum_Zn_N_distance"])
    return float("inf") if v is None else v


print("=" * 100)
print("RNA-SEQ")
print("=" * 100)

allres = read_csv(os.path.join(RNA, "results", "DEG", "DESeq2_all_results.csv"))
rec("genes tested (rows in DESeq2_all_results.csv)", f"{len(allres):,}",
    "results/DEG/DESeq2_all_results.csv")

cols = list(allres[0].keys())
padj_c = next(c for c in cols if c.lower() == "padj")
lfc_c = next(c for c in cols if "log2foldchange" in c.lower().replace("_", ""))
sym_c = next((c for c in cols if c.lower() in ("symbol", "gene_symbol", "gene")), cols[0])

padj_ok = [r for r in allres if fnum(r[padj_c]) is not None]
fdr_sig = [r for r in padj_ok if fnum(r[padj_c]) < 0.05]
rec("FDR < 0.05 (no fold-change cut)", f"{len(fdr_sig):,}",
    "recomputed from DESeq2_all_results.csv")

both = [r for r in fdr_sig if abs(fnum(r[lfc_c])) >= 1]
up = [r for r in both if fnum(r[lfc_c]) > 0]
dn = [r for r in both if fnum(r[lfc_c]) < 0]
rec("FDR < 0.05 AND |log2FC| >= 1", f"{len(both):,}", "recomputed")
rec("  up-regulated in tumour", f"{len(up):,}", "recomputed")
rec("  down-regulated in tumour", f"{len(dn):,}", "recomputed")

sig_file = read_csv(os.path.join(RNA, "results", "DEG", "DESeq2_significant_DEGs.csv"))
up_file = read_csv(os.path.join(RNA, "results", "DEG", "DESeq2_upregulated_DEGs.csv"))
dn_file = read_csv(os.path.join(RNA, "results", "DEG", "DESeq2_downregulated_DEGs.csv"))
agree = (len(sig_file) == len(both) and len(up_file) == len(up) and len(dn_file) == len(dn))
rec("saved DEG files agree with recomputation",
    f"{len(sig_file):,} / {len(up_file):,} / {len(dn_file):,}",
    "DESeq2_significant/up/downregulated_DEGs.csv",
    "verified" if agree else "FLAG")

# CA7
ca7 = next((r for r in allres if str(r.get(sym_c, "")).strip().upper() == "CA7"), None)
if ca7:
    rec("CA7 log2FC", f"{fnum(ca7[lfc_c]):.3f}", "DESeq2_all_results.csv")
    rec("CA7 padj", f"{fnum(ca7[padj_c]):.3e}", "DESeq2_all_results.csv")
else:
    rec("CA7 row", "NOT FOUND", "DESeq2_all_results.csv", "FLAG")

top10 = read_csv(os.path.join(RNA, "results", "DEG", "top10_DEGs.csv"))
names = [r.get(sym_c) or list(r.values())[0] for r in top10]
rec("locked top-10 panel", ", ".join(str(n) for n in names[:10]),
    "results/DEG/top10_DEGs.csv")

bio = os.path.join(RNA, "results", "DEG", "top10_biotype_verification.csv")
if os.path.exists(bio):
    b = read_csv(bio)
    pc = sum(1 for r in b if "protein" in " ".join(str(v).lower() for v in r.values()))
    rec("top-10 verified protein-coding", f"{pc}/{len(b)}", "top10_biotype_verification.csv")

print()
print("=" * 100)
print("DOCKING")
print("=" * 100)

scr = read_csv(os.path.join(DOCK, "results", "screen", "final_screen_results.csv"))
rec("compounds screened", len(scr), "results/screen/final_screen_results.csv")

by_class = {}
for r in scr:
    by_class.setdefault(r["class"], []).append(r)
no_n = [r for r in scr if not r["minimum_Zn_N_distance"].strip()]
rec("compounds with NO sulfonamide N (no distance measurable)",
    f"{len(no_n)}: " + ", ".join(r["compound_name"] for r in no_n),
    "final_screen_results.csv", "note")
for k, v in sorted(by_class.items()):
    coord = sum(1 for r in v if zn(r) < 2.5)
    rec(f"  {k}: Zn-N < 2.5 A", f"{coord}/{len(v)}", "final_screen_results.csv")

prim = by_class.get("primary sulfonamide", [])
neg = [r for r in scr if r["class"] != "primary sulfonamide"]
rec("primary sulfonamides coordinating", f"{sum(1 for r in prim if zn(r)<2.5)}/{len(prim)}",
    "final_screen_results.csv")
rec("non-primary compounds coordinating", f"{sum(1 for r in neg if zn(r)<2.5)}/{len(neg)}",
    "final_screen_results.csv")

ranked = sorted(scr, key=lambda r: fnum(r["docking_affinity"]))
top11 = ranked[:11]
n_prim_top11 = sum(1 for r in top11 if r["class"] == "primary sulfonamide")
rec("primary sulfonamides in the 11 best-scoring", f"{n_prim_top11}/11",
    "recomputed from final_screen_results.csv")

mean_p = sum(fnum(r["docking_affinity"]) for r in prim) / len(prim)
mean_n = sum(fnum(r["docking_affinity"]) for r in neg) / len(neg)
rec("mean affinity, primary sulfonamides", f"{mean_p:.2f}", "recomputed")
rec("mean affinity, all others", f"{mean_n:.2f}", "recomputed")

ch = next(r for r in scr if r["compound_name"] == "chlorthalidone")
rec("chlorthalidone ZINC ID", ch["ZINC_ID"], "final_screen_results.csv")
rec("chlorthalidone AD4Zn score", ch["docking_affinity"], "final_screen_results.csv")
rec("chlorthalidone Zn-N", f"{zn(ch):.3f} A", "final_screen_results.csv")
rec("chlorthalidone pose rank", ch["best_pose_rank"], "final_screen_results.csv")
rank_all = [r["compound_name"] for r in ranked].index("chlorthalidone") + 1
rec("chlorthalidone affinity rank of 20", rank_all, "recomputed")

rec_pdb = os.path.join(DOCK, "structures", "CA7_docking_clean.pdb")
natom = sum(1 for l in open(rec_pdb, errors="replace") if l.startswith(("ATOM  ", "HETATM")))
nzn = sum(1 for l in open(rec_pdb, errors="replace")
          if l.startswith(("ATOM  ", "HETATM")) and l.ljust(80)[76:78].strip().upper() == "ZN")
rec("receptor atoms (CA7_docking_clean.pdb)", f"{natom:,} ({natom-nzn:,} protein + {nzn} Zn)",
    "structures/CA7_docking_clean.pdb")

# box, from the actual grid parameter file
gpf = glob.glob(os.path.join(DOCK, "results", "screen", "grid", "*.gpf"))
if gpf:
    txt = open(gpf[0], errors="replace").read()
    npts = re.search(r"npts\s+(\d+)\s+(\d+)\s+(\d+)", txt)
    sp = re.search(r"spacing\s+([\d.]+)", txt)
    ctr = re.search(r"gridcenter\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", txt)
    if npts and sp and ctr:
        n = [int(x) for x in npts.groups()]
        s = float(sp.group(1))
        side = [x * s for x in n]
        rec("grid points x spacing", f"{n[0]}x{n[1]}x{n[2]} @ {s} A", os.path.basename(gpf[0]))
        rec("box side length", f"{side[0]:.2f} A ({side[0]:.0f} A rounded)",
            "computed from the .gpf")
        rec("box centre", ", ".join(ctr.groups()), os.path.basename(gpf[0]))

print()
print("=" * 100)
print("MOLECULAR DYNAMICS")
print("=" * 100)

md_ver = os.path.join(MDP, "charmmgui_system_verification.csv")
if os.path.exists(md_ver):
    v = read_csv(md_ver)
    for want in ("ligand net charge", "salt is NaCl", "Zn - sulfonamide N",
                 "all three zinc histidines", "no ion parked"):
        hit = next((r for r in v if want.lower() in r["check"].lower()), None)
        if hit:
            rec(f"MD build: {hit['check'][:44]}", hit["detail"][:40] or hit["result"],
                "charmmgui_system_verification.csv")

dist = os.path.join(MDP, "results", "md_distances.csv")
if os.path.exists(dist):
    d = read_csv(dist)
    import statistics as st
    znn = [fnum(r["Zn_N"]) for r in d]
    coordn = [fnum(r["Zn_coord_n"]) for r in d]
    rec("MD frames analysed", f"{len(d)} (0-{d[-1]['time_ns']} ns, 100 ps spacing)",
        "results/md_distances.csv")
    rec("MD Zn-N mean +/- sd", f"{st.mean(znn):.3f} +/- {st.pstdev(znn):.3f} A", "md_distances.csv")
    rec("MD Zn-N max", f"{max(znn):.3f} A", "md_distances.csv")
    rec("MD frames 4-coordinate", f"{sum(1 for c in coordn if c==4)}/{len(coordn)}", "md_distances.csv")
    thr = [fnum(r["Thr199_min"]) for r in d]
    rec("MD Thr199 contact mean", f"{st.mean(thr):.3f} +/- {st.pstdev(thr):.3f} A", "md_distances.csv")

rmsd = os.path.join(MDP, "results", "md_rmsd.csv")
if os.path.exists(rmsd):
    r_ = read_csv(rmsd)
    import statistics as st
    bb = [fnum(x["backbone_rmsd"]) for x in r_]
    lg = [fnum(x["ligand_rmsd"]) for x in r_]
    rec("MD backbone RMSD mean / max", f"{st.mean(bb):.2f} / {max(bb):.2f} A", "results/md_rmsd.csv")
    rec("MD ligand RMSD mean / max", f"{st.mean(lg):.2f} / {max(lg):.2f} A", "results/md_rmsd.csv")

sasa = os.path.join(MDP, "results", "md_sasa.csv")
if os.path.exists(sasa):
    s_ = read_csv(sasa)
    import statistics as st
    fb = [fnum(x["ligand_fraction_buried"]) * 100 for x in s_]
    bi = [fnum(x["buried_interface_A2"]) for x in s_]
    rec("MD ligand surface buried", f"{st.mean(fb):.1f} +/- {st.pstdev(fb):.1f} %", "results/md_sasa.csv")
    rec("MD buried interface area", f"{st.mean(bi):.1f} +/- {st.pstdev(bi):.1f} A^2", "results/md_sasa.csv")

rmsf = os.path.join(MDP, "results", "md_rmsf.csv")
if os.path.exists(rmsf):
    f_ = read_csv(rmsf)
    import statistics as st
    vals = [fnum(x["rmsf"]) for x in f_]
    mx = max(f_, key=lambda x: fnum(x["rmsf"]))
    rec("MD Ca RMSF mean / max", f"{st.mean(vals):.2f} / {fnum(mx['rmsf']):.2f} A (res {mx['resid']})",
        "results/md_rmsf.csv")

# CGenFF penalties from the live job
rtf = glob.glob(os.path.join(MDP, "**", "charmm-gui-8707261082", "lig", "lig.rtf"), recursive=True)
if rtf:
    head = open(rtf[0], errors="replace").read()
    m = re.search(r"RESI\s+\S+\s+([-\d.]+).*?param penalty=\s*([\d.]+).*?charge penalty=\s*([\d.]+)",
                  head, re.S | re.I)
    if m:
        rec("MD ligand RESI charge", m.group(1), "charmm-gui-8707261082/lig/lig.rtf")
        rec("CGenFF parameter penalty", m.group(2), "lig.rtf")
        rec("CGenFF charge penalty", m.group(3), "lig.rtf")

print()
print("=" * 100)
print("CROSS-CHECK AGAINST THE VALUES QUOTED IN THE REPORT BRIEF")
print("=" * 100)
brief = {
    "genes tested": ("19,089", f"{len(allres):,}"),
    "FDR < 0.05": ("5,038", f"{len(fdr_sig):,}"),
    "DEGs (FDR + |log2FC|>=1)": ("2,854", f"{len(both):,}"),
    "up-regulated": ("894", f"{len(up):,}"),
    "down-regulated": ("1,960", f"{len(dn):,}"),
    "primary sulfonamides coordinating": ("11/11",
        f"{sum(1 for r in prim if zn(r)<2.5)}/{len(prim)}"),
    "negatives coordinating": ("0/9",
        f"{sum(1 for r in neg if zn(r)<2.5)}/{len(neg)}"),
    "primary in top-11 by score": ("7/11", f"{n_prim_top11}/11"),
    "chlorthalidone Zn-N": ("1.93", f"{zn(ch):.2f}"),
    "chlorthalidone score": ("-30.906", ch["docking_affinity"]),
    "receptor atoms": ("4,219", f"{natom:,}"),
    "box side": ("22 A", f"{side[0]:.2f} A" if gpf else "?"),
}
for k, (claimed, actual) in brief.items():
    same = claimed.replace(",", "") in actual.replace(",", "") or actual.replace(",", "") in claimed.replace(",", "")
    print(f"  {'MATCH ' if same else 'DIFFER'}  {k:<38} brief: {claimed:<12} files: {actual}")
    if not same:
        rec(f"DISCREPANCY - {k}", f"brief says {claimed}, files say {actual}",
            "see report text", "FLAG")

with open(os.path.join(RNA, "REPORT_DATA_CHECK.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["item", "value", "source", "status"])
    w.writeheader(); w.writerows(rows)
print(f"\n  wrote REPORT_DATA_CHECK.csv ({len(rows)} entries)")
