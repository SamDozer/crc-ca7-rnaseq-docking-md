# qa.py — check the rendered PDF: sections present, honesty statements intact,
# and no forbidden claim slipped in.
import pymupdf
import os

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

PDF = os.path.join(REPO_ROOT, "04_Report", "FINAL_CRC_CA7_PROJECT_REPORT.pdf")
d = pymupdf.open(PDF)
txt = "".join(p.get_text() for p in d)

print(f"pages: {d.page_count}\n")

print("SECTION 6")
for i, p in enumerate(d, 1):
    if "Critical appraisal" in p.get_text():
        print(f"  found on page {i}")
        break
else:
    print("  NOT FOUND")

print("\nMUST BE PRESENT")
must = [
    "partial validation", "not evidence of binding", "known carbonic anhydrase inhibitor",
    "down-regulated in tumour", "non-bonded", "21.75", "no sulfonamide nitrogen",
    "sulfoximine", "156.5", "19,089", "5,038", "2,854", "894", "1,960",
    "4,219", "19.409", "0.785", "4.12", "1.93", "30.906", "ZINC000000057255",
    "2.214", "87.9", "41,271", "GSE50760", "8Q3U",
]
bad = [m for m in must if m not in txt]
for m in must:
    print(f"  {'OK     ' if m in txt else 'MISSING'}  {m}")

print("\nMUST NOT APPEAR (forbidden claims)")
forbidden = [
    "proves binding", "proves that chlorthalidone binds", "demonstrates binding",
    "novel inhibitor", "treats colorectal cancer", "therapeutic target for colorectal",
    "binding affinity of", "fully validated", "groundbreaking",
]
hits = []
for f in forbidden:
    present = f.lower() in txt.lower()
    if present:
        hits.append(f)
    print(f"  {'!! FOUND' if present else 'clear  '}  {f}")

print("\nSUMMARY")
print(f"  missing required values : {len(bad)}  {bad if bad else ''}")
print(f"  forbidden claims found  : {len(hits)}  {hits if hits else ''}")
print("  RESULT:", "PASS" if not bad and not hits else "REVIEW NEEDED")
