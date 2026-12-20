import openpyxl, collections, re, json
from pathlib import Path
from collections import Counter

s = Path("02_data/sources")
for sheet in openpyxl.load_workbook(
    s / "clinical.xlsx", read_only=True, data_only=True
):
    rows = [r for r in sheet.values if r[0] or any(r)]
    if sheet.title.startswith("Cover"):
        print(rows)
        continue
    print(sheet.title, len(rows) - 1, len(set(r[0] for r in rows[1:])))
    for i, col in enumerate(zip(*rows)):
        if (
            i < 3
            or re.search(
                "survival|death|dead|event|progress|pfs|^os|line.*regimen|pre.treat|status|censor|^arm|^Regimen|^MSI|^ICI|PD\b",
                str(col[0]),
                re.I,
            )
            or sheet.title == "MISSONI"
            or (sheet.title == "VALENTINO" and 38 <= i <= 48)
        ):
            print(i, col[0], Counter(col[1:]).most_common(5))
    e = [
        Path(f["path"]).stem
        for f in json.load(open(s / "ebi_files.json"))
        if f["path"].startswith(sheet.title)
    ]
    patients = set(str(r[0]).strip() for r in rows[1:])
    fn = set(i.rsplit("_", 1)[0] if sheet.title != "VALENTINO" else i for i in e)
    print(len(e), len(fn), "clinical only", patients - fn, "ebi only", fn - patients)
    if sheet.title != "VALENTINO":
        print(Counter(i.rsplit("_", 1)[-1] for i in e))
print("CODEx")
import csv

with open(next(Path("02_data/spatial_protein/schurch_codex").glob("*csv"))) as f:
    rows = csv.DictReader(f)
    a = Counter()
    u = Counter()
    rset = set()
    ms = 0
    for r in rows:
        a[r["ClusterName"]] += 1
        u[r["patients"]] += 1
        rset.add(r["File Name"])
        ms = max(ms, int(float(r["X:X"])))
    print(a, u, len(rset), ms)
for sheet in openpyxl.load_workbook(s / "codex.xlsx", read_only=True, data_only=True):
    print(list(sheet.values)[-4:][0][:5])
    print(Counter(row[26] for row in sheet.values))
