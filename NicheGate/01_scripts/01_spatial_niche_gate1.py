"""NicheGate. Tumour contours are estimated with epithelial labels only. Internal units are µm."""

from keys import *
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "05_gpu_pipeline"))
from spatial_engine import classify, analyze
import gc

out = R / "01_spatial_protein_gate1"
src = D / "spatial_protein"
out.mkdir(exist_ok=True)
P = 199
step = 10.0
rng = np.random.default_rng(20261220)


def inputs(platform):
    if platform == "CODEX":
        x = pd.read_csv(
            one(src / "schurch_codex", "*.csv"),
            usecols=["patients", "File Name", "ClusterName", "X:X", "Y:Y"],
        )
        x = x[x.ClusterName != "dirt"]
        for (p, slide), a in x.groupby(["patients", "File Name"]):
            y = a.ClusterName
            yield (
                str(p),
                slide,
                a[["X:X", "Y:Y"]].values * 0.377,
                y.eq("tumor cells").values,
                y.eq("stroma").values,
                y.str.contains("macrophages").values,
                y.eq("CD8+ T cells").values,
                y.str.contains("vasculature|lymphatics").values,
                {},
            )
    elif platform == "IMC":
        x = pd.read_csv(one(src / "stage3_imc", "*.csv"))
        for (p, slide), a in x[x.batch == "Cancer"].groupby(
            ["alt_identifier", "ImageNumber"]
        ):
            y = a.cell_type
            yield (
                p,
                str(slide),
                a[["AreaShape_Center_X", "AreaShape_Center_Y"]].values,
                y.str.contains("Tumor").values,
                y.eq("Stromal").values,
                y.eq("Macrophages").values,
                y.eq("CD8 T cell").values,
                np.zeros(len(y), bool),
                {},
            )
    else:
        for path in sorted(
            (src / ("transects" if platform == "Strip" else "orion")).glob("*.csv")
        ):
            slide = path.stem.split("-")[-1]
            p = slide.split("_")[0]
            om = json.load(open(D / "bench/orion" / (slide + ".ome.json")))
            data = classify(path, om["PhysicalSizeX"])
            assert (
                data[0][:, 0].max()
                <= float(om["SizeX"]) * float(om["PhysicalSizeX"]) + 1
            )
            yield p, slide, *data


def run(plat, rad=30, band=50):
    tag = plat if (rad, band) == (30, 50) else f"{plat}_{rad}_{band}"
    regs = []
    rows = []
    null = []
    gaps = []
    for args in inputs(plat):
        slide = args[1]
        cache = out / ".cache" / (tag + "_v2" if plat == "Orion" else tag)
        cache.mkdir(exist_ok=True, parents=True)
        snap = cache / (slide + ".npz")
        if "--resume" in sys.argv and snap.exists():
            d = np.load(snap)
            a, b, c, g = (
                json.loads(str(d["reg"])),
                json.loads(str(d["rows"])),
                d["null"],
                json.loads(str(d["gaps"])),
            )
        else:
            a, b, c, g = analyze(
                plat, *args, rad=rad, band=band, edge_guard=plat == "Strip"
            )
            dump = lambda x: json.dumps(x, default=lambda s: s.item())
            np.savez_compressed(snap, reg=dump(a), rows=dump(b), null=c, gaps=dump(g))
        regs.append(a)
        rows.extend(b)
        null.extend(c)
        gaps.extend(g)
        if len(regs) % 20 == 0 or plat == "Orion":
            print(slide, len(b), len(rows), flush=True)
        if plat == "Orion":
            gc.collect()
    save(pd.DataFrame(regs), out / (tag + "_regions.tsv"))
    save(pd.DataFrame(rows), out / (tag + "_nests.tsv"))
    save(
        pd.DataFrame(gaps, columns=["patient", "slide", "nest", "gap_um"]),
        out / (tag + "_gaps.tsv.gz"),
    )
    np.save(out / (tag + "_perm.npy"), np.array(null))
    print(tag, len(regs), len(rows), flush=True)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        if p == "--resume":
            continue
        if ":" in p:
            p, u, w = p.split(":")
            run(p, int(u), int(w))
        else:
            run(p)
