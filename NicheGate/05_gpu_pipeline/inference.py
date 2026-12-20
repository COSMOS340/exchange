from graph import *
import pandas as pd
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from scipy.stats import kruskal
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.duration.hazard_regression import PHReg


def evaluate(d, clinical, dest):
    results = []
    if d.patient.duplicated().any():
        raise ValueError("one row per patient")
    if d.site.nunique() > 1:
        g = d[d.site.map(d.site.value_counts()) >= 3].copy()
        if g.site.nunique() >= 2 and g.structure.nunique() > 1:
            model = make_pipeline(
                StandardScaler(), LogisticRegression(class_weight="balanced")
            )
            cv = StratifiedKFold(3, shuffle=True, random_state=19)
            val = cross_val_score(
                model,
                g[["structure", "abundance", "uncertainty", "interface"]],
                g.site,
                cv=cv,
                scoring="balanced_accuracy",
                n_jobs=1,
            )
            p = kruskal(*[a.structure for _, a in g.groupby("site")]).pvalue
            results.append(
                dict(
                    test="site_probe",
                    patients=len(g),
                    sites=g.site.nunique(),
                    balanced_accuracy=val.mean(),
                    chance=1 / g.site.nunique(),
                    p_site_structure=p,
                )
            )
    if clinical:
        meta = pd.read_csv(clinical, sep="\t", dtype={"patient": str})
        if meta.patient.duplicated().any():
            raise ValueError("duplicate clinical patient")
        if "clinical_release" not in meta:
            raise ValueError("missing release field")
        x = d.merge(
            meta, on="patient", validate="1:1", how="left", suffixes=("", "_meta")
        )
        if x.cohort.nunique() != 1:
            raise ValueError("evaluate cohorts separately")
        ok = x.clinical_release_meta.eq(1) & x.clinical_release.eq(1)
        if x.cohort.iloc[0] == "TCGA":
            ok &= x.site_fold.astype(str).eq("0")
        if x.cohort.iloc[0] == "MISSONI":
            ok &= x.primary_candidate.eq(True)
        x["included"] = ok
        x.to_csv(dest / "clinical_audit.tsv", sep="\t", index=False)
        a = x[ok].copy()
        if len(a) < 3:
            results.append(
                dict(
                    test="clinical",
                    status="insufficient verified patients",
                    patients=len(a),
                )
            )
        elif "protein" in a:
            a = a.dropna(subset=["protein"])
            if len(a) >= 3:
                rho, p = spearmanr(a.structure, a.protein)
                results.append(dict(test="protein", patients=len(a), rho=rho, p=p))
        elif {"time", "event"} <= set(a):
            a = a[(a.time > 0) & a.event.isin([0, 1])]
            for label, b in [("overall", a)] + [
                (f"mpp_{p}", t) for p, t in a.groupby("mpp") if len(a.mpp.unique()) > 1
            ]:
                rr = dict(
                    test="Cox_" + label, patients=len(b), events=int(b.event.sum())
                )
                if b.event.sum() >= 10 and b.structure.std() > 1e-9:
                    q = (b.structure - b.structure.mean()) / b.structure.std()
                    fit = PHReg(
                        b.time.values,
                        q.values[:, None],
                        status=b.event.values,
                        ties="efron",
                    ).fit()
                    rr.update(
                        HR=np.exp(fit.params[0]),
                        lo=np.exp(fit.conf_int()[0, 0]),
                        hi=np.exp(fit.conf_int()[0, 1]),
                        p=fit.pvalues[0],
                    )
                else:
                    rr["status"] = "sparse or constant"
                results.append(rr)
                if label == "overall" and {"age", "sex", "stage"} <= set(b):
                    b = b.dropna(subset=["age", "sex", "stage"])
                    X = pd.get_dummies(
                        b[["structure", "age", "sex"]], drop_first=True, dtype=float
                    )
                    if (
                        len(b) > 2
                        and b.event.sum() >= 5 * X.shape[1]
                        and (X.std() > 0).all()
                    ):
                        fit = PHReg(
                            b.time.values,
                            ((X - X.mean()) / X.std()).values,
                            status=b.event.values,
                            strata=b.stage.values,
                            ties="efron",
                        ).fit()
                        results.append(
                            dict(
                                test="Cox_age_sex_stage_strata",
                                patients=len(b),
                                events=int(b.event.sum()),
                                HR=np.exp(fit.params[0]),
                                lo=np.exp(fit.conf_int()[0, 0]),
                                hi=np.exp(fit.conf_int()[0, 1]),
                                p=fit.pvalues[0],
                            )
                        )
    if not results:
        results = [dict(test="descriptive", patients=len(d))]
    write(dest / "evaluation.tsv", results)
    return results


def infer(rows, cache, model_dir, dest, device="cpu", clinical=None):
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    path = Path(model_dir)
    lock = json.loads((path / "lock.json").read_text())
    if (
        lock["mode"] != "joint"
        or lock["control"] != "aligned"
        or lock["model"]["arch"] != "gat"
    ):
        raise ValueError("use the aligned joint graph lock")
    nets = []
    for w in lock["weights"]:
        f = path / w["file"]
        if sha(f) != w["sha256"]:
            raise ValueError("changed model digest")
        model = Niche(**lock["model"])
        model.load_state_dict(torch.load(f, weights_only=True, map_location="cpu"))
        nets.append(model.eval().to(device))
    scores = []
    for r in rows:
        if r["patient"] in lock["train_patients"]:
            raise ValueError("use out-of-fold training results")
        if lock["encoder"] == "toy" and r["cohort"] != "synthetic":
            raise ValueError("synthetic weights")
        x, xy, y, enc = load(r, cache, encoder=lock["encoder"])
        preds = np.stack([predict(model, x, xy, device) for model in nets])
        p = preds.mean(0)
        sd = np.sqrt(p[:, 2] + preds[:, :, 0].var(0))
        w = p[:, 4]
        name = r["slide"]
        np.savez_compressed(
            dest / (name + "_regions.npz"),
            xy_um=xy,
            structure=p[:, 0],
            abundance=p[:, 1],
            uncertainty=sd,
            interface=w,
        )
        fig, ax = plt.subplots(figsize=(5, 4))
        plot = ax.scatter(
            *xy.T,
            c=p[:, 0],
            alpha=np.maximum(0.15, w),
            s=12,
            marker="s",
            cmap="magma",
            vmin=0,
            vmax=1,
        )
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.set(xlabel="X (µm)", ylabel="Y (µm)", title=name)
        fig.colorbar(plot, ax=ax, label="Predicted coverage")
        fig.tight_layout()
        fig.savefig(dest / (name + ".png"), dpi=200)
        plt.close(fig)
        with np.load(Path(cache) / (name + ".npz")) as f:
            mpp = float(f["mpp"])
        scores.append(
            dict(
                patient=r["patient"],
                slide=name,
                cohort=r["cohort"],
                site=r.get("site", ""),
                site_fold=r.get("site_fold", ""),
                tissue=r.get("tissue", ""),
                clinical_release=int(r.get("clinical_release") or 0),
                mpp=round(mpp, 3),
                structure=np.average(p[:, 0], weights=w),
                abundance=p[:, 1].mean(),
                interface=w.mean(),
                uncertainty=np.average(sd, weights=w),
                tiles=len(w),
            )
        )
    write(dest / "slides.tsv", scores)
    a = pd.DataFrame(scores)
    if a.groupby("patient").site.nunique().max() > 1:
        raise ValueError("inconsistent sites")
    # Clinical aggregation is restricted to the reviewed subset if available, avoiding metastasis admixture.
    a = a[a.clinical_release.eq(a.groupby("patient").clinical_release.transform("max"))]
    if (
        a.cohort.iloc[0] == "MISSONI"
        and ((a.clinical_release == 1) & (a.tissue != "primary")).any()
    ):
        raise ValueError("MISSONI requires reviewed primary tissue")
    d = a.groupby("patient", as_index=False).agg(
        {
            "cohort": "first",
            "site": "first",
            "site_fold": "first",
            "clinical_release": "min",
            "mpp": "median",
            "structure": "mean",
            "abundance": "mean",
            "interface": "mean",
            "uncertainty": "mean",
            "tiles": "sum",
        }
    )
    d.to_csv(dest / "patients.tsv", sep="\t", index=False)
    (dest / "inference.json").write_text(
        json.dumps(
            dict(
                lock_sha256=sha(path / "lock.json"), encoder=lock["encoder"], n=len(d)
            ),
            indent=2,
        )
    )
    return evaluate(d, clinical, dest)
