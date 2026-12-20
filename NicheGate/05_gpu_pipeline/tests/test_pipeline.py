from pathlib import Path
import sys, importlib.util

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import torch, pytest
import numpy as np
import pandas as pd
from PIL import Image
from ngio import sha, manifest, write, read
from tiles import AdaptiveEncoder, Slide, TileDataset, amp_context, encoder, extract
from graph import train, Niche, predict
from inference import infer, evaluate
from make_labels import targets, generate

torch.set_num_threads(2)


def script(n):
    f = next(Path(__file__).resolve().parents[1].glob(n + "_*.py"))
    spec = importlib.util.spec_from_file_location("entry" + n, f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def make_cells(seed):
    rng = np.random.default_rng(seed)
    xy = (
        np.stack(np.meshgrid(np.arange(2, 800, 8), np.arange(2, 800, 8)), -1)
        .reshape(-1, 2)
        .astype("f")
    )
    ep = np.zeros(len(xy), bool)
    for i, j in [(205, 185), (580, 590), (570, 165), (210, 600)]:
        ep |= np.linalg.norm(xy - [i, j], axis=1) < rng.integers(85, 115)
    t = rng.random(len(ep)) < 0.07
    f = (~ep) & (rng.random(len(ep)) < 0.28)
    m = (~ep) & ~f & (rng.random(len(ep)) < 0.20)
    return xy, ep, f, m, t, np.zeros_like(ep), {}


def mock_dataset(root, n=6):
    for d in ["cache", "labels", "images", "cells"]:
        (root / d).mkdir(exist_ok=True)
    names = []
    reg = []
    cells = []
    rng = np.random.default_rng(1)
    for i in range(n):
        pat = "pt" + str(i)
        f = "s" + str(i)
        r = dict(
            slide=f,
            patient=pat,
            cohort="synthetic",
            mpp=0.5,
            file=f + ".png",
            site="A",
            site_fold=0,
            clinical_release=0,
        )
        names.append(r)
        reg.append(dict(slide=f, patient=pat, verified=1, a=1, b=0, c=0, d=0, e=1, f=0))
        xy, e, fb, m, t, v, g = make_cells(i)
        a = pd.DataFrame({"X_centroid": xy[:, 0] / 0.5, "Y_centroid": xy[:, 1] / 0.5})
        for col, sel in [
            ("Pan-CK", e),
            ("CD68", m),
            ("CD45", m | t),
            ("SMA", fb),
            ("CD163", m),
            ("CD31", v),
            ("CD3e", t),
            ("CD8a", t),
        ]:
            a[col] = np.where(sel, 220, 1)
        cells.append(dict(r, file=f + ".csv"))
        a.to_csv(root / "cells" / (f + ".csv"), index=False)
        im = Image.fromarray(
            rng.integers(
                [125, 40, 140], [220, 120, 230], size=(32, 32, 3), dtype="uint8"
            )
        ).resize((1600, 1600))
        im.save(root / "images" / r["file"])
    write(root / "cells.tsv", cells)
    write(root / "samples.tsv", names)
    write(root / "reg.tsv", reg)
    generate(root / "cells.tsv", root / "cells", root / "reg.tsv", root / "labels")
    return manifest(root / "samples.tsv")


def test_end_to_end(tmp_path, monkeypatch):
    p = tmp_path
    rows = mock_dataset(p)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "02",
            str(p / "samples.tsv"),
            str(p / "images"),
            str(p / "cache"),
            "--encoder",
            "toy",
            "--device",
            "cpu",
            "--num-workers",
            "0",
        ],
    )
    script("02").main()
    with np.load(p / "cache/s0.npz") as z:
        assert z["features"].dtype == np.float16 and z["features"].shape[:2] == (16, 2)
        assert str(z["amp"]) == "off" and z["batch_limit"] == 128
    train(rows[:5], p / "cache", p / "labels", p / "model", epochs=1)
    fold = read(p / "model/folds.tsv")
    for i in range(5):
        val = {
            a["patient"] for a in fold if a["fold"] == str(i) and a["role"] == "test"
        }
        tr = {
            a["patient"] for a in fold if a["fold"] == str(i) and a["role"] == "train"
        }
        assert len(val) == 1 and not val & tr
    infer(rows[-1:], p / "cache", p / "model", p / "held")
    assert (
        len(read(p / "held/patients.tsv")) == 1
        and (p / "held/s5.png").stat().st_size > 1000
    )
    assert np.isfinite(np.load(p / "held/s5_regions.npz")["uncertainty"]).all()
    with pytest.raises(ValueError, match="out-of-fold"):
        infer(rows[:1], p / "cache", p / "model", p / "bad")
    for control, arch in [
        ("shuffle", "gat"),
        ("mismatch", "gat"),
        ("aligned", "abmil"),
    ]:
        dest = p / (control + arch)
        train(
            rows[:5],
            p / "cache",
            p / "labels",
            dest,
            epochs=1,
            folds=2,
            control=control,
            arch=arch,
        )
        if control == "mismatch":
            assert all(
                r["target_source"] != r["patient"]
                for r in read(dest / "folds.tsv")
                if r["role"] == "train"
            )
    (p / "model/fold_0.pt").write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="digest"):
        infer(rows[-1:], p / "cache", p / "model", p / "bad")


def test_no_cd8_leak():
    x = list(make_cells(12))
    I = np.eye(2, 3)
    a = targets(x, "s", "p", I)
    x[4] = ~x[4]
    b = targets(x, "s", "p", I)
    assert a == b and any(r["structure"] > 0 for r in a)


def test_resume_corruption(tmp_path, monkeypatch):
    dl = script("01")
    src = tmp_path / "raw"
    src.write_bytes(b"abcdef")
    r = dict(file="saved", url="https://example.invalid/data", size=6, sha256=sha(src))
    (tmp_path / "saved.part").write_bytes(b"abc")

    class Response:
        status_code = 206
        headers = {"Content-Range": "bytes 3-5/6"}

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def raise_for_status(self):
            pass

        def iter_content(self, n):
            yield b"def"

    def fake(url, **kw):
        assert kw["headers"]["Range"] == "bytes=3-"
        return Response()

    monkeypatch.setattr(dl.requests, "get", fake)
    dl.download(r, tmp_path)
    assert (tmp_path / "saved").read_bytes() == b"abcdef"
    (tmp_path / "saved").write_bytes(b"abcdeg")
    with pytest.raises(ValueError, match="SHA256"):
        dl.download(r, tmp_path)


def test_halo_exact():
    x = np.random.default_rng(3).normal(size=(83, 2, 9)).astype("f")
    xy = np.arange(166).reshape(83, 2) * 50
    m = Niche(9)
    np.testing.assert_allclose(
        predict(m, x, xy, "cpu", 7), predict(m, x, xy, "cpu"), atol=1e-5
    )


def test_clinical_lock_and_site(tmp_path):
    a = np.arange(80)
    rng = np.random.default_rng(1)
    d = pd.DataFrame(
        dict(
            patient=["p" + str(i) for i in a],
            cohort="TCGA",
            site=np.where(a % 2, "a", "b"),
            site_fold=np.where(a < 40, "0", "1"),
            structure=rng.random(80),
            abundance=rng.random(80),
            uncertainty=0.2,
            interface=0.6,
            mpp=0.5,
            clinical_release=1,
        )
    )
    m = pd.DataFrame(
        dict(
            patient=d.patient,
            time=rng.random(80),
            event=a % 2,
            clinical_release=1,
            protein=rng.random(80),
        )
    )
    m.to_csv(tmp_path / "prot.tsv", sep="\t", index=False)
    m = m.drop(columns="protein")
    m.to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    r = evaluate(d, tmp_path / "meta.tsv", tmp_path)
    assert r[-1]["patients"] == 40 and r[0]["test"] == "site_probe"
    d["clinical_release"] = 0
    assert evaluate(d, tmp_path / "meta.tsv", tmp_path)[-1]["patients"] == 0
    d["cohort"] = "CPTAC"
    d["clinical_release"] = 1
    assert evaluate(d, tmp_path / "prot.tsv", tmp_path)[-1]["patients"] == 80


def test_bad_registration(tmp_path):
    write(tmp_path / "reg.tsv", [dict(slide="s", patient="p", verified=0)])
    write(
        tmp_path / "cells.tsv",
        [dict(slide="s", patient="p", file="s.csv", cohort="synthetic")],
    )
    with pytest.raises(ValueError, match="registration"):
        generate(
            tmp_path / "cells.tsv", tmp_path, tmp_path / "reg.tsv", tmp_path / "labels"
        )


def test_runner_and_locked_controls(tmp_path, monkeypatch):
    import run_pipeline as runner, json

    monkeypatch.setattr(sys, "argv", ["r", "audit"])
    runner.main()
    monkeypatch.setattr(sys, "argv", ["r", "prepare", "--root", str(tmp_path)])
    calls = []
    monkeypatch.setattr(runner, "run", lambda *args: calls.append(args))
    runner.main()
    assert len(calls) == 2 and all("--execute" not in args for args in calls)
    for name in ["aligned", "shuffle", "mismatch"]:
        b = tmp_path / name
        b.mkdir()
        lock = dict(
            mode="joint",
            control=name,
            seed=1,
            epochs=1,
            inputs={"x": "A"},
            train_patients=["p1", "p2"],
            encoder="phikon-v2",
            model={"arch": "gat"},
            metrics=dict(mean_rho=0.4 if name == "aligned" else 0.31, ci=[0.01, 0.6]),
        )
        (b / "lock.json").write_text(json.dumps(lock))
        write(b / "folds.tsv", [dict(patient="p1", slide="s1", role="test", fold=0)])
    assert runner.gate2(tmp_path)["meets_numeric_criteria"]
    lock["inputs"]["x"] = "B"
    (b / "lock.json").write_text(json.dumps(lock))
    with pytest.raises(ValueError, match="identical"):
        runner.gate2(tmp_path)


def test_missoni_reviewed_patients(tmp_path):
    a = np.arange(40)
    rng = np.random.default_rng(11)
    d = pd.DataFrame(
        dict(
            patient=["c" + str(i) for i in a],
            cohort="MISSONI",
            site="unavailable",
            structure=rng.random(40),
            abundance=0.2,
            uncertainty=0.1,
            interface=0.5,
            mpp=0.11,
            clinical_release=1,
        )
    )
    m = pd.DataFrame(
        dict(
            patient=d.patient,
            time=rng.random(40),
            event=a % 2,
            clinical_release=1,
            primary_candidate=a < 32,
        )
    )
    m.to_csv(tmp_path / "test.tsv", sep="\t", index=False)
    r = evaluate(d, tmp_path / "test.tsv", tmp_path)[0]
    assert r["patients"] == 32 and r["events"] == 16 and np.isfinite(r["HR"])


def test_czi_bgr_physical_crop(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from contextlib import nullcontext

    class Reader:
        total_bounding_rectangle = (50, 70, 1000, 1000)
        total_bounding_box = {}

        def read(self, roi, zoom, plane):
            assert roi == (50, 70, 400, 400) and zoom == 1.0
            return np.full((400, 400, 3), [0, 10, 90], dtype="uint8")

    monkeypatch.setitem(
        sys.modules,
        "pylibCZIrw",
        SimpleNamespace(czi=SimpleNamespace(open_czi=lambda p: nullcontext(Reader()))),
    )
    slide = Slide(tmp_path / "fake.czi", 0.5)
    assert slide.read(100, 100, 200, 400).getpixel((1, 1)) == (90, 10, 0)
    slide.close()


def test_oom_retry_keeps_every_image_and_uses_smaller_batches(monkeypatch):
    attempts, cleared = [], []
    monkeypatch.setattr(torch.cuda, "empty_cache", lambda: cleared.append(True))

    def limited(items):
        attempts.append(len(items))
        if len(items) > 3:
            raise torch.cuda.OutOfMemoryError("simulated")
        return torch.tensor(items)[:, None].float()

    enc = AdaptiveEncoder(limited, 128)
    np.testing.assert_array_equal(enc(list(range(131)))[:, 0], np.arange(131))
    assert attempts[:7] == [128, 64, 32, 16, 8, 4, 2]
    assert enc.limit == 2 and len(cleared) == 6
    np.testing.assert_array_equal(enc([9, 7, 4])[:, 0], [9, 7, 4])
    assert attempts[-2:] == [2, 1]


@pytest.mark.parametrize("failure", [torch.cuda.OutOfMemoryError, RuntimeError])
def test_no_hidden_encoder_failure(failure):
    def fail(items):
        raise failure("original error")

    enc = AdaptiveEncoder(fail, 128)
    with pytest.raises(failure, match="original error"):
        enc([0, 1, 2, 3])
    assert enc.limit == (1 if failure == torch.cuda.OutOfMemoryError else 128)


def test_bf16_default_and_no_silent_emulation(monkeypatch):
    calls = []
    monkeypatch.setattr(torch, "autocast", lambda *args, **kw: calls.append((args, kw)))
    monkeypatch.setattr(
        torch.cuda,
        "is_bf16_supported",
        lambda including_emulation: not including_emulation,
    )
    amp_context("cuda", "bf16")
    assert calls[-1] == (("cuda",), {"dtype": torch.bfloat16, "enabled": True})
    amp_context("cpu", "bf16")
    assert not calls[-1][1]["enabled"]
    monkeypatch.setattr(torch.cuda, "is_bf16_supported", lambda **kw: False)
    with pytest.raises(RuntimeError, match="native CUDA BF16"):
        amp_context("cuda", "bf16")


def test_spawn_reader_equivalent_to_serial_and_preserves_pair_order(tmp_path):
    from contextlib import closing
    import pickle

    path = tmp_path / "切片 with spaces.png"
    image = np.full((2000, 1600, 3), [172, 60, 110], dtype=np.uint8)
    image[:400, :400] = 255
    image[-400:, -400:] = [220, 110, 158]
    Image.fromarray(image).save(path)
    with closing(Slide(path, 0.5)) as sl:
        data = pickle.loads(pickle.dumps(TileDataset(sl, 200, 800)))
        assert data.reader is None
        enc = encoder("toy", "cpu")
        xy0, f0 = extract(sl, enc, batch=5, num_workers=0)
        xy, f = extract(sl, enc, batch=3, num_workers=1)
    np.testing.assert_array_equal(xy, xy0)
    np.testing.assert_array_equal(f, f0)
    assert (
        xy.shape == (19, 2) and list(xy[0]) == [300, 100] and list(xy[-1]) == [700, 900]
    )
    assert f.shape == (19, 2, 18) and not np.array_equal(f[:, 0], f[:, 1])


def test_pilot_flags_and_no_external_bypass(tmp_path, monkeypatch):
    import run_pipeline as runner

    rows = manifest(runner.here / "manifests/Orion.tsv")
    write(tmp_path / "raw/Orion/verified.tsv", [dict(rows[0], sha256="f" * 64)])
    calls = []
    monkeypatch.setattr(runner, "run", lambda *args: calls.append(args))
    opts = ["--root", str(tmp_path), "--limit", "1"]
    monkeypatch.setattr(sys, "argv", ["r", "prepare", *opts])
    runner.main()
    assert len(calls) == 2 and all(args[-2:] == ("--limit", 1) for args in calls)
    monkeypatch.setattr(sys, "argv", ["r", "extract", *opts])
    runner.main()
    args = calls[-1]
    for name, value in {
        "--batch": 128,
        "--num-workers": 4,
        "--amp": "bf16",
        "--slide-cache-mb": 256,
        "--device": "cuda",
    }.items():
        assert args[args.index(name) + 1] == value
    assert args[1] == tmp_path / "pilot/Orion.tsv"
    assert not (tmp_path / "reviewed/Orion.tsv").exists()
    monkeypatch.setattr(sys, "argv", ["r", "extract", *opts, "--cohort", "TCGA"])
    with pytest.raises(ValueError, match="Orion only"):
        runner.main()
    monkeypatch.setattr(sys, "argv", ["r", "external", "--cohort", "TCGA"])
    with pytest.raises(ValueError, match="scientific review"):
        runner.main()
    monkeypatch.setattr(sys, "argv", ["r", "fit", *opts])
    with pytest.raises(SystemExit):
        runner.main()


def test_subset_download_preserves_receipts(tmp_path, monkeypatch):
    dl = script("01")
    src = tmp_path / "source.tsv"
    rows = [
        dict(
            file=f"s{i}.tif",
            slide=f"s{i}",
            cohort="synthetic",
            patient=f"p{i}",
            url="https://example.invalid/",
            size=3,
        )
        for i in range(2)
    ]
    write(src, rows)
    for row in rows:
        (tmp_path / row["file"]).write_bytes(b"abc")
    for extra in [[], ["--limit", "1"]]:
        monkeypatch.setattr(
            sys, "argv", ["dl", str(src), str(tmp_path), "--execute", *extra]
        )
        dl.main()
        assert {r["slide"] for r in manifest(tmp_path / "verified.tsv")} == {"s0", "s1"}
