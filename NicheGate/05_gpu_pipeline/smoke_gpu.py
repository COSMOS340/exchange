"""Offline acceptance on Windows. Synthetic files and randomly initialized weights only."""

import argparse
import json
import platform
from contextlib import closing
from importlib.metadata import version
from multiprocessing import freeze_support
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from tiles import Slide, DEFAULT_WORKERS, amp_context, extract, encoder


def check_readers(folder, workers):
    import tifffile
    from pylibCZIrw import czi

    rgb = (155, 63, 111)
    image = np.full((800, 1600, 3), rgb, dtype=np.uint8)
    image[:, 800:] = [190, 75, 160]
    tiled = folder / "tiled.tif"
    strips = folder / "strips.tif"
    zeiss = folder / "slide.czi"
    for dest, tile in [(tiled, (128, 128)), (strips, None)]:
        tifffile.imwrite(
            dest, image, photometric="rgb", tile=tile, compression="deflate"
        )
    with czi.create_czi(str(zeiss)) as handle:
        handle.write(data=image[:, :, ::-1].copy())
    for path, kind in [(tiled, "openslide"), (strips, "tiff"), (zeiss, "czi")]:
        with closing(Slide(path, 0.5)) as sl:
            if sl.kind != kind or sl.read(100, 100, 200, 400).getpixel((25, 25)) != rgb:
                raise RuntimeError(f"{kind} failed RGB or backend check")
    with closing(Slide(tiled, 0.5)) as sl:
        points, features = extract(sl, encoder("toy", "cpu"), num_workers=workers)
    if points.shape != (8, 2) or features.shape != (8, 2, 18):
        raise RuntimeError("unexpected tile count or dimension")
    return tiled


def check_gpu(tiled, workers, report):
    import torch
    import torchvision
    import timm
    from transformers import AutoImageProcessor, AutoModel
    from graph import Niche, graph, objective

    report.update(torch=torch.__version__, cuda=torch.version.cuda)
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA unavailable")
    name = torch.cuda.get_device_name(0)
    cap = torch.cuda.get_device_capability(0)
    report.update(
        gpu=name,
        capability=list(cap),
        arch=torch.cuda.get_arch_list(),
        memory_GiB=round(torch.cuda.get_device_properties(0).total_memory / 2**30, 2),
        native_bf16=torch.cuda.is_bf16_supported(including_emulation=False),
    )
    if (
        platform.system() != "Windows"
        or "5070 Ti" not in name
        or cap != (12, 0)
        or "sm_120" not in report["arch"]
        or not report["native_bf16"]
        or torch.version.cuda != "12.8"
        or torch.__version__ != "2.8.0+cu128"
        or torchvision.__version__ != "0.23.0+cu128"
    ):
        raise RuntimeError(
            "expected Windows, RTX 5070 Ti, sm_120 and locked cu128 wheels"
        )
    torch.manual_seed(42)
    net = torchvision.models.resnet50(weights=None)
    net.fc = torch.nn.Identity()
    net = net.eval().requires_grad_(False).cuda()
    tf = torchvision.models.ResNet50_Weights.DEFAULT.transforms()

    def forward(images):
        with torch.inference_mode(), amp_context("cuda", "bf16"):
            v = net(torch.stack([tf(i) for i in images]).cuda())
            if v.dtype != torch.bfloat16:
                raise RuntimeError("BF16 forward did not execute")
            return v.cpu()

    with closing(Slide(tiled, 0.5)) as sl:
        points, feats = extract(sl, forward, num_workers=workers)
    if feats.shape != (8, 2, 2048):
        raise RuntimeError("unexpected ResNet50 output shape")
    model = Niche(2048).cuda()
    opt = torch.optim.AdamW(model.parameters(), lr=3e-4)
    nb, valid = graph(points)
    pred = model(torch.from_numpy(feats).float().cuda(), nb.cuda(), valid.cuda())
    target = torch.tensor([[0.3, 0.4, 1.0]], device="cuda").repeat(len(points), 1)
    loss = objective(pred, target, "joint", False)
    loss.backward()
    torch.nn.utils.clip_grad_norm_(model.parameters(), 2, error_if_nonfinite=True)
    opt.step()
    torch.cuda.synchronize()
    if not torch.isfinite(loss):
        raise RuntimeError("nonfinite graph loss")
    report.update(
        shape=list(feats.shape),
        graph_loss=loss.item(),
        gpu_status="PASS",
        peak_allocated_bytes=torch.cuda.max_memory_allocated(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--num-workers", type=int, default=DEFAULT_WORKERS)
    parser.add_argument("--io-only", action="store_true")
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    root = Path("work")
    dest = a.output or root / ("smoke_io.json" if a.io_only else "smoke_gpu.json")
    dest.parent.mkdir(exist_ok=True, parents=True)
    report = dict(
        platform=platform.platform(),
        python=platform.python_version(),
        workers=a.num_workers,
        synthetic=True,
        pretrained=False,
        io_status="PENDING",
        gpu_status="NOT_RUN" if a.io_only else "PENDING",
    )
    try:
        report["packages"] = {
            key: version(key)
            for key in (
                "torch",
                "torchvision",
                "openslide-python",
                "openslide-bin",
                "pylibCZIrw",
                "tifffile",
                "zarr",
                "imagecodecs",
            )
        }
        with TemporaryDirectory(dir=dest.parent) as tmp:
            tiled = check_readers(Path(tmp), a.num_workers)
            report["io_status"] = "PASS"
            if not a.io_only:
                check_gpu(tiled, a.num_workers, report)
    except Exception as exc:
        report["error"] = str(exc)
        if report["io_status"] == "PENDING":
            report["io_status"] = "FAIL"
        if report["gpu_status"] == "PENDING":
            report["gpu_status"] = "FAIL"
        raise
    finally:
        text = json.dumps(report, indent=2)
        dest.write_text(text + "\n", encoding="utf8")
        print(text)


if __name__ == "__main__":
    freeze_support()
    main()
