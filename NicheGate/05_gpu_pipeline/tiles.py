"""Read only requested image regions. Coordinates are level-0 physical micrometres."""

import numpy as np, math
import sys
from PIL import Image
from ngio import *

DEFAULT_BATCH = 128
DEFAULT_WORKERS = 4
DEFAULT_CACHE_MB = 256


class Slide:
    def __init__(self, path, mpp=None, cache_mb=DEFAULT_CACHE_MB):
        self.path = path = Path(path)
        self.cache_mb = cache_mb
        self.cache_bytes = cache_mb * 1024**2
        self.f = None
        self.cm = None
        self.mpp = float(mpp) if mpp else None
        if path.suffix.lower() in (".png", ".jpg", ".jpeg"):
            self.kind = "raster"
            with Image.open(path) as im:
                self.f = im.convert("RGB")
            self.w, self.h = self.f.size
        elif path.suffix.lower() == ".czi":
            from pylibCZIrw import czi

            self.kind = "czi"
            self.cm = czi.open_czi(str(path))
            self.f = self.cm.__enter__()
            box = self.f.total_bounding_rectangle
            self.x0, self.y0, self.w, self.h = box
            if self.f.total_bounding_box.get("S", (0, 1))[1] > 1:
                raise ValueError("multi-scene CZI requires scene review")
        else:
            try:
                import openslide

                self.f = openslide.OpenSlide(str(path))
                self.kind = "openslide"
                self.w, self.h = self.f.dimensions
                if self.cache_bytes:
                    try:
                        self.f.set_cache(openslide.OpenSlideCache(self.cache_bytes))
                    except openslide.OpenSlideVersionError:
                        pass  # OpenSlide <4 retains its own default cache.
                props = self.f.properties
                m = props.get("openslide.mpp-x")
                if m:
                    if self.mpp and abs(float(m) / self.mpp - 1) > 0.08:
                        raise ValueError("MPP mismatch, review registration")
                    if (
                        abs(float(props.get("openslide.mpp-y", m)) / float(m) - 1)
                        > 0.02
                    ):
                        raise ValueError("anisotropic slide")
                    self.mpp = float(m)
            except (ImportError, OSError, RuntimeError):
                self._tiff(path)
            except Exception as ex:
                if ex.__class__.__name__ == "OpenSlideUnsupportedFormatError":
                    self._tiff(path)
                else:
                    raise
        if not self.mpp or not 0.02 <= self.mpp <= 5:
            raise ValueError("missing or invalid microns per pixel")

    def _tiff(self, path):
        import tifffile, zarr

        self.kind = "tiff"
        self.f = tifffile.TiffFile(path)
        self.store = self.f.series[0].aszarr(level=0)
        store = (
            zarr.LRUStoreCache(self.store, max_size=self.cache_bytes)
            if self.cache_bytes
            else self.store
        )
        self.arr = zarr.open(store, mode="r")
        self.order = self.f.series[0].axes
        if self.order not in ("YXS", "SYX", "CYX", "YXC"):
            raise ValueError("require 3-channel RGB TIFF")
        self.h = self.arr.shape[self.order.index("Y")]
        self.w = self.arr.shape[self.order.index("X")]

    def read(self, x, y, side, px):
        n = round(side / self.mpp)
        left = round(x / self.mpp - n / 2)
        top = round(y / self.mpp - n / 2)
        l = max(0, left)
        t = max(0, top)
        r = min(left + n, self.w)
        b = min(top + n, self.h)
        if r <= l or b <= t:
            raise ValueError("empty region")
        if self.kind == "openslide":
            lv = self.f.get_best_level_for_downsample(max(1, n / px))
            ds = self.f.level_downsamples[lv]
            im = self.f.read_region(
                (l, t), lv, (math.ceil((r - l) / ds), math.ceil((b - t) / ds))
            ).convert("RGB")
        elif self.kind == "tiff":
            arr = (
                self.arr[t:b, l:r, :3]
                if self.order.startswith("Y")
                else self.arr[:3, t:b, l:r].transpose(1, 2, 0)
            )
            if arr.dtype != np.uint8 or arr.shape[-1] != 3:
                raise ValueError("review TIFF RGB encoding")
            im = Image.fromarray(arr)
        elif self.kind == "czi":
            arr = self.f.read(
                roi=(self.x0 + l, self.y0 + t, r - l, b - t),
                zoom=min(1.0, px / n),
                plane={"C": 0, "T": 0, "Z": 0},
            )
            if arr.ndim != 3 or arr.shape[-1] != 3 or arr.dtype != np.uint8:
                raise ValueError("CZI must be BGR24")
            im = Image.fromarray(arr[:, :, ::-1])
        else:
            im = self.f.crop((l, t, r, b))
        result = Image.new("RGB", (px, px), "white")
        result.paste(
            im.resize(
                (max(1, round((r - l) * px / n)), max(1, round((b - t) * px / n))),
                Image.Resampling.BILINEAR,
            ),
            (round((l - left) * px / n), round((t - top) * px / n)),
        )
        return result

    def close(self):
        if hasattr(self, "store"):
            self.store.close()
        if self.cm:
            self.cm.__exit__(None, None, None)
        elif self.f is not None:
            self.f.close()


def amp_context(dev, amp):
    import torch

    if amp not in ("bf16", "fp16", "off"):
        raise ValueError("invalid AMP mode")
    cuda = torch.device(dev).type == "cuda"
    if (
        cuda
        and amp == "bf16"
        and not torch.cuda.is_bf16_supported(including_emulation=False)
    ):
        raise RuntimeError(
            "native CUDA BF16 unavailable; check driver, GPU and cu128 wheel"
        )
    return torch.autocast(
        "cuda",
        dtype=torch.bfloat16 if amp == "bf16" else torch.float16,
        enabled=cuda and amp != "off",
    )


def encoder(name, dev, amp="bf16"):
    import torch

    if name == "toy":

        def synthetic(imgs):
            v = np.stack([np.array(x.resize((16, 16)), np.float32) for x in imgs]) / 255
            return torch.from_numpy(
                np.c_[v.mean((1, 2)), v.std((1, 2)), v[:, ::8, ::8].reshape(len(v), -1)]
            )

        return synthetic
    if name == "phikon-v2":
        from transformers import AutoImageProcessor, AutoModel

        model = AutoModel.from_pretrained("owkin/phikon-v2")
        proc = AutoImageProcessor.from_pretrained("owkin/phikon-v2")
        prep = lambda imgs: proc(images=imgs, return_tensors="pt")["pixel_values"]
    elif name == "resnet50":
        from torchvision.models import resnet50, ResNet50_Weights

        w = ResNet50_Weights.DEFAULT
        model = resnet50(weights=w)
        model.fc = torch.nn.Identity()
        tf = w.transforms()
        prep = lambda imgs: torch.stack([tf(im) for im in imgs])
    else:
        import timm
        from timm.layers import SwiGLUPacked
        from timm.data import resolve_data_config, create_transform

        opts = dict(mlp_layer=SwiGLUPacked, act_layer=torch.nn.SiLU)
        if name == "uni2-h":
            opts.update(
                img_size=224,
                patch_size=14,
                depth=24,
                num_heads=24,
                embed_dim=1536,
                mlp_ratio=2.66667 * 2,
                init_values=1e-5,
                num_classes=0,
                no_embed_class=True,
                reg_tokens=8,
                dynamic_img_size=True,
            )
        model = timm.create_model(
            "hf-hub:"
            + {"uni2-h": "MahmoodLab/UNI2-h", "virchow2": "paige-ai/Virchow2"}[name],
            pretrained=True,
            **opts,
        )
        tf = create_transform(
            **resolve_data_config(model.pretrained_cfg, model=model), is_training=False
        )
        prep = lambda imgs: torch.stack([tf(im) for im in imgs])
    model = model.requires_grad_(False).to(dev).eval()

    def encode(imgs):
        with torch.inference_mode(), amp_context(dev, amp):
            out = model(prep(imgs).to(dev))
            if name == "phikon-v2":
                out = out.last_hidden_state[:, 0]
            if name == "virchow2":
                out = torch.cat([out[:, 0], out[:, 5:].mean(1)], dim=-1)
            if out.ndim != 2 or len(out) != len(imgs) or not torch.isfinite(out).all():
                raise ValueError("invalid encoder output")
            return out.cpu()

    return encode


class TileDataset:
    """The spawned workers receive only metadata. Each opens its own CPU reader."""

    def __init__(self, slide, side, context):
        self.path, self.mpp = slide.path, slide.mpp
        self.cache_mb = slide.cache_mb
        self.cols = math.floor(slide.w * self.mpp / side)
        self.rows = math.floor(slide.h * self.mpp / side)
        self.side, self.context = side, context
        self.reader = None

    def __len__(self):
        return self.cols * self.rows

    def __getitem__(self, index):
        if self.reader is None:
            from multiprocessing.util import Finalize

            self.reader = Slide(self.path, self.mpp, self.cache_mb)
            Finalize(self, self.reader.close, exitpriority=10)
        j, i = divmod(index, self.cols)
        x, y = (i + 0.5) * self.side, (j + 0.5) * self.side
        thumb = np.asarray(self.reader.read(x, y, self.side, 48), dtype="f")
        gray = thumb.mean(-1)
        if ((gray < 235) & (gray > 22) & (np.ptp(thumb, axis=2) > 14)).mean() < 0.2:
            return None
        return (
            (x, y),
            self.reader.read(x, y, self.side, round(self.side / 0.5)),
            self.reader.read(x, y, self.context, 400),
        )


def tissue_only(rows):
    return [row for row in rows if row is not None]


class AdaptiveEncoder:
    """Bound the number of RGB images in one forward pass across all slides."""

    def __init__(self, encode, batch):
        if batch < 1:
            raise ValueError("positive image batch required")
        self.encode = encode
        self.limit = batch

    def __call__(self, images):
        import torch

        pieces = []
        offset = 0
        while offset < len(images):
            n = min(len(images) - offset, self.limit)
            try:
                features = self.encode(images[offset : offset + n])
            except torch.cuda.OutOfMemoryError:
                if n == 1:
                    raise
                self.limit = n // 2
                print(
                    f"CUDA OOM: retrying offset {offset}, batch {n} -> {self.limit}",
                    file=sys.stderr,
                    flush=True,
                )
            else:
                if features.ndim != 2 or len(features) != n:
                    raise ValueError("encoder output lost image alignment")
                pieces.append(features.detach().cpu().float())
                offset += n
                continue
            # Leave the except block first, so the traceback no longer holds GPU tensors.
            torch.cuda.empty_cache()
        return torch.cat(pieces).numpy()


def extract(
    slide, enc, batch=DEFAULT_BATCH, side=200, context=800, num_workers=DEFAULT_WORKERS
):
    """Called by guarded CLI entry points only. Preserve order across I/O and OOM retries."""
    from torch.utils.data import DataLoader

    if batch < 1 or num_workers < 0:
        raise ValueError("invalid batch or worker count")
    model = enc if isinstance(enc, AdaptiveEncoder) else AdaptiveEncoder(enc, batch)
    ds = TileDataset(slide, side, context)
    opts = {}
    if num_workers:
        opts.update(multiprocessing_context="spawn", prefetch_factor=2)
    else:
        ds.reader = slide
    # At most 16 pairs per CPU job, independently of the GPU image batch.
    loader = DataLoader(
        ds,
        batch_size=16,
        shuffle=False,
        num_workers=num_workers,
        collate_fn=tissue_only,
        **opts,
    )
    xy, pairs, allfeat = [], [], []

    def flush():
        # Independent forwards for the two scales. 128 positions never mean 256 images at once.
        local, wide = zip(*pairs)
        x = np.stack([model(local), model(wide)], axis=1).astype("float16")
        if not np.isfinite(x).all():
            raise ValueError("nonfinite features")
        allfeat.append(x)
        pairs.clear()

    for rows in loader:
        for point, local, wide in rows:
            xy.append(point)
            pairs.append((local, wide))
            if len(pairs) >= min(batch, model.limit):
                flush()
    if pairs:
        flush()
    if not xy:
        raise ValueError("no eligible tissue")
    return np.asarray(xy, dtype="f"), np.concatenate(allfeat)
