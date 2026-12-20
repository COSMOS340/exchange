from tiles import *
import argparse


def main():
    p = argparse.ArgumentParser()
    p.add_argument("manifest", type=Path)
    p.add_argument("images", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument(
        "--encoder",
        choices=["phikon-v2", "resnet50", "uni2-h", "virchow2", "toy"],
        default="phikon-v2",
    )
    p.add_argument("--batch", type=int, default=DEFAULT_BATCH)
    p.add_argument("--amp", choices=["bf16", "fp16", "off"], default="bf16")
    p.add_argument("--num-workers", type=int, default=DEFAULT_WORKERS)
    p.add_argument("--slide-cache-mb", type=int, default=DEFAULT_CACHE_MB)
    p.add_argument("--device", default="auto", choices=["cpu", "auto", "cuda"])
    args = p.parse_args()
    if args.batch < 1 or args.num_workers < 0 or args.slide_cache_mb < 0:
        p.error("require batch >= 1 and non-negative num-workers and slide-cache-mb")
    dev = device_name(args.device)
    amp = args.amp if dev == "cuda" and args.encoder != "toy" else "off"
    args.cache.mkdir(parents=True, exist_ok=True)
    enc = None
    for r in manifest(args.manifest):
        f = args.images / r["file"]
        out = args.cache / (r["slide"] + ".npz")
        if args.encoder == "toy" and r["cohort"] != "synthetic":
            raise ValueError("toy encoder is for synthetic tests only")
        digest = check(f, r)
        if out.exists():
            with np.load(out, allow_pickle=False) as a:
                if (
                    str(a["encoder"]) != args.encoder
                    or "amp" not in a
                    or str(a["amp"]) != amp
                    or str(a["source_sha256"]) != digest
                    or str(a["patient"]) != r["patient"]
                    or (
                        r.get("mpp")
                        and abs(float(r["mpp"]) / float(a["mpp"]) - 1) > 0.08
                    )
                ):
                    raise ValueError("stale cache")
            continue
        if enc is None:
            enc = AdaptiveEncoder(encoder(args.encoder, dev, amp), args.batch)
        sl = Slide(f, r.get("mpp"), args.slide_cache_mb)
        try:
            xy, v = extract(sl, enc, args.batch, num_workers=args.num_workers)
            with out.with_suffix(".tmp").open("wb") as dest:
                np.savez(
                    dest,
                    features=v,
                    xy=xy,
                    encoder=args.encoder,
                    amp=amp,
                    batch_limit=enc.limit,
                    source_sha256=digest,
                    mpp=sl.mpp,
                    side=200,
                    context=800,
                    patient=r["patient"],
                )
            out.with_suffix(".tmp").replace(out)
            print(
                f"{r['slide']} {v.shape} AMP={amp} batch_limit={enc.limit}", flush=True
            )
        finally:
            sl.close()


if __name__ == "__main__":
    from multiprocessing import freeze_support

    freeze_support()
    main()
