from graph import *
import argparse

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["manifest", "cache", "labels", "dest"]:
        p.add_argument(k, type=Path)
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--epochs", type=int, default=15)
    p.add_argument("--device", default="auto")
    p.add_argument(
        "--control", choices=["aligned", "mismatch", "shuffle"], default="aligned"
    )
    p.add_argument("--arch", choices=["gat", "abmil"], default="gat")
    p.add_argument(
        "--mode", choices=["joint", "structure", "abundance"], default="joint"
    )
    p.add_argument("--local-only", action="store_true")
    a = p.parse_args()
    print(
        train(
            manifest(a.manifest),
            a.cache,
            a.labels,
            a.dest,
            device_name(a.device),
            a.epochs,
            a.folds,
            a.arch,
            a.control,
            a.mode,
            a.local_only,
        )["metrics"]
    )
