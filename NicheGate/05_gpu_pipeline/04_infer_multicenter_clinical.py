from inference import *
import argparse

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["manifest", "cache", "model_dir", "dest"]:
        p.add_argument(k, type=Path)
    p.add_argument("--device", default="auto")
    p.add_argument("--clinical", type=Path)
    a = p.parse_args()
    print(
        infer(
            manifest(a.manifest),
            a.cache,
            a.model_dir,
            a.dest,
            device_name(a.device),
            a.clinical,
        )
    )
