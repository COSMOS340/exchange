from pathlib import Path
import requests, time, json, hashlib, sys, os, xml.etree.ElementTree as et, shutil, csv

D = Path("02_data")
B = D / "bench"
S = D / "spatial_protein"
src = D / "sources"


def fetch(url, out, size=0, expected="", prefix=None, limit=150000000, tag=""):
    out = Path(out)
    if out.exists():
        return
    tmp = out.with_suffix(out.suffix + ".part")
    if prefix and Path(prefix).exists() and not tmp.exists():
        shutil.copyfile(prefix, tmp)
    for trial in range(3):
        try:
            n = tmp.stat().st_size if tmp.exists() else 0
            if n != size or not n:
                with requests.get(
                    url,
                    stream=True,
                    headers={"Range": f"bytes={n}-", "Accept-Encoding": "identity"}
                    if n
                    else {},
                    timeout=(10, 45),
                ) as r:
                    print(
                        r.status_code,
                        out,
                        n,
                        r.headers.get("Content-Range"),
                        r.headers.get("content-length"),
                        flush=True,
                    )
                    r.raise_for_status()
                    if r.status_code == 206:
                        assert r.headers["Content-Range"].startswith(
                            "bytes " + str(n) + "-"
                        )
                    elif n:
                        raise ValueError("range ignored")
                    if tag:
                        assert r.headers["ETag"].strip('"') == tag
                    with open(tmp, "ab") as f:
                        for block in r.iter_content(1024 * 512):
                            if f.tell() + len(block) > limit:
                                raise ValueError("byte cap")
                            f.write(block)
            if size:
                assert tmp.stat().st_size == size
            if expected:
                with open(tmp, "rb") as f:
                    d = hashlib.file_digest(
                        f, "md5" if len(expected) == 32 else "sha256"
                    ).hexdigest()
                assert d == expected, d
            if tag:
                with open(tmp, "rb") as f:
                    mds = [
                        hashlib.md5(x).digest()
                        for x in iter(lambda: f.read(8388608), b"")
                    ]
                assert (
                    hashlib.md5(b"".join(mds)).hexdigest() + "-" + str(len(mds)) == tag
                )
            tmp.rename(out)
            with open(src / "downloads.tsv", "a") as log:
                print(
                    out,
                    url.split("?X-Amz-")[0].split("?AWSAccessKeyId")[0],
                    out.stat().st_size,
                    expected or tag,
                    sep="\t",
                    file=log,
                )
            return
        except Exception as e:
            print(out, repr(e).split("?")[0][:180], flush=True)
            time.sleep(1)


def spatial():
    for p in ["13901180", "schurch"]:
        pre = next((B / p).glob("*partial"))
        if p == "schurch":
            info = json.load(open(B / p / "mendeley.json"))[0]["content_details"]
            fetch(
                info["download_url"],
                S / "schurch_codex" / pre.stem,
                info["size"],
                info["sha256_hash"],
                pre,
                225000000,
            )
        else:
            info = next(
                a
                for a in json.load(open(B / p / "zenodo.json"))["files"]
                if a["key"].endswith("csv")
            )
            fetch(
                info["links"]["self"],
                S / "stage3_imc" / pre.stem,
                info["size"],
                info["checksum"][4:],
                pre,
            )


def orion(n):
    rec = []
    for x in et.parse(B / "orion/manifest.xml").getroot():
        if len(x) == 0:
            continue
        key = x[0].text
        slide = key.split("/")[1]
        if key.endswith("markers.csv") or not key.endswith(
            (".csv", "registered.ome.tif")
        ):
            continue
        rec.append(
            dict(
                patient=slide.split("_")[0],
                slide=slide,
                kind="cells" if key.endswith(".csv") else "HE",
                url="https://lin-2023-orion-crc.s3.amazonaws.com/" + key,
                size=int(x[3].text),
                etag=x[2].text.strip('"'),
                mpp_if=json.load(open(B / "orion" / (slide + ".ome.json")))[
                    "PhysicalSizeX"
                ],
            )
        )
    with open(D / "clinical_registries/orion_s3.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=rec[0], delimiter="\t")
        w.writeheader()
        w.writerows(rec)
    i = 0
    for r in sorted(rec, key=lambda x: x["size"]):
        if r["kind"] != "cells" or r["slide"] == "CRC33_02":
            continue
        name = r["url"].split("/")[-1]
        out = S / "orion" / name
        local = B / "orion" / name
        if local.exists() and not out.exists():
            out.symlink_to(os.path.relpath(local, out.parent))
        if i >= n:
            break
        if not out.exists() and not Path(str(out) + ".part").exists():
            chunks = B / "orion/pieces" / r["slide"]
            if (chunks / "1").exists():
                with requests.get(
                    r["url"],
                    headers={"Range": "bytes=0-8388607", "Accept-Encoding": "identity"},
                    timeout=40,
                    stream=True,
                ) as first:
                    assert (
                        first.status_code == 206
                        and first.headers["Content-Range"].startswith(
                            "bytes 0-8388607/"
                        )
                        and first.headers["ETag"].strip('"') == r["etag"]
                    )
                    initial = first.content
                    assert len(initial) == 8388608
                with open(str(out) + ".part", "wb") as dest:
                    dest.write(initial)
                    for j in range(1, 300):
                        part = chunks / str(j)
                        if not part.exists() or part.stat().st_size != 8388608:
                            break
                        dest.write(part.read_bytes())
        if not out.exists():
            fetch(r["url"], out, r["size"], limit=r["size"], tag=r["etag"])
        if out.exists():
            i += 1
        elif i < 4:
            break


if __name__ == "__main__":
    if sys.argv[1] == "spatial":
        spatial()
    elif sys.argv[1] == "orion":
        orion(int(sys.argv[2]))
    elif sys.argv[1] == "meta":
        for a in sys.argv[2:]:
            name, url = a.split("=", 1)
            fetch(url, src / name)
