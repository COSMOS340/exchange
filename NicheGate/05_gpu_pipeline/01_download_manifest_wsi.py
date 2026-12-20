import requests, shutil, time, argparse
from urllib.parse import urlsplit
from ngio import *


def download(r, dest):
    dest = Path(dest)
    dest.mkdir(exist_ok=True, parents=True)
    target = dest / r["file"]
    tmp = dest / (r["file"] + ".part")
    receipt = dest / (r["file"] + ".sha256")
    r = dict(r)
    if receipt.exists() and not r.get("sha256"):
        r["sha256"] = receipt.read_text().strip()
    if target.exists():
        digest = check(target, r)
    else:
        start = tmp.stat().st_size if tmp.exists() else 0
        if not (start and r.get("size") and start == int(r["size"])):
            if urlsplit(r["url"]).scheme != "https":
                raise ValueError("HTTPS expected")
            h = {"Accept-Encoding": "identity"}
            if start:
                h["Range"] = f"bytes={start}-"
            if r.get("etag"):
                h["If-Match"] = '"' + r["etag"] + '"'
            with requests.get(
                r["url"], headers=h, stream=True, timeout=(20, 120)
            ) as res:
                res.raise_for_status()
                if "html" in res.headers.get("Content-Type", "").lower():
                    raise ValueError("webpage in place of data")
                if start and res.status_code != 206:
                    raise ValueError("server did not resume, partial file preserved")
                if res.status_code == 206:
                    cr = re.fullmatch(
                        r"bytes (\d+)-(\d+)/(\d+)", res.headers.get("Content-Range", "")
                    )
                    if not cr or int(cr[1]) != start or int(cr[2]) + 1 != int(cr[3]):
                        raise ValueError("invalid Content-Range")
                    if not r.get("size"):
                        r["size"] = cr[3]
                elif not r.get("size") and res.headers.get("Content-Length"):
                    r["size"] = res.headers["Content-Length"]
                if (
                    r.get("etag")
                    and res.headers.get("ETag", "").strip('"') != r["etag"]
                ):
                    raise ValueError("source changed")
                with open(tmp, "ab") as f:
                    for b in res.iter_content(2**20):
                        f.write(b)
        if not tmp.stat().st_size:
            raise ValueError("empty response")
        digest = check(tmp, r)
        tmp.replace(target)
    receipt.write_text(digest + "\n")
    return dict(r, sha256=digest, size=target.stat().st_size)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--execute", action="store_true")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    if args.limit is not None and args.limit < 1:
        ap.error("--limit must be positive")
    rows = manifest(args.manifest)[: args.limit]
    print(
        len(rows),
        "objects, known size",
        sum(int(x.get("size") or 0) for x in rows),
        "bytes, unknown sizes",
        sum(not x.get("size") for x in rows),
    )
    if not args.execute:
        return
    log = []
    receipt = args.dest / "verified.tsv"
    if receipt.is_file():
        log = manifest(receipt)
    for r in rows:
        for i in range(4):
            try:
                verified = download(r, args.dest)
                break
            except requests.RequestException:
                if i == 3:
                    raise
                time.sleep(2**i)
        log = [item for item in log if item["slide"] != verified["slide"]]
        log.append(verified)
        tmp = receipt.with_suffix(".tmp")
        write(tmp, log)
        tmp.replace(receipt)


if __name__ == "__main__":
    main()
