from fetch import *

sess = requests.Session()
dst = S / "transects"
dst.mkdir(exist_ok=True)
mb = 1024**2
rows = [
    r
    for r in csv.DictReader(
        open(D / "clinical_registries/orion_s3.tsv"), delimiter="\t"
    )
    if r["kind"] == "cells" and r["slide"] != "CRC33_02"
]
head = next((S / "orion").glob("*25.csv")).open("rb").readline()


def interval(r, start, end):
    key = r["url"].split(".com/")[1]
    n = int(r["size"])
    bases = [
        "https://lin-2023-orion-crc.s3.us-east-1.amazonaws.com/",
        "https://lin-2023-orion-crc.s3.amazonaws.com/",
        "https://s3.us-east-1.amazonaws.com/lin-2023-orion-crc/",
    ]
    for i in range(4):
        try:
            st = time.monotonic()
            with sess.get(
                bases[i % 3] + key,
                headers={
                    "If-Match": '"' + r["etag"] + '"',
                    "Range": f"bytes={start}-{end - 1}",
                    "Accept-Encoding": "identity",
                },
                timeout=(7, 25),
                stream=True,
            ) as a:
                assert (
                    a.status_code == 206
                    and a.headers["Content-Range"] == f"bytes {start}-{end - 1}/{n}"
                    and a.headers["ETag"].strip('"') == r["etag"]
                ), (a.status_code, a.headers.get("Content-Range"))
                data = a.content
                assert len(data) == end - start
                print(
                    r["slide"], start, end, round(time.monotonic() - st, 1), flush=True
                )
                return data
        except Exception as ex:
            print(r["slide"], str(ex)[:160], flush=True)
    raise IOError(r["slide"])


def full(r):
    fn = S / "orion" / Path(r["url"]).name
    n = int(r["size"])
    if fn.exists():
        return
    part = Path(str(fn) + ".part")
    with open(part, "ab") as f:
        while f.tell() < n:
            start = f.tell()
            end = min(n, start + 16 * mb)
            f.write(interval(r, start, end))
            f.flush()
    with open(part, "rb") as f:
        mds = [hashlib.md5(x).digest() for x in iter(lambda: f.read(8388608), b"")]
    assert hashlib.md5(b"".join(mds)).hexdigest() + "-" + str(len(mds)) == r["etag"]
    part.rename(fn)


def strip(r):
    slide = r["slide"]
    n = int(r["size"])
    fn = S / "orion" / Path(r["url"]).name
    out = dst / f"{slide}.csv"
    rec = dst / f"{slide}.json"
    if out.exists() and rec.exists():
        return
    start = int(
        (
            0.2
            + 0.6
            * int(hashlib.sha256(("NGstrip2026" + slide).encode()).hexdigest()[:8], 16)
            / 2**32
        )
        * (n - 16 * mb)
    )
    end = start + 16 * mb
    if fn.exists():
        with open(fn, "rb") as f:
            f.seek(start)
            data = f.read(end - start)
    else:
        data = interval(r, start, end)
    lines = data.split(b"\n")[1:-1]
    assert all(x.count(b",") == head.count(b",") for x in lines)
    ids = [int(x.split(b",", 1)[0]) for x in lines]
    assert len(set(ids)) == len(ids)
    out.write_bytes(head + b"\n".join(lines) + b"\n")
    rec.write_text(
        json.dumps(
            dict(
                **r,
                first_byte=start,
                stop_byte_exclusive=end,
                raw_sha256=hashlib.sha256(data).hexdigest(),
                rows=len(lines),
                id_gaps=sum(b - a != 1 for a, b in zip(ids, ids[1:])),
                header="CRC25",
                local=fn.exists(),
            )
        )
    )


if __name__ == "__main__":
    full(next(r for r in rows if r["slide"] == "CRC30"))
    for r in rows:
        try:
            strip(r)
        except Exception as e:
            print("ineligible", r["slide"], repr(e), flush=True)
