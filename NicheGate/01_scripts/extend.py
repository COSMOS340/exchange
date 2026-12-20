from fetch import *


def codex():
    info = json.load(open(B / "schurch/mendeley.json"))[0]
    x = info["content_details"]
    u = (
        "https://data.mendeley.com/public-api/datasets/mpjzbtfgfr/files/"
        + info["id"]
        + "/file_downloaded"
    )
    out = S / "schurch_codex" / info["filename"]
    if out.exists():
        return
    r = requests.get(u, timeout=25)
    r.raise_for_status()
    url = r.json()["url"]
    assert ".amazonaws.com/" in url
    fetch(
        url,
        out,
        x["size"],
        x["sha256_hash"],
        next((B / "schurch").glob("*partial")),
        230000000,
    )
    if out.exists():
        log = src / "downloads.tsv"
        log.write_text(log.read_text().replace(url, u))


def papers():
    for id in [39788558, 37349501, 32763154, 40189697, 41360923]:
        fn = src / f"{id}.json"
        if id == 39788558:
            fn = src / "paper.json"
        fetch(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:"
            + str(id)
            + "%20AND%20SRC:MED&format=json",
            fn,
        )
        pmc = json.load(open(fn))["resultList"]["result"][0].get("pmcid")
        if pmc:
            fetch(
                "https://www.ebi.ac.uk/europepmc/webservices/rest/"
                + pmc
                + "/fullTextXML",
                src / (str(id) + ".xml"),
            )


if __name__ == "__main__":
    for action in sys.argv[1:]:
        try:
            if action == "papers":
                papers()
            if action == "codex":
                codex()
            if action == "path":
                fetch(
                    json.load(open(src / "pathdb.json"))["DATA_RESOURCE_URL"],
                    src / "pathdb.csv",
                    limit=230000000,
                )
        except Exception as e:
            print(type(e).__name__, str(e)[:130])
