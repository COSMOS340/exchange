from fetch import *
import urllib.parse as ul

qry = {
    "op": "and",
    "content": [
        {
            "op": "in",
            "content": {
                "field": "cases.project.project_id",
                "value": ["CPTAC-2", "CPTAC-3"],
            },
        },
        {"op": "=", "content": {"field": "files.data_type", "value": "Slide Image"}},
        {
            "op": "in",
            "content": {"field": "cases.primary_site", "value": ["Colon", "Rectum"]},
        },
    ],
}
fetch(
    "https://api.gdc.cancer.gov/files?"
    + ul.urlencode(
        dict(
            filters=json.dumps(qry, separators=(",", ":")),
            fields="file_name,file_id,md5sum,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.portions.slides.submitter_id",
            size=3000,
        )
    ),
    src / "cptac_gdc_slides.json",
)
for pmc in ["PMC7288636", "PMC6613306", "PMC8379288"]:
    path = src / (pmc + ".xml")
    fetch("https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=" + pmc, path)
    if path.exists():
        keys = [
            n[0].text
            for n in et.parse(path).getroot()
            if len(n) > 1 and n[0].text.endswith(".txt")
        ]
        if keys:
            fetch(
                "https://pmc-oa-opendata.s3.amazonaws.com/" + keys[-1],
                src / (pmc + ".txt"),
            )
import re, html

u = html.unescape(
    re.search(
        r'download href="(https://faspex[^"]+)"', (src / "cptac.html").read_text()
    ).group(1)
)
try:
    with requests.get(u, stream=True, timeout=(8, 18)) as q:
        print(q.status_code, q.headers.get("content-type"))
        if q.ok and "html" in q.headers.get("content-type", ""):
            (src / "tcia_package.html").write_bytes(next(q.iter_content(1500000)))
except Exception as e:
    print(type(e).__name__)
fetch(
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7288636/fullTextXML",
    src / "missoni_parent.xml",
)
