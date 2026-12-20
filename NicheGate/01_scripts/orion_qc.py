from keys import *

for f in (D / "spatial_protein/orion").glob("*.csv"):
    a = pd.read_csv(
        f,
        usecols=[
            "CD31",
            "SMA",
            "CD45",
            "CD68",
            "CD163",
            "CD8a",
            "CD3e",
            "Pan-CK",
            "Hoechst",
        ],
        dtype="float32",
    )
    print(f.name, len(a))
    print(
        a.quantile([0, 0.001, 0.01, 0.05, 0.1, 0.5, 0.75, 0.9, 0.95, 0.99])
        .round(1)
        .to_string()
    )
