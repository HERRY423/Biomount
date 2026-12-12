"""Build an offline SpatialData version of the bundled 8-spot synthetic Visium example."""

import argparse
import csv
import json
from pathlib import Path
import shutil

SOURCE = Path(__file__).resolve().parent
REGISTRATION = {"target": "atlas", "units": "micrometer", "version": "align-1"}
AFFINE = [[0.3, 0, 0.25], [0, -0.5, 12.125], [0, 0, 1]]
VERSIONS = {"regions": "regions-1", "tissue_mask": "mask-1"}


def build(work):
    import anndata
    import numpy as np
    import pandas as pd
    from scipy.io import mmread
    from scipy.sparse import csr_matrix
    from spatialdata import SpatialData
    from spatialdata.models import ShapesModel, TableModel
    from spatialdata.transformations import Affine, Identity
    work.mkdir(mode=0o700, parents=True)
    for item in SOURCE.iterdir():
        if item.suffix in (".json", ".mtx", ".tsv", ".csv"):
            shutil.copyfile(item, work / item.name)
    desc = json.loads((work / "section.json").read_bytes())
    desc.update(versions=VERSIONS, registration={**REGISTRATION, "affine": AFFINE})
    (work / "classic.json").write_text(json.dumps(desc, indent=2) + "\n")
    obs = pd.read_csv(work / "positions.csv").set_index("barcode")
    centers = obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=float)
    shapes = ShapesModel.parse(centers, geometry=0, radius=27.5, transformations={
        desc["frame"]: Identity(), "atlas": Affine(AFFINE, input_axes=("x", "y"), output_axes=("x", "y"))})
    obs = obs.join(pd.read_csv(work / "regions.tsv", sep="\t").set_index("barcode")).fillna("")
    obs["spot_id"] = np.arange(len(obs))
    obs["scene"] = pd.Categorical(["capture"] * len(obs))
    measured = (work / "barcodes.tsv").read_text().splitlines()
    obs["measured"] = obs.index.isin(measured)
    with (work / "features.tsv").open() as stream:
        features = list(csv.reader(stream, delimiter="\t"))
    var = pd.DataFrame(features, columns=["feature", "gene_symbols", "feature_types"]).set_index("feature")
    rows = mmread(work / "baseline.mtx").transpose().tocsr()
    raw = np.zeros((len(obs), len(var)), dtype=np.int32)
    raw[obs.index.get_indexer(measured), :] = rows.toarray()  # 8 x 5 synthetic fixture only
    # X is intentionally normalized. Only 'counts' is a valid raw count layer.
    adata = anndata.AnnData(X=csr_matrix(raw * 0.1), obs=obs, var=var,
                            layers={"counts": csr_matrix(raw)}, obsm={"spatial": centers})
    table = TableModel.parse(adata, region="capture", region_key="scene", instance_key="spot_id")
    # Deliberately reverse rows so a positional join cannot pass the comparison.
    SpatialData(tables={"rna": table[::-1].copy()}, shapes={"capture": shapes}).write(work / "section.zarr")
    desc.update(format="biomount.spatialdata.v1", registration=REGISTRATION,
                spatialdata={"table": "rna", "shapes": "capture", "symbol_key": "gene_symbols",
                             "feature_type_key": "feature_types", "counts_layer": "counts",
                             "region_key": "region_id", "measured_key": "measured"},
                files={"spatialdata": "section.zarr", "scalefactors": "scale.json"})
    (work / "spatialdata.json").write_text(json.dumps(desc, indent=2) + "\n")
    return desc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    build(args.work)
    print(args.work / "spatialdata.json")
