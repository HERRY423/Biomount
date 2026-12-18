"""Read-only queries on one locally installed Visium section."""

import math

from . import spatial_analysis as analysis
from .assemblies import ToolInputError, assembly_name
from .fetch import LocalMiss
from .local import spatial


def _points(args, spots):
    if "barcode" in args:
        anchor = next((s for s in spots if s.barcode == args["barcode"]), None)
        if not anchor:
            raise LocalMiss("Barcode unavailable in this section.")
        spots = [anchor]
    if "bbox" in args:
        try:
            x0, y0, x1, y1 = map(float, args["bbox"].split(","))
            if not all(map(math.isfinite, (x0, y0, x1, y1))) or x1 < x0 or y1 < y0:
                raise ValueError
        except ValueError:
            raise ToolInputError("bbox requires finite xmin,ymin,xmax,ymax in the requested frame") from None
        spots = [s for s in spots if x0 <= s.x <= x1 and y0 <= s.y <= y1]
    return spots


def _page(args, rows, columns, meta):
    from .tools import table
    offset, limit = args.get("offset", 0), args.get("limit", 100)
    end = offset + limit
    return table(rows[offset:end], args.get("format"), columns, **meta,
                 total_matches=len(rows), next_offset=end if end < len(rows) else None)


def _point_rows(args, spots, selected, meta, center):
    columns = [*analysis.Spot._fields[:-1], "mt_fraction"]
    if selected:
        columns += ["feature_id", "gene_umi", "cp10k"]
    distance = "distance" if args.get("coordinates") == "registered" else "distance_px"
    if center:
        columns.append(distance)
    rows = []
    for s in spots:
        row = s._asdict()
        row.pop("counts")
        row["mt_fraction"] = s.mt_umi / s.umi if s.umi and s.mt_umi is not None else None
        if selected:
            i, g = selected
            row.update(feature_id=g["id"], gene_umi=s.counts[i], cp10k=10000 * s.counts[i] / s.umi if s.umi else None)
        if center:
            row[distance] = math.hypot(center.x - s.x, center.y - s.y)
        rows.append(row)
    return _page(args, rows, columns, meta)


def query(tool, args):
    from .tools import validate_local
    validate_local(tool, args)
    try:
        key = spatial.identifier(args["section"])
        record, tables = spatial.section(key, assembly_name(args.get("build")))
    except ValueError as exc:
        raise ToolInputError(str(exc)) from None
    if tool.name == "spatial_qc":
        return {"section": key, "spot_table_available": "spots.tsv" in tables, **record}
    if "spots.tsv" not in tables:
        raise LocalMiss("Legacy section has no spot table. Reimport positions under a new release.")
    meta = {"section": key, "assembly": record["reference"]["assembly"], "frame": record["frame"]["id"]}
    selected = analysis.select_gene(record, args["gene"]) if "gene" in args else None
    spots = list(analysis.read_spots(tables["spots.tsv"]))
    region = args.get("region")
    if region is not None:
        if not record["regions"] or region not in record["regions"]["spots_per_region"]:
            raise LocalMiss("Region unavailable in the section vocabulary.")
        meta["region_id"] = region
    if tool.name in ("spatial_spots", "spatial_neighbors"):
        meta["units"] = record["frame"]["units"]
        if args.get("coordinates") == "registered":
            from .spatial_frames import transform
            mapping = record.get("registration")
            if not mapping:
                raise LocalMiss("No registered coordinate frame for this section.")
            meta.update(frame=mapping["target"], units=mapping["units"], registration_version=mapping["version"])
            spots = [s._replace(x=x, y=y) for s in spots for x, y in (transform(mapping, s.x, s.y),)]
        center = None
        if tool.name == "spatial_neighbors":
            center, = _points(args, spots)
            grid = {(s.array_row, s.array_col): s for s in spots}
            spots = list(analysis.neighbors(center, grid))
            meta["center"] = center.barcode
        else:
            spots = _points(args, spots)
        tissue = args.get("tissue", "in")
        if tissue != "all":
            spots = [s for s in spots if bool(s.in_tissue) == (tissue == "in")]
        if region is not None:
            spots = [s for s in spots if s.region_id == region]
        return _point_rows(args, spots, selected, meta, center)

    if not record.get("expression"):
        raise LocalMiss("This section has no expression matrix.")
    tissue = [s for s in spots if s.in_tissue and (region is None or s.region_id == region)]
    if tool.name == "spatial_autocorrelation":
        index, gene = selected
        return {**meta, "feature_id": gene["id"], "symbol": gene["symbol"], "transform": "log1p(CP10K)",
                "weights": "binary_visium_first_ring", **analysis.coverage(tissue),
                **analysis.moran(analysis.graph(tissue), index)}
    panel = [selected] if selected else list(enumerate(record["expression"]["features"]))
    group = args.get("group", "tissue")
    if group == "region" and not (record["regions"] or {}).get("annotated_spots"):
        raise LocalMiss("No annotated tissue spots for regional expression.")
    groups = analysis.groups(tissue) if group == "region" else [(region, tissue)]
    rows = [{"region_id": name, **analysis.expression(part, gene, index)}
            for name, part in groups for index, gene in panel]
    return _page(args, rows, ["region_id", *analysis.GENE], {**meta, "group": group})
