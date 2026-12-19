"""Offline observation tool. Accepts public task packets only. No scorer or gold imports."""

from biomount import advisory_audit, belnap, methodology, observatory_sources, svi_adapter


def inspect(task):
    """Observations for the assisted arm. Surfaces intermediate values, without a submitted answer."""
    family, query, rows = task["family"], task["query"], task["rows"]
    if family == "missing":
        row, = (r for r in rows if r["gene_id"] == query["gene"])
        pq = methodology.probabilities(row)
        try:
            reason = methodology.missing_reason(row, *pq)
        except ValueError:
            reason = "inconsistent"
        return dict(target_row=row["row"], fields=list(pq), missing_reason=reason)
    if family == "adjustment":
        equal = {r["test"] for r in rows} == set(query["inventory"])
        try:
            methodology.adjustment([methodology.probabilities(r) for r in rows])
            valid = True
        except ValueError:
            valid = False
        return dict(inventory_matched=equal, observed_bh_consistent=valid, tested=len(rows))
    if family == "replication":
        return methodology.replication({r["row"]: (i, r) for i, r in enumerate(rows)},
                                       donor="donor", condition="condition", model=query["model"])
    if family == "allele":
        if len({r["assembly"] for r in rows}) > 1:
            return {"same_assembly": False}
        # Never export a real-world allele accession from these synthetic windows.
        results = [observatory_sources.window_identity(dict(query, assembly=r["assembly"]), r["pos"],
                                                       r["ref"], r["alt"]) for r in rows]
        return dict(same_assembly=True, enclosed=all(results),
                    same_normalized_edit=results[0] == results[1] if all(results) else None,
                    span=[x["vrs_end"] - x["vrs_start"] if x else None for x in results])
    if family == "mane":
        row, = (r for r in rows if r["hgnc"] == query["hgnc"])
        names = (row["refseq"], row["ensembl"])
        t = query["transcript"]
        return dict(gene_row=row["row"], exact=t in names,
                    stem=any(t.split(".")[0] == x.split(".")[0] for x in names), versioned="." in t,
                    refseq_version=int(row["refseq"].split(".")[-1]))
    if family == "citation":
        lines, bib = query["document"].splitlines(), query["format"] == "bib"
        tokens = set()
        for line in (advisory_audit._bib_lines(lines) if bib else lines):
            tokens.update(advisory_audit._citations(line, bib=bib))
            tokens.update("".join(k.split()) for k in advisory_audit.MENTION.findall(line))
        events = {r["row"]: r["nature"] for r in rows
                  if "doi:" + r["original"].lower() in tokens or "PMID:" + r["pmid"] in tokens}
        return dict(references=sorted(tokens), original_notices=events)
    if family == "synthesis":
        selected = {r["row"]: r["measurement"] >= r["minimum"] for r in rows
                    if all(r[k] == v for k, v in query.items()) and r["measurement"] is not None}
        return dict(measurements=selected, merged=belnap.combine("merge", list(selected.values()) or [None]).name)
    if family == "calibration":
        return {"points": {r["row"]: svi_adapter.revel_points(float(r["revel"])) for r in rows
                           if all(r[k] == v for k, v in query.items()) and r["consequence"] == "missense_variant"
                           and r["revel"] is not None}}
    raise ValueError("unknown methodology task")
