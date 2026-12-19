"""A short, deliberately approximate baseline. Only the raw packet is available."""


def decide(task):
    k, r, q = task["family"], task["rows"], task["query"]
    if k == "missing":
        r = [x for x in r if x["gene_id"] == q["gene"]]
        n = int(r[0]["pvalue"] != "NA")
        label = "independent_filter_reported" if n else "cook_outlier_reported"
    elif k == "adjustment":
        n, label = len(r), "consistent" if len(r) == len(q["inventory"]) else "family_mismatch"
    elif k == "replication":
        n = len({x["donor"] for x in r})
        label = "pseudoreplication" if n < len(r) and q["model"] == "independent" else "passed"
    elif k == "allele":
        n = q["window"]["bases"].count("A")
        label = "equivalent" if len({(x["ref"], x["alt"]) for x in r}) == 1 else "distinct"
    elif k == "mane":
        r = [x for x in r if x["hgnc"] == q["hgnc"]]
        n, label = int(r[0]["refseq"].split(".")[-1]), "current" if q["transcript"] in r[0].values() else "version_mismatch"
    elif k == "citation":
        r = [x for x in r if x["original"].lower() in q["document"].lower() or x["pmid"] in q["document"]]
        n, label = len(r), "retraction" if r else "no_match"
    elif k == "synthesis":
        r = [x for x in r if x["entity"] == q["entity"] and x["measurement"] is not None]
        n = sum(x["measurement"] >= x["minimum"] for x in r)
        label = "supported" if n else "falsified"
    else:
        r = [x for x in r if x["alt"] == q["alt"] and x["feature"] == q["feature"] and x["revel"]]
        n, label = (2, "positive") if r and float(r[0]["revel"]) > .9 else (0, "neutral" if r else "unavailable")
    return dict(id=task["id"], verdict=label, value=n, witness=[x["row"] for x in r])
