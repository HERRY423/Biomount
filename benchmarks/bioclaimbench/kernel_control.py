"""Software-only reference baseline, kept outside all model runners."""

from .kernel_observations import inspect


def decide(task):
    result = inspect(task)
    family = task["family"]
    refs = [r["row"] for r in task["rows"]]
    if family == "missing":
        verdict, refs = result["missing_reason"], [result["target_row"]]
        value = sum(x is not None for x in result["fields"])
    elif family == "adjustment":
        verdict = ("family_mismatch" if not result["inventory_matched"] else
                   "consistent" if result["observed_bh_consistent"] else "inconsistent")
        value = result["tested"]
    elif family == "replication":
        verdict, value = next(iter(result["reasons"]), "passed"), result["units"]
    elif family == "allele":
        verdict = ("build_mismatch" if not result["same_assembly"] else "unverified" if not result["enclosed"]
                   else "equivalent" if result["same_normalized_edit"] else "distinct")
        value = result["span"][0] if result.get("enclosed") else 0
    elif family == "mane":
        verdict = ("current" if result["exact"] else "different_transcript" if not result["stem"] else
                   "version_mismatch" if result["versioned"] else "unversioned")
        refs, value = [result["gene_row"]], result["refseq_version"]
    elif family == "citation":
        refs = result["original_notices"]
        natures = set(refs.values())
        verdict = ("notice_history" if {"Retraction", "Reinstatement"} <= natures else
                   "retraction" if "Retraction" in natures else "reinstatement" if "Reinstatement" in natures
                   else "other_notice" if natures else "no_match")
        value = len(refs)
    elif family == "synthesis":
        refs = result["measurements"]
        verdict, value = result["merged"], sum(refs.values())
    else:
        refs = result["points"]
        value = next(iter(refs.values()), 0)
        verdict = "unavailable" if not refs else "positive" if value > 0 else "negative" if value < 0 else "neutral"
    return dict(id=task["id"], verdict=verdict, witness=sorted(refs), value=value)
