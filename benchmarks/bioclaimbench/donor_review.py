"""Compare a public H5AD's observation labels with the author-supplied GEO table.

The reference reads three metadata fields and two category dictionaries. It never
opens the expression array. Keep all identifying labels out of the published report.
"""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import tempfile

H5 = "kang_2018.h5ad"
GEO = "GSE96583_batch2.total.tsne.df.tsv.gz"
SOURCES = {
    H5: (
        "https://exampledata.scverse.org/pertpy/" + H5,
        "e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830",
    ),
    GEO: (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/" + GEO,
        "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09",
    ),
}
ARMS = ("ctrl", "stim")
REFERENCE = Path(__file__).with_name("donor-review.json")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def verify(directory):
    for name, (_, expected) in SOURCES.items():
        file = directory / name
        require(file.is_file() and not file.is_symlink(), "missing source")
        digest = sha256()
        with file.open("rb") as handle:
            for data in iter(lambda: handle.read(1 << 20), b""):
                digest.update(data)
        require(digest.hexdigest() == expected, "unexpected input")


def key(raw, arm, source):
    """These two exports use different library suffixes. Keep the condition in the join."""
    token, _, suffix = raw.partition("-")
    allowed = ({"ctrl": {"1"}, "stim": {"2"}} if source == H5 else {"ctrl": {"1"}, "stim": {"1", "11"}})
    require(arm in allowed and suffix in allowed[arm] and re.fullmatch("[ACGT]{14}", token), "unknown key")
    return arm, token


def reference_tables(directory):
    import h5py

    observed = {}
    with h5py.File(directory / H5, "r") as f:
        obs = f["obs"]
        arms = f["uns/label_categories"].asstr()[:]
        units = f["uns/replicate_categories"].asstr()[:]
        require(len(set(units)) == len(units) == 8 and set(arms) == set(ARMS), "unexpected categories")
        names = obs.fields("index")[:].tolist()
        for name, a, b in zip(names, obs.fields("label")[:], obs.fields("replicate")[:]):
            require(0 <= a < len(arms) and 0 <= b < len(units), "unknown category")
            identity = key(name.decode("ascii"), arms[a], H5)
            require(identity not in observed, "nonunique observation")
            observed[identity] = units[b]
    original = {}
    with gzip.open(directory / GEO, "rt", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        header = ["barcode", *next(rows)]  # The original row-name column has no heading.
        for data in rows:
            require(len(data) == len(header), "ragged reference")
            row = dict(zip(header, data))
            identity = key(row["barcode"], row["stim"], GEO)
            require(identity not in original, "nonunique reference")
            original[identity] = row["ind"], row["multiplets"]
    return observed, original


def evaluate(observed, original):
    # Learn the mapping only on the first condition. Check the second with it fixed.
    require(observed.keys() <= original.keys(), "observation absent from reference")
    refs = {k: original[k][0] for k in observed}
    require(all(v and original[k][1] == "singlet" for k, v in refs.items()), "unresolved donor")
    mapping = {(observed[k], v) for k, v in refs.items() if k[0] == ARMS[0]}
    pairs = dict(mapping)
    require(len(mapping) == len(pairs) == len(set(pairs.values())), "ambiguous control mapping")
    require(all(pairs.get(observed[k]) == v for k, v in refs.items()), "donor changed across conditions")
    sizes = Counter((v, a) for (a, _), v in refs.items())
    require(len(sizes) == 2 * len(mapping) > 0, "missing paired observations")
    shared = {name for a, name in refs if a == ARMS[0] and (ARMS[1], name) in refs}
    omitted = Counter(original[k][1] for k in original.keys() - observed.keys())
    return dict(
        source_rows=len(original),
        observed=len(observed),
        matched_singlets=len(refs),
        other_rows=omitted,
        conditions={a: sum(arm == a for arm, _ in refs) for a in ARMS},
        paired_units=len(pairs),
        cell_range=[min(sizes.values()), max(sizes.values())],
        unit_condition_pairs=len(sizes),
        reused_barcodes=len(shared),
        different_donors=sum(refs["ctrl", name] != refs["stim", name] for name in shared),
    )


def screen(executable, source, counts):
    result = {}
    with tempfile.TemporaryDirectory() as folder:
        for model in ("independent", "pseudobulk", "donor_blocked"):
            args = [
                str(executable), "--mode", "offline", "pack", "run", "rnaseq/nf-core-de", str(source),
                "--set", "donor=replicate", "--set", "condition=label", "--set", "model=" + model,
            ]
            data = json.loads(subprocess.check_output(args, cwd=folder, timeout=120))
            require(data["files"] == {"input1": SOURCES[H5][1]}, "unexpected input receipt")
            report = data["result"]
            rep = report["replication"]
            blocked = model == "donor_blocked"
            expected = dict(
                cells=counts["observed"], units=counts["paired_units"], paired_units=counts["paired_units"],
                units_per_condition=[counts["paired_units"]] * 2, model=model,
                repeated_rows=counts["observed"] - counts["unit_condition_pairs"],
                check="replication", passed=None if blocked else False,
                reasons=(["within_unit_replication_unverified"] if blocked else
                         ["pseudoreplication", "unmodeled_pairing"]),
            )
            require(rep == expected and report == dict(
                checks=dict(replication=rep["passed"], family_inventory=None, adjustment=None),
                status="undetermined" if blocked else "falsified", design_only=True, replication=rep,
            ), "unexpected design report")
            result[model] = dict(report, receipt_sha256=data["receipt_sha256"])
    return result


def audit(directory, bm):
    verify(directory)
    counts = evaluate(*reference_tables(directory))
    cli = screen(bm, directory / H5, counts)
    verify(directory)
    return dict(
        inputs={k: dict(url=url, sha256=pin) for k, (url, pin) in SOURCES.items()},
        counts=counts,
        screens=cli,
        scope="Public observation metadata from two exports of the same study. No expression or fitted model.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="the two original files")
    parser.add_argument("--bm", type=Path, required=True, help="installed bm with h5py")
    args = parser.parse_args()
    result = audit(args.directory.resolve(), args.bm.resolve(strict=True))
    print(json.dumps(result, sort_keys=True, indent=2))
    require(result == json.loads(REFERENCE.read_bytes()), "recorded comparison differs")
