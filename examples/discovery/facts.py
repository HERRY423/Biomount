"""Exchange two signed, synthetic study summaries without sharing a filesystem or private keys."""

import argparse
from datetime import date
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import biomount as bm
from biomount import a2a_facts as wire, policy

SCOPE = {"contrast": "treatment-control", "taxon": "9606"}
PACK = "rnaseq/robust-de"
AS_OF = date(2026, 3, 1)
REFERENCE = "https://study.example/a2a"
EXPRESSION = "rnaseq/threshold"
CONTEXT = {"contrast": "treatment_mCherry_hND6", "taxon": "10090"}


def make_editions(root):
    """Run the same seven tests against two one-row teaching fixtures."""
    editions = []
    for i, fc in enumerate([2, -2]):
        path = root / f"study-{i}.tsv"
        path.write_text("gene_id\tpvalue\tpadj\tlog2FoldChange\tedgeR_logFC\tedgeR_FDR\tdonors\tloo_min_logFC\tloo_max_FDR\n"
                        f"KRAS\t0.001\t0.001\t{fc}\t1.25\t0.01\t6\t0.4\t0.02\n")
        with bm.session("summary", root=root / str(i), public=True) as s:
            x = s.bind_table(path, key="gene_id", check_bh=True, observed_on="2026-02-20", retracted=False)["KRAS"]
            s.claim("signal", (x.padj < .05) & (x.log2fc > 1) & (x.edgeR_logFC > 0) &
                    (x.edgeR_FDR < .05) & (x.donors >= 4) & (x.loo_min_logFC > 0) & (x.loo_max_FDR < .05))
        editions.append(bm.open_session(s.lock, expect_lock=s.receipt["sha256"]))
    return editions


def _write(path, data):
    path.write_bytes((json.dumps(data, indent=2, sort_keys=True) + "\n").encode())


def _receive(root, keys, order):
    # The example clock is frozen. Omit as_of to apply the receiver's UTC date.
    bus = bm.fact_bus(keys, packs=[PACK], scope=SCOPE, status="supported",
                      require_bh=True, max_age_days=30, as_of=AS_OF)
    receipts = []
    for name in order:
        packet = wire.parse((root / f"{name}.json").read_bytes(), 64 << 10)
        receipts.append(bus.receive(**packet))
    state = bus.snapshot()
    if state["states"] != {"conflicted": 1} or state["facts"] != 2 or state["authorized"]:
        raise ValueError("expected exactly one disputed proposition with two witnesses")
    return receipts, bus.inspect(state["adjudicate"][0])


def replay(root, keys):
    receipts, decision = _receive(root, keys, ["first", "second", "first"])
    _, reverse = _receive(root, keys, ["second", "first"])
    if (not receipts[0]["authorized"] or any(r["authorized"] for r in receipts[1:])
            or receipts[2]["added"] or reverse != decision):
        raise ValueError("duplicate or conflicting delivery changed the result")
    return {"first": receipts[0]["results"][0]["group"], "final": decision,
            "duplicate_ignored": True, "order_independent": True}


def audit_reference(root, key):
    """The receiver has an independent copy of the nf-core bytes, without the sender's lock."""
    from examples.planning.rna import SOURCE, PIN
    msg = wire.parse((root / "nf-core.json").read_bytes(), 64 << 10)
    bus = bm.fact_bus({REFERENCE: key}, packs=[EXPRESSION], scope=CONTEXT, require_bh=True, as_of=AS_OF)
    receipt, = bus.receive(**msg)["results"]
    result = bus.audit_tables(receipt["member"], {PIN: SOURCE.read_bytes()})
    if (result["authorized"] or set(result["reasons"]) != {"unknown_age", "unchecked_retraction"}
            or result["bh_assurance"] != "recomputed_from_declared_family"
            or result["tables"][0]["family"]["tested"] != 960):
        raise ValueError("the study audit did not reproduce")
    return result


def prepare(root, note=None):
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    keys = {}
    with TemporaryDirectory() as folder:
        for name, view in zip(("first", "second"), make_editions(Path(folder))):
            issuer = f"https://{name}.example/a2a"
            secret = Ed25519PrivateKey.generate()
            signer = bm.fact_signer(issuer, secret)
            keys[issuer] = wire.public_text(secret.public_key())
            part = signer.issue(view, "signal", entity="HGNC:6407", scope=SCOPE, pack=PACK)
            _write(root / f"{name}.json", dict(card=signer.card, message=wire.message(part)))
    # The synthetic sender locks and tables are gone.
    if note is not None:
        from examples.discovery.living import GENE
        pins = json.loads((note / "sources.json").read_bytes())
        review = bm.open_session(note / "second/biomount.lock", expect_lock=pins["expect_lock"])
        secret = Ed25519PrivateKey.generate()
        keys[REFERENCE] = wire.public_text(secret.public_key())
        signer = bm.fact_signer(REFERENCE, secret)
        part = signer.issue(review, "de_signal", entity="Ensembl:" + GENE, scope=CONTEXT, pack=EXPRESSION)
        _write(root / "nf-core.json", dict(card=signer.card, message=wire.message(part)))
        _write(root / "table-audit.json", audit_reference(root, keys[REFERENCE]))
    _write(root / "illustrative-keys.json", keys)
    receipt = replay(root, keys)
    _write(root / "adjudication.json", receipt)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path, help="create a synthetic example with fresh signing keys")
    group.add_argument("--replay", type=Path, help="check this example offline, using its illustrative keys")
    parser.add_argument("--note", type=Path, help="include a signed control from examples.discovery.living")
    args = parser.parse_args()
    if args.note and not args.out:
        parser.error("use --note with --out")
    with policy.mount("offline"):
        if args.out:
            receipt = prepare(args.out, args.note)
        else:
            keys = wire.parse((args.replay / "illustrative-keys.json").read_bytes())
            receipt = replay(args.replay, keys)
            if wire.canonical(receipt) != wire.canonical(wire.parse((args.replay / "adjudication.json").read_bytes())):
                parser.error("the adjudication file differs from verified replay")
            if REFERENCE in keys:
                audit = audit_reference(args.replay, keys[REFERENCE])
                if wire.canonical(audit) != wire.canonical(wire.parse((args.replay / "table-audit.json").read_bytes())):
                    parser.error("the table audit differs from verified replay")
        print(json.dumps({k: receipt[k]["status"] for k in ("first", "final")} | {
            "authorized": receipt["final"]["authorized"], "witnesses": len(receipt["final"]["witnesses"]),
            "duplicate_ignored": receipt["duplicate_ignored"], "order_independent": receipt["order_independent"]}))


if __name__ == "__main__":
    main()
