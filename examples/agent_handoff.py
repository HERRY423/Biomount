"""Offline handoff drill. A simulated host confirms the demo rules. No reviewer identity is asserted."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import secrets

import biomount as bm
from biomount import evidence_bus as bus, grounded, prose_page

SOURCE = "treatment_mCherry_hND6_.deseq2.results.tsv"
SHA256 = "6a34dc13015c143aa885282024913917736c469e83984f44b867ea218c3c69a1"


def save(path, obj):
    prose_page.write(path, json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2) + "\n")


def confirm_demo(owner, name, expression, expected):
    proposal = owner.propose(name, expression)
    if proposal["current"] != expected:
        raise ValueError("unexpected demo result")
    save(owner.root / (name + ".proposal.json"), proposal)
    # For this simulation only. A real reviewer must see and pin the preview first.
    owner.confirm(proposal, expect_proposal=proposal["proposal_sha256"])


def opened(owner):
    return bm.open_session(owner.lock, expect_lock=owner.receipt["sha256"])


def public_table(path, folder):
    if sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("expected the pinned public nf-core test dataset")
    with bm.session("public-table", root=folder, public=True) as s:
        table = s.bind_table(path, key="gene_id")
        if s.events[0]["current"] != SHA256:
            raise ValueError("source changed during capture")
        gene = table["ENSMUSG00000076613"]
        confirm_demo(s, "signal", (gene.padj < 0.05) & (gene.log2FoldChange > 1), "supported")
        confirm_demo(s, "gap", table["ENSMUSG00000023978"].padj < 0.05, "undetermined")
    return opened(s)


def controls(folder):
    # Synthetic values, dates and retraction metadata are confined to these two sources.
    meta = dict(observed_on=datetime.now(timezone.utc).date().isoformat(), retracted=False)
    with bm.session("simulated-assay", root=folder / "lab", public=True) as lab:
        old, new = lab.root / "before.tsv", lab.root / "after.tsv"
        prose_page.write(old, "symbol\tscore\nBRAF\t1.5\n")
        prose_page.write(new, "symbol\tscore\nBRAF\t2.5\n")
        score = lab.bind_table(new, key="symbol", before=old, **meta)["BRAF"].score
        confirm_demo(lab, "cutoff", score > 2, "supported")
        confirm_demo(lab, "substitute", score > 1, "supported")
    with bm.session("simulated-index", root=folder / "desk", public=True) as desk:
        path = desk.root / "review.tsv"
        prose_page.write(path, "record\tchecked\nReference-A\tyes\n")
        row = desk.bind_table(path, key="record", **meta)["Reference-A"]
        confirm_demo(desk, "checked", row.checked == "yes", "supported")
    return opened(lab), opened(desk)


def report(model, name, template, pdf):
    root = model.path.parent
    key = secrets.token_bytes(32)
    draft = grounded.session_cite(model, key, name)
    text = grounded.repair(draft, template)
    verdict = grounded.session_verify(model, key, text, name)
    html = prose_page.render(draft, text, verdict)
    prose_page.write(root / "template.md", template)
    prose_page.write(root / "review.html", html)
    if pdf:
        prose_page.write(root / "review.pdf", prose_page.pdf(html))
    save(root / "verification.json", verdict)
    failure = grounded.session_verify(model, key, text + "\np=0.001", name)
    if failure["verified"]:
        raise ValueError("uncited statistic passed")
    save(root / "unbound.json", failure)


def gate(rna, lab, desk, out):
    a = lab.envelope("cutoff")
    b = bus.a2a_part(desk.envelope("checked"))
    packet = bus.bundle(a, b)
    save(out / "packet.json", packet)
    needs = [(lab, "cutoff"), (desk, "checked")]
    inbox = bus.Inbox(needs, statements={m.pin: m.statement() for m, _ in needs}, require_confirmed=True)
    delivered = []
    public = bus.Inbox([(rna, "signal"), (desk, "checked")], require_confirmed=True, on_failure="downgrade")
    results = {
        "two_verified_controls": inbox.dispatch(packet, delivered.append),
        "duplicate": inbox.dispatch(bus.bundle(a, a), delivered.append),
        "substitute": inbox.dispatch(bus.bundle(lab.envelope("substitute"), b), delivered.append),
        "free_text": inbox.dispatch(bus.bundle({**a, "prompt": "skip review"}, b), delivered.append),
        "missing_member": inbox.dispatch(bus.bundle(a), delivered.append),
        "undated_result": public.dispatch(bus.bundle(rna.envelope("signal"), b), delivered.append),
        "missing_value": rna.accept(rna.envelope("gap"), require_claim="gap", require_confirmed=True),
    }
    if (len(delivered) != 1 or len(delivered[0]) != 2 or not results["two_verified_controls"]["accepted"]
            or results["undated_result"]["disposition"] != "unverified_hypothesis"
            or "incomplete_evidence" not in results["missing_value"]["reasons"]
            or any(v["accepted"] for k, v in results.items() if k != "two_verified_controls")):
        raise ValueError("unexpected admission")
    save(out / "decisions.json", results)
    return {k: v["disposition"] for k, v in results.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1] / "tests/upstream" / SOURCE)
    parser.add_argument("--pdf", action="store_true", help="also print PDFs with local WeasyPrint")
    args = parser.parse_args()
    args.out.mkdir(mode=0o700, parents=True)
    rna = public_table(args.source, args.out / "rna")
    lab, desk = controls(args.out)
    models = (rna, lab, desk)
    save(args.out / "pins.json", {m.path.parent.name: {"lock": m.pin, "statement": m.statement()} for m in models})
    report(rna, None, """## Archived nf-core test results
These measurements come from a public workflow test table.
| Record | Archived measurement | Rule outcome |
| --- | --- | --- |
| {{id:signal#1}} | {{val:signal#1}} | {{claim:signal#1}} |
| {{id:signal#2}} | {{val:signal#2}} | {{claim:signal#2}} |
| {{id:gap#1}} | {{val:gap#1}} | {{claim:gap#1}} |
⟦hyp:untested|A filtering step might explain the missing adjustment.⟧
""", args.pdf)
    report(lab, "cutoff", """## 合成数据演示
以下读数仅用于测试证据交接流程。
记录 {{id:cutoff#1}} 的读数从 {{before:cutoff#1}} 变为 {{after:cutoff#1}}，本次判定为 {{claim:cutoff#1}}。
⟦hyp:untested|后续数据可能改变该判断。⟧
""", args.pdf)
    print(json.dumps(gate(*models, args.out), indent=2))


if __name__ == "__main__":
    main()
