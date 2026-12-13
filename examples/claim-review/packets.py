"""Prepare two separate, reproducible blank review packets without evaluation results."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
import xml.etree.ElementTree as ET
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import form


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def originals(panel, sample, xml):
    evidence = {}
    if sample:
        sources = (panel / "sources.json").read_bytes()
        evidence["sources.json"] = sources
        for side in ("baseline", "current"):
            name = side + ".tsv"
            block = (sample / name).read_bytes()
            if sha(block) != json.loads(sources)[side]["slice_sha256"]:
                raise ValueError("holdout evidence does not match the source manifest")
            evidence["sample/" + name] = block
    else:
        with (panel / "source.tsv").open(encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                for side in ("a", "b"):
                    acc = row[side + "_accession"]
                    if not re.fullmatch(r"VCV[0-9]{9}\.[1-9][0-9]*", acc):
                        raise ValueError("expected a versioned public VCV")
                    raw = (xml / (acc + ".xml")).read_bytes()
                    if len(raw) > 32 << 20 or b"<!DOCTYPE" in raw or b"\x00" in raw:
                        raise ValueError("invalid VCV input")
                    archive, = ET.fromstring(raw).findall("VariationArchive")
                    group, = archive.findall("ClassifiedRecord/Classifications/GermlineClassification")
                    if (archive.get("Accession") != row["claim"]
                            or row["claim"] + "." + archive.attrib["Version"] != acc
                            or group.findtext("Description") != row[side + "_class"]
                            or group.findtext("ReviewStatus") != row[side + "_review"]):
                        raise ValueError("review text differs from raw VCV archive")
                    evidence["raw/" + acc + ".xml"] = raw
    return evidence


def arrange(raw, role):
    """A distinct pseudo-random permutation for each role, independent of answers."""
    rows = list(csv.reader(io.StringIO(raw.decode(), newline=""), delimiter="\t"))
    entries = sorted(rows[1:], key=lambda r: sha((role + "|" + r[0] + "|" + r[1]).encode()))
    output = io.StringIO()
    csv.writer(output, delimiter="\t", lineterminator="\n").writerows([rows[0], *entries])
    return output.getvalue().encode()


def write_zip(path, files):
    with ZipFile(path, "x", ZIP_DEFLATED) as z:
        for name, raw in sorted(files.items()):
            entry = ZipInfo(name)
            entry.compress_type = ZIP_DEFLATED
            z.writestr(entry, raw)


def build(panel, sample, xml, out):
    required = ("README.md", "source.tsv", "cases.json")
    base = {name: (panel / name).read_bytes() for name in required}
    base.update(originals(panel, sample, xml))
    if out.is_symlink() or out.exists():
        raise ValueError("choose a new packet directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    result = {}
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        target = Path(tmp) / "packets"
        target.mkdir()
        for role in ("first", "second"):
            name = role + ".tsv"
            blank = Path(tmp) / name
            blank.write_bytes(arrange((panel / name).read_bytes(), role))
            data = form.prepare(panel, blank)
            instructions = (
                "# 独立复核\n\n"
                f"本包角色为 `{role}`。请先读 README.md，用本机浏览器打开 review.html。"
                "个人代号需在每一行保持一致。未完成时可保存草稿，下次用同一页面导入。"
                f"完成后导出最终 TSV，保留原始 cases.json 和空白 {name}。"
                "如采用严格计分，在自己的离线环境中用预登记的 Ed25519 密钥签署最终文件。"
                "请将下方的 completed.tsv 和身份、密钥路径换成本人实际值。不要共享私钥。\n\n"
                "```bash\n"
                f'bm --mode offline claim adjudicate sign --role {role} --panel cases.json '
                '--form completed.tsv --identity "$REVIEW_ID" --key "$PRIVATE_KEY" --out signed.json\n'
                "```\n\n"
                "本包只包含公开资料。签名覆盖面板、角色、代号、身份和最终 TSV。"
                "请与组织者从独立渠道核对 ZIP 摘要，核验网页和原文的完整性。\n")
            files = {**base, name: blank.read_bytes(), "review.html": form.render(data),
                     "START.md": instructions.encode()}
            files["SHA256SUMS"] = "".join(f"{sha(b)}  {n}\n" for n, b in sorted(files.items())).encode()
            path = target / (role + ".zip")
            write_zip(path, files)
            result[role] = {"panel_id": data["panel"], "cases": len(data["rows"]),
                            "blank_sha256": sha(files[name]), "packet_sha256": sha(path.read_bytes())}
        if result["first"]["blank_sha256"] == result["second"]["blank_sha256"]:
            raise ValueError("review packets must have different row orders")
        (target / "packets.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        target.rename(out)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel", type=Path, required=True, help="existing blind directory")
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--xml", type=Path, help="exact VCV revision XML files for the historical panel")
    inputs.add_argument("--sample", type=Path, help="holdout sample folder")
    p.add_argument("--out", type=Path, required=True)
    options = p.parse_args()
    print(json.dumps(build(options.panel, options.sample, options.xml, options.out), indent=2))
