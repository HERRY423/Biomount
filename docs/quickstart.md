# Check a change in research evidence offline

[Proof browser](report-browser.md) · [MCP client setup](../README.md#connect-an-mcp-client) · [中文手册](zh/manual.md#用公共变更公告检查私有研究)

## Try the historical example

From the repository root with Python 3.9 or newer, run the following command. It uses only bundled public records and the standard library.

```sh
python -m biomount watch --demo --text
```

Expect **3 matches and 4 uncovered fields**. Between ClinVar records `VCV000598618.1` and `.10`, the review status rose from one star to two, the submitter count changed from one to three, and the last evaluation date changed. The classification stayed the same. The example covers none of the four fields for `VCV000587514.5`. These counts refer to fields. They say nothing about patient risk.

For the [0.3.0 release](https://github.com/HERRY423/Biomount/releases/tag/v0.3.0), download the universal Python wheel and `SHA256SUMS` and [verify the download](distribution.md). In a new virtual environment, install the wheel and export the demo as HTML.

```sh
python -m pip install --no-index --no-deps ./biomount-0.3.0-py3-none-any.whl
bm watch --demo --text --out exercise
bm report build exercise --out review.html
```

Open `review.html` locally. The audit directory contains `README.md`, `SUMMARY.txt`, `findings.tsv` and `audit.json`. Choose a new output path each time. The demo checks a pinned historical example once, reads no private VCF and installs no feed. It has no publisher signature. A separate [signed practice file](demo/README.md) lets you try local signature verification.

In 0.3.0, omit `--text` for JSON. Current sources show a summary in a terminal and write JSON to pipes and redirected files by default. Pass `--json` to force JSON in a terminal or `--text` to keep the summary in a file.

## Check your own VCF or manuscript

**You need a trusted feed.** The 0.3.0 release includes no hosted weekly service. If you have no feed, try the [historical replay](#trace-a-change-to-a-figure) or the [four-source sample](#check-a-four-source-observatory-release) from a source checkout. Keep real inputs and outputs in controlled storage.

### Install a local advisory

Obtain a reviewed advisory directory and its feed ID independently. Set `FEED_ID` to the trusted digest. Use either an independent pin as below or a publisher receipt with your own [allowed signers](verified-handoff.md). Reading the digest from the incoming folder alone checks only internal consistency.

```sh
bm --mode offline data advisory install incoming/clinvar --stream clinvar --expect "$FEED_ID"
bm data advisory list
bm watch cohort.vcf.gz --assembly GRCh38 --stream clinvar --text
bm watch manuscript.md --stream clinvar --out mentions
```

Select a specific installed revision with `--revision "$FEED_ID" --expect "$FEED_ID"`. For identifier-only review, supply the manuscript or a VCF with explicit identifiers. Provide `--assembly` only when you know the reference build.

### Check a four-source Observatory release

**Development checkout.** Start in a separate virtual environment at the repository root. Installation can download dependencies. The demo itself runs offline and creates a new directory.

```sh
python -m pip install '.[columnar]'
python examples/observatory/demo.py --work first-check
```

Open `first-check/panel.html` and `first-check/paper.html`. The first uses a single unannotated GRCh38 VCF row and two archived APP revisions. The second finds a synthetic correction present in both input tables. Each returns one lead for review. Neither needs a whole genome or a local ClinVar index. This unsigned sample cannot establish study coverage.

For your own data, [check a full Parquet release](observatory-sources.md#check-an-offline-parquet-release). Obtain the release and its trust material separately. If the release includes a Sigstore bundle, supply your independently trusted root. For a digest-pinned directory without an embedded signature, use `--expect "$RELEASE_ID"`.

```sh
bm watch paper.md --observatory release --trusted-root trusted_root.json --text
```

The **current source checkout** also provides a local installer for a full, officially signed `observatory.zip`. This example needs Cosign 3, an independently trusted release ID and a Sigstore root. It reads an existing archive and makes no network requests. The default maximum age is 14 days. This command requires a compatible publisher archive and is unavailable in the 0.3.0 wheel.

```sh
bm --mode offline data feed sync incoming/observatory.zip \
  --expect "$RELEASE_ID" --trusted-root trusted_root.json --out feed-store
bm --mode offline watch cohort.vcf.gz --assembly GRCh38 \
  --observatory feed-store --expect "$RELEASE_ID" --trusted-root trusted_root.json --text
```

Use the [rolling index](observatory-publishing.md#install-continuous-history-in-one-sync) to install multiple missing weeks in one command. The reader verifies each weekly manifest against its signature and checks the independent index digest.

When the store contains continuous weekly releases, add `--since YYYY-MM` to inspect intervening changes within the last 12 observation months. The history must extend to the start of the requested month. Gaps stop the scan. Use the latest observation to review citation notices, including older notices when the release supplies a current event table. Check the original notice type before concluding that a paper was retracted. See [signed feed installation](observatory-publishing.md#install-a-signed-observation-with-the-development-cli).

With the current checkout you can also supply a `.bib` or `.bib.gz` bibliography. For annotated VCFs, use intact INFO headers for VEP `CSQ` or SnpEff `ANN`. Identifiers in annotations can identify potential leads. A classification label alone cannot establish a variant identity.

For independently pinned directories, list earlier observations oldest first as repeated `--prior DIR ID` pairs. Each must connect to the next by content and date. For a snapshot or a project, attach the same trusted observation. The optional dependency graph links findings to local steps for review.

```sh
bm watch paper.bib --observatory current --expect "$ID" --since 2026-12 --prior earlier "$EARLIER_ID" --text
bm watch --snapshot frozen --dependencies graph.json --observatory current --expect "$ID" --text
bm watch --project study.json --observatory current --expect "$ID" --html study.html --text
bm watch --snapshot frozen --rules figure.claim --observatory current --expect "$ID" --text
```

### Interpret a result

- A VCF can be plain or gzip-compressed. Watch checks explicit VCV, `VariationID` and `VRS_ID` values. A bare numeric ID is treated as a VariationID only with `##source=ClinVar`. No genotype or rsID association is inferred. Manuscripts use explicit identifiers. A reference to an event needs human review.
- In 0.3.0, small variants without stable identifiers need local reference bases for VRS normalization. Bundled windows cover very few sites. A local `clinvar-variants` index can supply a unique VariationID. Assembly, contig and known chromosome lengths must agree. Watch never opens a path declared in a VCF header.
- In current sources, a compatible Observatory release can supply single-base coordinates and verified local windows for small variants. These can identify leads without a whole reference genome. Check `uncovered_requires_fasta` when a window cannot resolve an allele. A `no_delta_match` result does not verify the genome-wide reference or prove unchanged status. See [how to interpret VCF coverage](observatory-sources.md#interpret-vcf-coverage).
- Watch handles each ALT separately. In Observatory mode, `unassessed_records` includes rows with unresolved alternatives even if another ALT or annotation produced a lead. Check `normalization.failures` for reference mismatches, missing bases or unsupported alleles. To use a full local reference and mapping index explicitly, add `--local-reference --assembly GRCh38` for GRCh38 data. Inspect `clinvar_index_missing` and `clinvar_unmapped` when present.
- `review` counts leads. `matches` requires a verified baseline value. An `uncovered` field or absent change cannot establish that the evidence stayed the same. Counts of fields may differ from counts of records.
- `clinvar_changes` counts distinct public VCV observations per group. Repeated mentions of one revision count once. A revision can affect several groups. A label difference includes newly available or missing labels. Review status, tumor evidence and submitter counts can change independently. `version_only` means only the revision changed **within the projected fields**. Inspect the full source before interpreting a lead. No category certifies clinical reclassification or unchanged evidence.
- Use `--show-local-labels --out NEW_DIR` only in a trusted location. A simultaneous `--html FILE` includes the same private details. Even a list of matched public identifiers can reveal research interests.

For automation, select `--fail-on matches`, `review`, `incomplete` or `any`. A triggered condition returns 1. Invalid input or failed verification returns 2. Exit 0 means the selected check did not trigger. Inspect coverage independently.

## Trace a change to a figure

Use Bash from a source checkout with `examples/` and `benchmarks/`. Installing the source may download build tools. To stay offline, use the verified wheel instead of the `pip install .` step or substitute `python -m biomount.brief_cli` for `bm`.

```bash
work=$(mktemp -d)
python -m venv "$work/venv"
. "$work/venv/bin/activate"
python -m pip install .
python examples/public-drift/demo.py --work "$work/case"
BIOMOUNT_DATA_DIR="$work/case/recipient/data" bm watch \
  --stream clinvar-replay --name study --out "$work/report" --text
cat "$work/report/README.md"
```

The example builds a local feed from 50 historical revision pairs and registers a synthetic study separately. Expect **4 matching fields linked to 3 claims, 2 steps and 1 output**. Only one field touches a declared study dependency. Open `$work/case/recipient/review/README.md` to follow the review-star change to a figure caption. Keep study labels private.

Try two rules against the same baseline in a fresh directory.

```bash
python examples/public-drift/demo.py --decisions --work "$work/decisions"
```

The change from one star to two makes `below-two` false while `at-least-one` still holds. When the example removes a row, both decisions become undetermined.

For a worked editorial example, see the [ClinVar Drift Digest rehearsal](../examples/clinvar-digest/README.md). It separates historical panel observations, unsupported records and a positive control. Its practice signatures demonstrate local integrity only.

## Replay one rule on the public snapshots

Continue in the same shell. The historical example has exactly one snapshot per side. For a real comparison, specify the two exact snapshot paths.

```bash
cat >"$work/rules.json" <<'JSON'
{
  "format": "biomount.claim.v2",
  "claims": [{
    "id": "below-two-stars",
    "all": [{
      "record": "gene/BRAF/record.json", "variation_id": 598618,
      "field": "clinvar.review_status", "op": "<", "value": 2
    }]
  }]
}
JSON
bm claim --baseline "$work"/case/producer/frozen/[0-9a-f]* \
  --current "$work"/case/producer/drift/snapshots/[0-9a-f]* \
  --rules "$work/rules.json" --out "$work/result"
cat "$work/result/claims.json"
```

Expect `now_false`. The old value 1 passes the threshold and the new value 2 fails it. Each read includes a field path and receipt digest. This rule addresses review status only. It cannot establish pathogenicity.

## Other entry points

| Task | Short command | Full command |
| --- | --- | --- |
| Check a registered study | `bm watch --stream clinvar --name study` | `biomount audit advisories` |
| Compare rule outcomes | `bm claim --baseline OLD --current NEW --rules rules.json --out result` | `biomount impact evaluate` |
| Verify a frozen snapshot | `bm data verify-snapshot DIR --expect SHA256` | `biomount verify` |
| Serve a snapshot over stdio | `bm --mode offline serve --snapshot DIR` | `biomount --mode offline serve` |
| List installed advisories | `bm data advisory list` | `biomount advisory list` |

Put global options before the verb, as in `bm --mode offline data check`. Run `bm` for help or `bm serve` to start an MCP server.

## Maintain the example

The demo uses [pinned ClinVar records](../benchmarks/results/recheck-vcv-pairs.json) with provenance under [NCBI’s terms](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/). The archive includes MyGene.info attribution. Run `python examples/public-drift/build_watch_demo.py --out rebuilt.zip` to rebuild. Software and environment changes can alter snapshot and feed IDs. Review the original digests and differences before updating the pins in `watch_demo.py`.

The [packaging workflow](../.github/workflows/package.yml) builds a wheel from a source distribution, installs it offline outside the repository and checks the demo. See the [distribution guide](distribution.md) for reproducible builds and channel-specific publication requirements.
