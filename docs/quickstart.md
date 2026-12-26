# Check a change in research evidence offline

[Test two conditions](#test-two-conditions-on-the-same-record) · [Check your own files](#check-your-own-vcf-or-manuscript) · [MCP client setup](mcp-agent.md#connect-an-mcp-client) · [中文手册](zh/manual.md#用公共变更公告检查私有研究)

## Try the historical example

From the repository root with Python 3.9 or newer, run the following command. It uses only bundled public records and the standard library.

```sh
python -m biomount watch --demo --text --html review.html
```

Open `review.html`. Expect **3 matches and 4 uncovered fields**. Between ClinVar records `VCV000598618.1` and `.10`, the review status rose from one star to two, the submitter count changed from one to three, and the last evaluation date changed. The classification stayed the same. The example covers none of the four fields for `VCV000587514.5`. These are field counts. Review the source before making any clinical judgment.

### Recheck existing prose with 0.5.0

Use the 0.5.0 checkout or a locally built 0.5.0 wheel for [existing report review](report-review.md). Run `python -m biomount review --demo --out draft` and open `draft/review.html` to try it without any study data. After installing this checkout, run `python examples/report-review/walkthrough.py work` to see [how revisions and evidence interact](report-review.md#review-a-revised-manuscript). For a verified report, [export scoped client settings](report-review.md#connect-an-agent) for MCP, Biomni, LangChain or Codex. The older wheel below covers the earlier examples.

### Using a released wheel

Download the [0.4.1 wheel](https://github.com/HERRY423/Biomount/releases/download/v0.4.1/biomount-0.4.1-py3-none-any.whl) and [SHA256SUMS](https://github.com/HERRY423/Biomount/releases/download/v0.4.1/SHA256SUMS), then [verify the download](distribution.md). In a new virtual environment, install the wheel and export the demo as HTML.

```sh
python -m pip install --no-index --no-deps ./biomount-0.4.1-py3-none-any.whl
bm radar --demo
bm watch --demo --text --out exercise
bm report build exercise --out exercise.html
```

The [evidence radar](radar.md) highlights one retracted reference and two ClinVar changes. Open `exercise.html` locally for the separate watch example. Each run needs a fresh output path. The `exercise` folder contains `README.md`, `SUMMARY.txt`, `findings.tsv` and `audit.json`. This demo checks pinned public records without installing a feed. For local signature verification use the [signed practice file](demo/README.md).

Biomount 0.4.1 shows a summary in a terminal and writes JSON to pipes and redirected files by default. Pass `--json` to force JSON in a terminal or `--text` to keep the summary in a file.

## Test two conditions on the same record

A review star can change without invalidating every claim about the record. Try the threshold from the [README](../README.md) alongside a second condition on the same field. The first fails while the second still holds.

Run this Bash example from the current repository root. The example uses the standard library. Install the checkout with `python -m pip install .` in a separate virtual environment to get `bm`, or substitute `python -m biomount` for `bm` below.

```bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
cat > "$work/review.claim" <<'RULES'
claim below_two: clinvar.review_stars(VCV000598618, gene=BRAF) < 2.
claim reviewed: clinvar.review_stars(VCV000598618, gene=BRAF) >= 1.
RULES
inputs=(--baseline "$work"/case/frozen/[0-9a-f]*
        --current "$work"/case/drift/snapshots/[0-9a-f]*
        --rules "$work/review.claim")
bm claim "${inputs[@]}" --out "$work/decisions"
bm report verify "${inputs[@]}" --out "$work/report"
bm report verify "${inputs[@]}" --verify "$work/report"
bm report build "$work/report" "${inputs[@]}" --out "$work/review.html"
echo "$work/review.html"
```

The first script prepares the snapshots and checks the full 50-pair public panel. The next commands apply **your two conditions** to one record. The example has one snapshot on each side. Use exact, independently verified paths in your own study.

| Condition | Result in `decisions/claims.json` | What to do |
| --- | --- | --- |
| `below_two` | `now_false` | Revisit the statement that required fewer than two stars |
| `reviewed` | `still_holds` | Keep the statement that required at least one star |

Open the printed HTML path to inspect the values and their source locations. The two `bm report verify` calls print the same report ID, first when creating the report and then when replaying it. Retain the [original rules](claim-language.md), both snapshots, the report directory and a trusted digest for an independent [replay](report-compiler-v2.md). Missing evidence produces `undetermined` in the claim check and blocks a complete report.

To share the same pair of public snapshots with an MCP client, [prepare one comparison](mcp-agent.md#prepare-one-comparison) and select your `review.claim` file. Ask the client to run `evaluate_claims` and compare the evaluation ID with the one printed by `bm claim`.

## Check your own VCF or manuscript

Start with [`bm radar`](radar.md) for a single offline scan across a manuscript, a VCF and a DESeq2 export. Use `bm watch` below to compare a locked study or an explicit feed.

Use an independently trusted feed and keep study files in controlled storage. If your team has yet to install a feed, try the [four-source sample](#check-a-four-source-observatory-release) from a checkout. The wheel includes a dated change index. Weekly updates require a separate feed.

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

Biomount also provides a local installer for a full, officially signed `observatory.zip`. This example needs Cosign 3, an independently trusted release ID and a Sigstore root. It reads an existing archive and makes no network requests. The default maximum age is 14 days. This command requires a compatible publisher archive.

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

Use Bash from a source checkout with `examples/` and `benchmarks/`. Installing the source may download build tools. To stay offline, use the verified wheel instead of the `pip install .` step or substitute `python -m biomount` for `bm`.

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

## Other entry points

Use `bm serve` to [connect an MCP client](mcp-agent.md) or `bm data` to manage inputs. Run `bm` for help. Global options come before the command, as in `bm --mode offline data check`. Existing scripts can use the [command migration guide](maintenance.md#command-migration).

## Maintain the example

The demo uses [pinned ClinVar records](../benchmarks/results/recheck-vcv-pairs.json) with provenance under [NCBI’s terms](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/). The archive includes MyGene.info attribution. Run `python examples/public-drift/build_watch_demo.py --out rebuilt.zip` to rebuild. Software and environment changes can alter snapshot and feed IDs. Review the original digests and differences before updating the pins in `watch_demo.py`.

The [packaging workflow](../.github/workflows/package.yml) builds a wheel from a source distribution, installs it offline outside the repository and checks the demo. See the [distribution guide](distribution.md) for reproducible builds and channel-specific publication requirements.
