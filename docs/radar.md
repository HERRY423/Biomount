# Which lines need another look?

A bibliography cites a retracted article. A variant has moved from pathogenic to uncertain. A gene symbol points to a previous name. One local command puts the line numbers, before and after values and public source links in the same review.

```sh
python -m biomount radar --demo
```

Run this from the checkout with Python 3.9 or later. With the [0.5.0 wheel](quickstart.md#using-a-released-wheel) installed, use `bm radar --demo`. The 0.4.0 release predates this command. For an already downloaded, verified candidate wheel, `uvx --offline --no-cache --from ./biomount-0.4.1-py3-none-any.whl biomount radar --demo` runs it without a package index.

Start with the three priority findings. Follow the [notice for the cited work](https://doi.org/10.1002/jcp.24594), compare [VCV000004645](https://www.ncbi.nlm.nih.gov/clinvar/variation/4645/) across the two releases and inspect the conflicting classifications of [VCV000021487](https://www.ncbi.nlm.nih.gov/clinvar/variation/21487/). The live web pages may have changed again.

The demo also checks an unmodified nf-core test export. All 960 observed adjusted probabilities pass the precision-aware check. For the 22 missing pairs, the bundled [DESeq2 comparisons](claim-packs.md#tell-cook-filtering-from-independent-filtering) show exactly which filter mattered. The first has Cook distance 33.16 against a cutoff of 18. With the Cook cutoff disabled its raw p-value reappears. The standalone results table contains no such explanation.

## Scan your own files

```sh
bm radar paper.bib cohort.vcf deseq2.tsv
bm radar paper.bib cohort.vcf deseq2.tsv --diagnostics diagnostics.tsv
bm radar paper.bib cohort.vcf deseq2.tsv --clinvar-from 2026-11 --out review.json
bm radar paper.bib cohort.vcf deseq2.tsv --clinvar-from 2026-11 --check review.json
```

Use one or more local files. File numbers follow command-line order. Reuse the same order, options, backend and catalog to verify the receipt. The receipt contains identifiers and local line references. Protect it like the inputs. Keep an independently reviewed copy if you need to detect someone replacing both input and receipt.

| File | What to check |
| --- | --- |
| `.bib`, `.md`, `.qmd`, `.txt` | Original DOI or PMID, VCV, HGNC ID, past symbol, versioned transcript or `CIViC:EID12652`. Write `gene:SEPT9` to mark a symbol explicitly. Unmarked uppercase words can be ambiguous. BibTeX keys and comments are ignored. |
| `.vcf` or `.vcf.gz` | A matching declared assembly, chromosome, position, REF and literal ALT. Use `--assembly GRCh38` or `--assembly GRCh37` only after checking the build. The scanner keeps separate counts for unknown builds, unsupported alleles and sites outside the change index. Genotypes do not enter the lookup. |
| `.tsv` or `.csv` | DESeq2 `pvalue`, `padj` and a unique gene column. See [the RNA review](claim-packs.md) for accepted headers, exclusion flags, a complete family inventory and sample metadata. |

When a site matches, check the identity flags before interpreting a shift. An
explicit row ID, a VCV accession, a numeric `VariationID`, a different
`ALLELEID` or a contradictory simple genomic HGVS substitution can trigger
`identity_mismatch`. The two numeric identifiers have different meanings.
The scanner uses `Number=A` to assign values to each ALT and `Number=R`
to skip the leading reference value. A missing declaration on multiple ALTs,
an inconsistent value count or conflicting candidate IDs can instead leave
`identity_unresolved`. An explicit dot supplies no additional constraint.
See `identity_fields` for the source of the problem. The original catalog
event stays in `reported_kind`. Shifted indels need separate normalization.
See the [paired allele checks](observatory-weekly.md#can-the-same-position-point-to-a-different-allele)
for worked examples with missing and reversed identifiers.

By default the first ten findings include examples from different files and categories. Increase `--limit` up to 100000 to see more. In `--json`, `counts` counts findings at distinct lines within a file, `unique_records` deduplicates public record IDs by category across files and `omitted` counts additional findings. Two aliases of the same event on one line produce one finding. For continuous integration, `--fail-on urgent` returns 1 for a broad band shift, new conflict, retraction, temporary removal, mixed notice history, uncertain notice direction or identity mismatch. `--fail-on any` returns 1 for any finding. Invalid inputs or a failed verification return 2. The ordinary success code is 0.

## Know which releases were checked

The bundled catalog was compiled on 2026-12-18 with **514,534 lookup keys in 503 blocks**. The [main inputs](../scripts/radar_sources.json) and [publisher supplement](../scripts/publisher_updates.py) have separate observation dates. The catalog is frozen until you install another one.

| Source | Coverage in this build |
| --- | --- |
| ClinVar | December 2020 to December 2026 by default, or November to December 2026 with `--clinvar-from 2026-11`. The two windows contain 114,212 and 939 distinct changed VCVs. Counts in the manifest include both genome builds. |
| Crossref Retraction Watch | 69,396 indexable notices in the 2026-12-11 snapshot, associated with original works. Reinstatements and mixed histories get separate actions. |
| Crossref publisher updates | 6,723 additional links from 5,643 notices and 56 pairs for direction review, captured on 2026-12-18. Of 2,399 added [PMC identifier](https://ftp.ncbi.nlm.nih.gov/pub/pmc/PMC-ids.csv.gz) lookups, 21 lead to direction review. |
| HGNC | 22,677 historical symbol or withdrawal records. Current symbols take precedence. Check ambiguous mappings by stable ID. |
| MANE | 19,312 Select records across releases 1.4 and 1.5. Check accession versions against the recorded pair. |
| CIViC | 59 changes to selected fields of accepted evidence items between the November and December 2026 exports. A publication can link several items. |

For the bundled ClinVar comparison both sides must agree on AlleleID, VariationID, HGNC assignment, build and exact location. This covers primary chromosomes and literal 1–200 base alleles. Different left alignments or genome builds require prior normalization. The scanner groups likely and definitive labels in the same broad band, suppresses wording changes within it and separates new conflicts from continuing conflicts. A change in classification availability gets its own category. Compare the actual condition and submissions before interpreting an aggregate change. An unmatched site may be unchanged, newly observed, absent or outside coverage.

For recovery of support in your own locked claims, see the [discovery workflow](discovery.md). For a recurring dependency on a citation, see [paper/live-shield](claim-packs.md). To give an agent the checked summary, [mount a screen over local stdio](mcp-agent.md#read-a-fixed-local-screen).

### Follow a citation to its notice

Keep both identifiers when you have them. In March and November 2026 PubMed records, the current catalog found a retraction cue for 596 of 1,025 linked pairs using the original PMID alone. With both identifiers available it found 690 and pointed to the same notice DOI as PubMed for 674. The Watch export alone identified 204 exact pairs. See the [paired checks](bioclaimbench-v2.md#check-a-cited-work-against-pubmed) for the control groups, misses and test order.

In the JSON review, a numeric notice ID comes from Retraction Watch. An `origin` of `crossref-publisher` marks an explicit publisher link. A `via` of `pmc-identifiers` also records the exact original DOI and PMID. The mapping requires both directions to be unique and rejects a conflicting assignment in the Watch snapshot. It supplies identifiers only. The publisher supplies the update type. One notice can cover many originals. On the same line it counts once.

For `notice_direction`, compare `review_url` and `related_url` before assigning either role. The same relation is discoverable from both DOIs. For example, the [journal notice](https://www.aeurologia.com/EN/10.56434/j.arch.esp.urol.20267905.83) is the target of the [original article’s Crossref update](https://api.crossref.org/works/10.56434/j.arch.esp.urol.20267903.59). Reading the update as an ordinary directed retraction would mark the notice itself. This check retains the deposited pair for review and leaves its status open.

For `temporary_removal`, check the publisher’s timeline. Watch can classify a [temporarily removed article](https://doi.org/10.1016/j.ophtha.2026.01.001) as a retraction and state the qualification in a separate reason field. The scanner keeps the source category in `reported_kind`, issues an urgent review and preserves any separate reinstatement. The manifest lists only the affected record IDs. An older catalog lacking this field cannot make the distinction.

If a cited PMID resolves to the notice itself, look up the original DOI. For example, Watch record 72205 lists [PMID 41730980](https://pubmed.ncbi.nlm.nih.gov/41730980/) for both works. The linked article is [PMID 25644821](https://pubmed.ncbi.nlm.nih.gov/25644821/). The frozen release still follows the deposited PMID. Confirm the affected article before updating a bibliography.

Read the linked notice before deciding whether a cited claim still holds. Open both entries when the result says `notice_history`. When a work and a notice share a DOI, the DOI alone can take you to a correction page or to a related article. Check which paper the notice names. Absence of a match is inconclusive for recent notices and papers without a matching identifier.

Use the [offline shared-ID review](bioclaimbench-v2.md#resolve-a-shared-article-and-notice-id)
to look up either the notice or the original, including a PMID missing
from the deposited Watch row. Its separate results preserve the original
review and list the source of each proposed match.

## Check a different catalog

```sh
bm radar notes.qmd --shards ./catalog --expect "$REVIEWED_SHA256" --max-age-days 14
```

Obtain the SHA-256 of `radar.json` independently. A local catalog contains the manifest, `radar.idx` and `radar.blocks`. An attached `radar.sigstore.json` is always verified, even with a digest. A detached signature can be given with `--signature`. Verification uses `cosign` offline, the pinned Sigstore root and the Observatory workflow identity. A reviewed root can be supplied with `--trusted-root`. The age check uses the catalog observation date. Check individual source dates separately.

The bundled catalog uses the standard-library `bz2` reader. Older gzip catalogs and the multi-month example also use the standard library. For Parquet blocks install `python -m pip install '.[columnar]'` from the checkout. The reader authenticates the manifest, checks the full index digest and ordering, then verifies the digest of each addressed block before decoding. The 64-bit index groups nearby substitutions and numeric accessions in the bundled layout. Other keys use a SHA-256 prefix. Older gzip and Parquet catalogs use SHA-256 prefixes for all keys. A candidate always needs an exact full-key match. Large cohorts also use a 2 MiB in-memory prefix filter. The optional Rust lookup borrows the verified memory mapping. The host first copies the index into a private mapping so a changing external file cannot invalidate the native pointer. Treat the library as executable code.

```sh
rustc --edition=2021 --crate-type cdylib -O rust/claim-engine/src/lib.rs -o radar.so
bm radar cohort.vcf --native ./radar.so
```

For large sites-only VCFs, the optional batch library shares the same search code. Its separate Cargo build uses a locked RustCrypto SHA-256 dependency. The first build may download crates. The default scanner and standalone kernel still work offline without this build.

```sh
cargo build --locked --release --manifest-path rust/claim-engine/sites/Cargo.toml
bm radar cohort.vcf.gz --native rust/claim-engine/sites/target/release/libbiomount_radar.so
```

The command uses Linux paths and the default Cargo target directory. Each batch borrows a 256 KiB input buffer and the verified index. Rust skips a simple biallelic row only after ruling out all possible matches. Python checks the full keys of retained candidates. The input digest covers every decoded byte. The reader creates a verified local snapshot before mapping the index, so the whole process still involves copying.

For a numeric ClinVar-style record with one literal ALT, the filter also checks the original allele ID and any simple genomic HGVS key. A matching site still reaches Python for the variation ID check. Unknown INFO fields, duplicate tags, ambiguous aliases, CSQ, ANN and multiple ALTs stay on the regular path. Files with samples or without an established assembly use that path throughout.

Compare the [million unannotated sites](bioclaimbench-v2.md#check-one-million-public-sites) and the [four complete, annotated weekly files](observatory-weekly.md#look-for-transitions-that-the-xml-workflow-might-have-missed). They exercise different parts of the reader.

For a **published** observation carrying signed range assets, `bm --mode open radar paper.bib --public "$OBSERVATION_DATE" --allow-remote-ranges` fetches the dated manifest and proof, verifies the publisher and scope, downloads the index, then requests selected byte ranges. Verify that the release exists first. The checkout includes a local candidate and publication tooling. No public observation is needed for the demo. Range requests can reveal access patterns to the hosting service. A broad query can touch most blocks. The client rejects whole-file responses to a range request and keeps at most 16 MiB of verified remote blocks for reuse in a scan. Use the local catalog for sensitive queries.

## Follow a site across months

An unchanged endpoint can hide a dispute. [VCV000001333](https://www.ncbi.nlm.nih.gov/clinvar/variation/1333/) had the same aggregate label in April and December 2026. The archived tables show conflicting classifications from July through October. Use a local monthly catalog to see this history in a single pass.

```sh
bm radar cohort.vcf --shards history --expect "$MANIFEST_SHA256" --out history.json
```

The monthly catalog accepts exact GRCh37 and GRCh38 sites. A VCV alone cannot select the build. Each finding carries a `history` array of month and label pairs. Read these cases separately.

| Finding | Review |
| --- | --- |
| `intermediate_change` | Matching endpoint bands hide an intervening band shift, conflict or resolution. Review the intervening submissions. |
| `history_gap` | Stop at the first missing, ambiguous, relabelled beyond the vocabulary or identity-mismatched record. The final null marks that month. Check the `gap` reason before resuming a comparison. |
| `tier_shift`, `new_conflict` or `conflict_to_tier` | All months are comparable. Follow the full sequence of labels leading to the endpoint change. |

To build the optional catalog, stage the nine [pinned public tables](../benchmarks/bioclaimbench/monthly_sources.json) under their original filenames in `downloads`. From the checkout run the following command once. Retain its reviewed manifest digest. Subsequent scans only need the three catalog files.

```sh
python -m scripts.radar_history downloads benchmarks/bioclaimbench/monthly_sources.json history
```

The compiler starts with unique literal alleles on primary chromosomes in the first month. It follows the same position, REF, ALT, AlleleID, VariationID and gene assignment through subsequent releases, within a restricted vocabulary for benign, uncertain, pathogenic and conflict. Records missing from the baseline or outside that scope cannot establish a trajectory. This separate catalog is for longitudinal VCF review. Use the bundled five-source catalog for the usual mixed-file scan. See the [independent replay](bioclaimbench-v2.md#compare-nine-consecutive-releases).

## How often does the three-file command finish in five seconds?

A fresh offline `uvx` launch using the local 0.4.1 candidate wheel finished in **1.15 s at the median** and 1.49 s at the 95th percentile. All 60 runs finished in under five seconds. With the package already installed, the median was 0.84 s. These tests finish when the command has returned the complete text output.

The transfer cost matters. The [startup test](../benchmarks/radar_startup.py) uses a bibliography with one article and two past gene symbols, 1,059 variant queries and 982 result rows. Every run must produce the same first page. Its 261 findings include 140 priority reviews, and its 22 missing p-value pairs lack diagnostics. The short demo supplies those diagnostics separately.

In the first download test the 10,501,287-byte wheel finished under five seconds on 60/60 attempts at 50 Mbit/s, 54/60 at 25 and 0/60 at 20. The follow-up [paired comparison](../benchmarks/radar_crossover.py) alternated that wheel with an 8,266,919-byte local experiment in 60 rounds per rate. Each went first 30 times. Each run used an empty tool home and a loopback index. Each of the three responses waited 100 ms before headers. The table gives the new paired results, including the new baseline.

| Rate | Reference under 5 s | Experiment under 5 s | Reference P95 | Experiment P95 | Median paired time saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uncapped | 60/60 | 60/60 | 2.08 s | 1.61 s | 0.33 s |
| 25 Mbit/s | 34/60 | 60/60 | 5.26 s | 4.17 s | 1.02 s |
| 20 Mbit/s | 0/60 | 58/60 | 6.12 s | 4.92 s | 1.17 s |
| 16 Mbit/s | 0/60 | 0/60 | 7.27 s | 5.78 s | 1.42 s |

These are observations on one shared Linux host with Python and uv installed. Host load and the OS file cache can affect results. The index is local. DNS, public package distribution, TLS and Python installation still need separate measurements. For a slow connection, keep a verified local wheel or install it once.

### Reproduce the experimental layout

The [layout experiment](../benchmarks/radar_columns/build_columns.py) works only on the exact reviewed sdist and wheel. It stages a source copy in a temporary directory and leaves the default package unchanged. The [reader change](../benchmarks/radar_columns/reader.patch) is limited to the bundled catalog. Do not use this profile for signed weekly assets.

In 324 homogeneous pages the experiment stores integer fields in columns, reuses a local dictionary of label and gene combinations, and recovers the exact site or accession from its ordered index value. The other 179 pages keep the original compressed bytes. The index groups equal byte positions for compression in the wheel. The reader verifies the stored digest, reassembles the original ordered index in memory and checks its ordering before calling Python or Rust. The full [comparison](../benchmarks/radar_columns/review_columns.py) found the same 514,534 keys, 519,701 event entries and original index bytes, including sparse lookups on every page.

The first experimental build produced the correct three-file screen but rejected its bundled paper control. The receipt records the manifest, codec and total bytes. All three changed. After comparing all other fields, the second build pinned the reviewed replacement receipt. Both the original archive and the new trial reject receipts from the other layout. The table reports the second build. In the earlier trial the 20 Mbit/s figures were 0/60 and 59/60. Those 480 launches are separate.

Run the following from the checkout. Use Python 3.12, Git and the offline build dependencies. The recorded build used build 1.6.1, setuptools 84.2.1, wheel 0.48.0 and zlib 1.3.2. The benchmark used the [candidate source](https://github.com/HERRY423/Biomount/tree/2b75340b3e7ac310c6bfc579bd266ff0e76f2de0) before the README download links were updated. Use a full Git checkout that includes this commit. The released wheel has different package metadata. To reproduce the original bytes, build from the exported candidate with the [release toolchain](distribution.md). Compare the two input hashes with the reviewed constants in the layout experiment. Review the plan before allowing either trusted wheel to run.

~~~sh
mkdir candidate
git archive 2b75340b3e7ac310c6bfc579bd266ff0e76f2de0 | tar -x -C candidate
python candidate/scripts/distribution.py build --version 0.4.1 --out reference
python -I -B benchmarks/radar_columns/build_columns.py reference/dist trial
python -m benchmarks.radar_crossover reference/dist/*.whl trial/*.whl benchmarks/radar_columns/first-screen.txt --plan
~~~

Both wheels must reproduce the [reviewed first page](../benchmarks/radar_columns/first-screen.txt) byte for byte. Replace `--plan` with `--expect "$PLAN_SHA256" --run measurements.jsonl` to record a new trial. Use `--expect "$PLAN_SHA256" --regrade measurements.jsonl` to check the schedule, transfers, timings and results without launching either package. The reader patch and local version are experimental. The 0.4.1 release candidate keeps the original catalog.

## Rebuild and measure

- Stage the ten matching public files under the names in the source manifest. From the checkout, run `python -m scripts.radar_inputs downloads rebuilt --codec bz2`. The compiler checks the source digests, sorts by the selected index layout, rejects collisions and replays every block. Use `--codec parquet` with the columnar extra for the external build or `--codec gzip` to reproduce the older layout.
- Three checked-in projections supplement catalogs dated 2026-12-18 or later. [Publisher links](../scripts/publisher_updates.py), [heading markers](../scripts/publisher_directions.py) and [PMC ID matches](../scripts/pmc_identifiers.py) each have a pinned digest. The offline compiler reads only these projections. To audit the sources, the explicit commands `python -m scripts.publisher_updates new.jsonl.gz` and `python -m scripts.publisher_directions new.tsv.gz` query public Crossref metadata. For the original NCBI archive use `python -m scripts.pmc_identifiers PMC-ids.csv.gz`. A later response can differ. Review changes to the whole source set before updating any pin.
- The [weekly candidate job](../.github/workflows/observatory.yml) builds a separate Parquet catalog from a verified Observatory change set and two CIViC releases. The [publication job](../.github/workflows/publish-observatory.yml) can rebuild and sign it with an independently reviewed manifest digest. [Weekly review](observatory-weekly.md) explains full release requirements.
- Run `python -m benchmarks.radar_startup /path/to/reviewed.whl --repeats 11 --index-mbps 0 50 25` with `uv` and `uvx` installed. The test alternates a fresh offline environment with a preinstalled command, checks the same three files each time and requires identical JSON. The last option also runs `uvx biomount radar paper.bib cohort.vcf deseq2.tsv --json` against an isolated loopback index at each rate in Mbit/s (0 means uncapped). Each installation has a new cache and must transfer the complete wheel. Timings include process startup. The OS file cache may be warm and the test excludes public network latency.
- To test the first page a reader sees, use `python -m benchmarks.radar_startup /path/to/reviewed.whl --text --repeats 60 --index-mbps 0 50 25 20 --index-delay-ms 100`. The index runs the exact three-file command with a new tool home and cache each time. Each response waits 100 ms before headers, then streams its body at the selected decimal Mbit/s (0 is uncapped). The timer stops once the command finishes. The check requires the three input locations, coverage, exact counts and a notice link. Inspect `under_five_seconds` and the nearest-rank `p95_ns` for each condition. DNS, TLS and interpreter downloads need separate measurement.
- Add `--server /path/to/server.json` to the startup command to check a separately installed, version-pinned `uvx` stdio server using a one-wheel loopback index. The probe checks initialization, both tool schemas and read-only annotations, then discovers and runs the built-in HBB lookup. It never contacts the MCP Registry.
- [BioClaimBench 2.0](bioclaimbench-v2.md) includes the monthly coordinate-only comparison and retrospective notice replay.
