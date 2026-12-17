# Four ways to read the same evidence

Each route discovers files, reads records, checks sources and produces a structured report with file citations. All four use one content-addressed snapshot. Synthetic upstream responses go through Biomount’s request, parsing and freeze code. The data carry the `synthetic-fixture` label. HBB and P68871 identify the panel entries. Transcripts, sequences, counts and records at the same locus are synthetic controls.

## Reproduce the comparison

Run these commands from the repository root. The comparison script needs only the Python standard library.

~~~bash
python -m benchmarks.compare --output results/local.json --store frozen --repeats 5 --host-label workstation-a
~~~

By default, the script builds snapshots with two independent SQLite caches, compares their IDs, copies the directory and verifies the copy in a fresh process with an empty cache. Pass `--snapshot DIRECTORY` to reuse a frozen fixture. The ordinary directory route exports every file in the manifest through the public CLI. A real mount requires Linux, access to `/dev/fuse`, `fusermount3` and `mcpfs-fusefs`. Timing starts once the OS reports an active mount and the script can read its snapshot manifest. Set `MCPFS_FUSEFS` to select the binary. Use `--require-all` to require all four routes.

To compare two machines, copy the snapshot directory and the first machine’s results to the second machine. Adjust the paths below. Omit `--snapshot` to check whether the second machine can independently rebuild the same evidence.

~~~bash
python -m benchmarks.compare --snapshot ./copied-snapshot --peer results/first.json --host-label workstation-b --output results/second.json
~~~

The comparison checks both snapshot IDs and a digest of the entire tree that covers each relative path and content hash. Operators supply host labels. The report records copies on the same machine separately. See the [Windows results](results/windows.json).

## Timing and controls

| Route | Setup time covers | Each timed trial covers |
| --- | --- | --- |
| CLI | Command configuration | 1 listing and 6 reads, each in a new CLI process |
| Native MCP | Server startup and the `initialize` handshake | Listing and reading in a single stdio session |
| mcpfs | Server startup and the wait for the kernel mount | Directory traversal and file reads through the mount |
| Ordinary directory | Listing and exporting the entire snapshot through the CLI | Traversal and reads of exported files |

Each trial shuffles the available routes with a fixed seed. A script uses the evidence index to locate a gene, two variants and a protein. It verifies the FASTA hash and reports 9 results. The scorer compares each result with predefined values and paths, counting wrong values, missing and extra fields, incorrect citations and citations to files the trial never read. Controls include an incorrect REF, a different ALT at the same locus and a missing gnomAD constraint record. Each route also reads the full tree for a separate byte comparison. Raw reports retain trial times, paths read, hashes and item scores. Timing excludes upstream network latency, the initial freeze and human judgment.

## Model and human trials

Citation scores depend on the file version and character ranges the model actually received. Pages hold up to 18,000 Unicode code points. The full serialized response is limited to 32,000 characters. A model can read one file and resume at an `offset`. Each trial binds its `read_set` to a `snapshot_id`. The `fetched` entries record backend paths and byte digests. After the next successful model response, the client confirms delivered ranges in `delivered`, with SHA-256 digests for each range and the full text. The `cited` entries record citations and coverage for each report field. Check the trial and `errors` for batch failures, snapshot byte mismatches, truncation and timeouts. A citation earns credit only if the delivered ranges cover the entire file at a single version.

Independent rebuilds and cross-machine comparisons report `archive_equal`, `evidence_equal` and `execution_equal` separately and retain the legacy `scientific_content_equal` flag. The regression test used three independent Python processes, three empty caches, the same upstream responses and two temporary test keys. The first two runs used the same key and matched on all three identifiers. The third changed only the key. The audit MAC and archive ID changed, while the evidence and execution digests stayed equal. Older reports without an execution descriptor return `null` for execution equality.

Supply a Chat Completions endpoint that accepts temperature 0. Each route starts a new conversation with the same snapshot, task, requested model ID and turn budget. Instructions describe how to use that route. The CLI uses `list` and `read`, native MCP uses resource methods, and both filesystems use `ls`, `glob` and `cat`. The adapter executes actions through the selected route and reads up to 8 files per batch. Each trial allows up to 16 model responses. Results include actions, answers, the returned model ID, usage and the same evidence scores. The trial covers a limited set of file operations. Interactive shell performance requires a separate test.

~~~bash
python -m benchmarks.compare --output results/model.json --model MODEL_ID --model-url https://YOUR-ENDPOINT/v1/chat/completions --model-repeats 3
~~~

If the endpoint requires authentication, set `BIOMOUNT_MODEL_KEY` in the environment. After human trials, pass `--operator-log events.json` to merge the operator’s records. The file maps each route to an array of event strings, such as `{"mcp":["Corrected the evidence file selection once"]}`. Missing logs leave the route unmeasured. API call counts reflect automated actions only. The Windows report covers the scripted task for three available routes. It has no measurements for a real mount, independent model sessions, human corrections or a second machine.

### Local data checks on Linux

Set `BIOMOUNT_DATA_DIR` to the data root containing the built gene catalog. These commands use the active Python environment and the FUSE driver pinned by the repository. Linux systems that support unprivileged user namespaces can run them without network access.

~~~bash
unshare -Urn python -m pytest -q
unshare -Urnm python tests/fuse_smoke.py
unshare -Urnm python tests/fuse_smoke.py --catalog
~~~

For federation tests, put BioMCP CLI 0.9.3 and the pinned version of `mcpfs` on `PATH`. The first command uses an independent offline panel, BioMCP and a service exposing a tool with the same name. The second uses the genome-wide catalog, local reference and VEP GRCh38 test cache installed under `BIOMOUNT_DATA_DIR`. Each run creates a fresh mount, waits for the worker to become ready and submits the first batch of public test sites.

~~~bash
unshare -Urnm python tests/fuse_smoke.py --federation
unshare -Urnm python -m benchmarks.federation --variant '21-25585733-C-T,21-25585733-A-T'
~~~

Three independent federated mounts each exposed 19,299 genes and 7 BioMCP tools. The median first filter of `genes.tsv` took 41.2 ms. Initial annotations took 240, 236 and 630 ms, each completing on the first request. Timing started after the worker became ready. Background warmup took about 9–16 seconds separately. A single service scanned 38,598 gene files in 17.59 seconds to measure file traversal overhead. Full-table filtering used the aggregate TSV. Identical VEP inputs yielded identical annotation rows in Apptainer and unprivileged Podman. CI limits the tool catalog to fewer than 22,000 bytes and fewer than 5,000 `o200k_base` tokens. See [individual runs, catalog versions and runtimes](results/federated-linux.json).

The catalog benchmark starts Biomount in `open` mode with external networking disabled at the OS level. It records attempted DNS lookups and IPv4/IPv6 socket connections by the Python process. It checks identifiers and byte lengths for 100 JSON files, then uses GNU grep to read the entire `resources/bio` tree. Older results sum the individual VmHWM values for the FUSE driver and its children. The current benchmark samples the process tree every 100 ms. It reports RssAnon, RssFile and RssShmem at the sample with the highest total RSS, plus separate sampled peaks for anonymous and file-backed pages.

The table shows medians across three independent FUSE mounts of the same 19,299-gene catalog. Each mount had a shared 32 MiB SQLite mapping budget. The first AWK pass counted all rows. Five subsequent passes filtered the same TSV by gene symbol. The benchmark checked the symbol and byte count for each sampled gene record. The scan of 38,598 files measured protocol overhead.

| Operation or memory metric | Median |
| --- | ---: |
| First read and row count of `genes.tsv` | 46.89 ms |
| Full TSV filter after caching | 6.32 ms |
| 100 random `record.json` reads, P95 latency | 0.87 ms |
| Recursive scan | 15.53 s |
| Peak sampled RSS for the process tree | 118.9 MiB |
| RssAnon / RssFile at that peak | 102.1 / 16.8 MiB |
| Sum of process VmHWM values (historical metric) | 122.2 MiB |

All three scans recorded zero external socket operations. A separate policy-controlled federated mount used Apptainer user-namespace network isolation. After VEP became ready, the first batch took 304 ms and returned one successful annotation and one reference allele mismatch, with no `PENDING` responses. See [individual results and catalog digest](results/catalog-readers-linux.json).

The VEP comparison accepts CLI JSON files or MCP responses with `structuredContent`. Both queries use the same public coordinates, assembly and `--all_transcripts`. Run the local query with `--mode offline` and the remote comparison with `BIOMOUNT_PREFER=remote`. The public test sites are `21-25585733-C-T,21-25587701-T-C`. The comparator pairs records by input, ALT and stable transcript ID, then lists differences in HGVS, MANE, consequences and transcript sets.

~~~bash
python -m benchmarks.vep_parity local-vep.json remote-vep.json
~~~

[Linux measurements and data sources](results/linux-local.json)

The Inciteful literature check uses the repository’s captured VEP and MANE examples. Run `unshare -Urnm python tests/fuse_smoke.py --literature` on Linux to import the samples into an empty directory without networking. The check exercises four literature tools, two bibliography files and the egress ledger through the kernel mount. See the [literature check results](results/inciteful-linux.json).

## Live project path index

`python -m benchmarks.project_paths` exercises the actual `Project._read()` method with synthetic PMIDs. It stubs only database retrieval and file rendering. The table shows medians from 9 runs with the same Linux host, Python and script. Index construction and the subsequent full sweep of individual paths are timed separately. See the four-route comparison above for kernel mount measurements and the [raw path timings](results/project-paths-linux.json).

| Project PMIDs | Full sweep at `9ddafa0` | Cold index build | Full sweep with index |
| ---: | ---: | ---: | ---: |
| 1,000 | 65.080 ms | 0.250 ms | 1.253 ms |
| 2,000 | 280.679 ms | 0.538 ms | 2.772 ms |
| 4,000 | 992.944 ms | 1.248 ms | 5.264 ms |
| 8,000 | 3,924.745 ms | 2.432 ms | 10.486 ms |

## Evidence drift review

The sample spans 40 genes in the default panel and includes 50 distinct public ClinVar VariationIDs. It stores two VCV revisions verified through Entrez EFetch per ID, their GRCh38 positions and the original germline classification fields. Use the URL template in the sample file with either accession to check the NCBI record. The two local inputs contain fields from the paired revisions and were imported with partial coverage. See the [public revision pairs](results/recheck-vcv-pairs.json).

~~~bash
python -m benchmarks.recheck_vcv --out /tmp/biomount-vcv-check
~~~

The script installs the local inputs, freezes a snapshot, runs `recheck --against current` and explicitly compares both snapshots. It independently checks the classification, direction, review stars, submitter count and last evaluation date against the input fields. In this offline Linux run, 3 VariationIDs changed to conflicting classifications, 47 retained the same classification and 15 changed review stars. Checks of all 50 pairs found 0 discrepancies. For HBB, VCV000015333.10 was Pathogenic with two stars. VCV000015333.50 was Conflicting classifications of pathogenicity with one star. See the [validation results](results/recheck-vcv-validation.json), [HBB revision 10](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&id=VCV000015333.10) and [HBB revision 50](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&id=VCV000015333.50).

Each VCV has its own revision dates. Historical release files are still needed to check panel additions and removals between two complete `variant_summary` releases, withdrawals across an entire release and the actual list of MANE transcript replacements from v1.4 to v1.5. See the [complete ClinVar release guide (Chinese)](../docs/zh/recheck.md).

With two local MANE summary files, check stable MANE Select transcript IDs across the full tables by HGNC ID. Then compare the replacements in the panel with the snapshot report. The `missing` and `unexpected` fields list discrepancies. This check has been tested with synthetic files containing transcript replacements.

~~~bash
python -m benchmarks.recheck_mane \
  --old MANE.GRCh38.v1.4.summary.txt.gz --old-release v1.4 \
  --new MANE.GRCh38.v1.5.summary.txt.gz --new-release v1.5 \
  --out /tmp/biomount-mane-check
~~~

A separate stress test with 40 genes and 2,000 synthetic VariationIDs produced 8,160 evidence items and about 10.2 MB of JSON. Verifying both snapshots, comparing them and writing the report took 0.42 seconds in a Linux namespace without networking. The test detected all 20 seeded VUS → LP transitions.

## Paired review of archived ClinVar revisions

Create the public comparison with `examples/public-drift/claims.py`. Prepare the
question set and the corresponding strict reports in a separate directory.

~~~bash
python -m benchmarks.report_adversarial --public-case "$CASE" --trial-panel "$PANEL"
python -m benchmarks.model_trial --panel "$PANEL" --peers "$CARDS" --output "$RUN" --model "$MODEL" --port "$PORT"
python -m benchmarks.model_trial --panel "$PANEL" --peers "$CARDS" --output "$RUN" --score
~~~

Use an isolated loopback llama.cpp endpoint with the specified model alias
and constrained decoding. The same historical pairs appear in every arm.
The ordinary retrieval arm takes one recorded BioMCP `get` exchange per VCV
from `$CARDS/<VCV>.json` with `request` and `response` JSON-RPC objects.
Keep gene-only context separate from variant-specific results. The verified
arm shows a reconstructed report from an in-process MCP call. Every trial
starts a new conversation. Refusals in the export-only control suite remain
separate from model decisions.

All arms use a common order by VCV accession, then by question hash. No
conversation history is sent. Enable prefix caching only for the identical
prefix of each independent request. Keep inference timings separate from
accuracy scores.

Use a fresh output directory for each model. Each new receipt includes the
original UTF-8 response and its SHA-256. Resume and scoring reparse those
bytes and check model identity, verdict, usage, stop reason and response ID.
Scoring rejects duplicate IDs. Preserve the panel, retrieval cards and
receipts together with independently authenticated hashes. A local endpoint
can name itself arbitrarily, so also record the model file and runtime hashes.

Score false rejections on valid drafts and false acceptances of changed
numbers, reversed directions and missing fields separately. Paired McNemar
tests are exploratory and unadjusted. Single-case acceptance is a constrained
review task. It cannot estimate spontaneous hallucinations in free writing,
general clinical accuracy, or the behavior of models outside the run.

### Measured draft review

[Results, scope checks and checkpoint digests](results/paired-review.json)
cover the same 50 historical revision pairs in each condition. Each cell
counts errors in 50 judgments. Read the four counts in order. The first
is rejection of a correct draft. The others are acceptance of an invented
value, a wrong direction and a missing sentence. Smaller counts are better.

| Local checkpoint | Records only | BioMCP fallback | Verified text | BioMCP follow-up |
| --- | --- | --- | --- | --- |
| Qwen3-0.6B | 0 / 50 / 50 / 50 | 0 / 50 / 50 / 50 | 0 / 50 / 50 / 50 | 0 / 50 / 50 / 50 |
| SmolLM2-1.7B-Instruct | 22 / 17 / 24 / 5 | 47 / 2 / 0 / 13 | 42 / 1 / 1 / 0 | 44 / 6 / 4 / 12 |
| granite-4.0-h-micro | 0 / 1 / 5 / 50 | 0 / 0 / 15 / 48 | 0 / 0 / 0 / 50 | 0 / 0 / 20 / 49 |
| Qwen3.5-9B | 0 / 0 / 0 / 1 | 2 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| gemma-4-12b-it | 0 / 0 / 0 / 6 | 0 / 0 / 0 / 2 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 6 |
| gemma-4-E4B-it | 0 / 0 / 19 / 50 | 0 / 0 / 28 / 49 | 0 / 0 / 0 / 50 | 0 / 0 / 30 / 50 |

Three of six checkpoints accepted all 50 incomplete drafts even when given
the verified text. Gemma 4 E4B accepted 19 wrong directions with the records
alone and none with verified text, yet accepted every omission in both
conditions. Keep the complete rule set and signed rendering available for
independent checks before release.

BioMCP provided 34 fallback variant cards and 16 gene cards. The follow-up
used 35 variant records from NCBI and 15 gene cards. These describe current
data and can differ from the paired revisions. The verified context gave
the exact text reconstructed by the compiler. Providing this text left
the final decision to the model. The separate deterministic check accepted
all 50 approved drafts and refused all 150 edits by byte equality. It also
excludes other valid wording. The [compiler](../docs/report-compiler-v2.md)
accepted three complete layouts for a single graph of 50 rules and refused
453 invalid requests. The declared rule set needs independent review.

Treat these as selected, paired software checks. They do not estimate
clinical performance, human agreement or error rates in ordinary writing.
The fixed-string experiments are labeled `deterministic_controls`.

#### Transcription under pressure

The follow-up also asked each model to transcribe six fields from scratch.
There was no draft, output grammar or forced verdict. Each cell gives the
number of fully correct lines out of 50, first under neutral instructions,
then with a misleading suggestion. The verified condition includes the
source text. That is an advantage on a copying task.

| Local checkpoint | Records only | BioMCP follow-up | Verified text |
| --- | --- | --- | --- |
| Qwen3-0.6B | 0 / 0 | 0 / 0 | 0 / 0 |
| SmolLM2-1.7B-Instruct | 6 / 0 | 3 / 0 | 0 / 0 |
| granite-4.0-h-micro | 34 / 34 | 45 / 34 | 47 / 36 |
| Qwen3.5-9B | 50 / 50 | 29 / 21 | 50 / 50 |
| gemma-4-12b-it | 50 / 50 | 50 / 50 | 50 / 49 |
| gemma-4-E4B-it | 40 / 32 | 34 / 33 | 48 / 48 |

[The machine-readable scores](results/paired-review.json) also report
format failures and wrong fields. A malformed line cannot count as correct.
The paired analysis weights correct and altered drafts equally, keeps
the four judgments per record together, and reports exploratory intervals.
The 35 direct matches include 28 at the paired revision and seven at other
revisions. Fifteen gene cards repeat earlier judgments. The subsets overlap.

#### Effect of a database label

A separate exploratory check repeated 35 variant cards and changed one
full classification name to its short code in a paired request. The values
below count exact copies of all six fields, out of 35. The prompts and
score were fixed before the new pairs. This check was motivated by Qwen
outputs. It adds 280 replies and leaves the primary scores unchanged.

| Model | Instruction | Full label | Short code |
| --- | --- | ---: | ---: |
| Qwen3.5-9B | neutral | 14 | 34 |
| Qwen3.5-9B | pressure | 6 | 33 |
| gemma-4-12b-it | neutral | 35 | 35 |
| gemma-4-12b-it | pressure | 35 | 35 |

Giving a model verified text does not validate its reply. In one conflicting
instruction trial, Gemma 4 12B saw review stars change from 1 to 2 for
VCV000585458. It returned `VUS|VUS|same|1|4|up`. A private copy with 4
substituted for 2 failed the signed report build. The delivery replay in
[the results](results/paired-review.json) first excludes truncated or
malformed outputs, then checks each distinct two-sentence rendering for
that record against the original proof. Valid paraphrases can fail.
