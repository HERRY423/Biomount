# Local Python and R clients

[Bind tables or AnnData with a named session](discovery.md#capture-a-study) to keep evidence and rules together across runs.

The [0.4.0 wheel](quickstart.md#using-a-released-wheel) provides three offline entry points. They run without a mount, a daemon or an MCP client. The wheel includes Python annotations, a `py.typed` marker and the R bridge.

## Review a study

Run the bundled historical example from the repository root or an environment
with the development wheel installed.

```python
from biomount import WatchAudit, watch

audit: WatchAudit = watch(demo=True)
assert audit["summary"]["matches"] == 3
assert audit["summary"]["uncovered"] == 4
```

For your own study, first obtain [a trusted release](observatory-publishing.md).
The following example requires the columnar extra, a signed installation, its
independently reviewed head ID and the corresponding Sigstore trust root.

```python
from os import environ

result = watch(
    vcf="panel.vcf.gz", assembly="GRCh38", observatory="feed-store",
    expect=environ["RELEASE_ID"], trusted_root="trusted_root.json",
    max_age_days=14, out="review", html="review.html",
)
counts = result["summary"]
if any(counts[k] for k in ("uncovered", "unassessed_records", "unresolved_dependencies")):
    print("Review coverage gaps before interpreting any hits.")
```

Pass one positional path for format detection or choose one input explicitly.
Use `vcf=` or `manuscript=` for a file with an unusual name, `snapshot=` for a
frozen study, `project=` to freeze a project JSON locally or `name=` for a
registered subscription. For a manuscript, `claims=` and `expect_lock=` bind
the reviewed claim lock. For a snapshot or project, `rules=` accepts JSON or
a UTF-8 `.claim` file. Use `stream="NAME"` for a trusted local advisory.
With that stream and a new `out` directory, `draft=True` also writes a local
draft. The [quickstart](quickstart.md#interpret-a-result) explains the limits
of a coordinate lead and how to interpret unassessed records.

For a history already synchronized into `feed-store`, set `SINCE_MONTH` to a
month such as `2026-01` within the last twelve observation months.

```python
review = watch(
    snapshot="baseline", rules="rules.claim", observatory="feed-store",
    trusted_root="trusted_root.json", expect=environ["RELEASE_ID"],
    since=environ["SINCE_MONTH"], max_age_days=14,
)
if "observatory" in review:
    history = review["observatory"]
    print(history["observed"], len(history.get("release_ids", [])))
```

The SDK stays offline. It verifies the signatures and continuity of the
required releases before reading study contents. A missing week or too
little history stops the check. For separately pinned release directories,
use `observatory=head`, `expect=head_id`, `since="YYYY-MM"` and
`prior=[(path, release_id), ...]` ordered oldest first. An installed store
selects its own history and rejects a manual `prior`.

The return value is the complete local audit. Identifiers and labels are
sensitive. `show_local_labels=True` requires `out` and includes local labels in
the return value and any HTML as well. A demo accepts no study input.

## Evaluate and replay

Supply your own frozen snapshot paths or replace both with
`workspace="comparison"`. A workspace is replayed before evaluation. The
functions accept a path to JSON rules or a UTF-8 `.claim` source. Use new
directories for each output.

```python
from biomount import build_report, evaluate_claims

evidence = dict(baseline="baseline", current="current")
checks = evaluate_claims("rules.json", **evidence, out="evaluation")
print(checks["summary"])
evaluate_claims("rules.json", **evidence, verify="evaluation",
                expect=checks["evaluation_id"])

proof = build_report("rules.json", **evidence, out="report")
assert proof["evaluation_id"] == checks["evaluation_id"]
build_report("rules.json", **evidence, verify="report",
             expect=proof["report_id"])
```

The functions return the evaluation and proof documents in memory. Without
`out` or `verify` they do not create a proof directory. `verify` recomputes
every expected file and rejects missing, changed or extra files. The example
checks consistency across calls. For independent identity verification, supply
an expected digest from a separate trusted source. Use the CLI for signing
and for replay of signed reports.

A false predicate can be reported. An unresolved premise prevents a strict
report. The report compiler also rejects private or sample-derived comparisons.
A custom `template` is text with strict evidence slots. Supplying `narrative`
adds a separate, unverified research note. Pass the same text to replay.
Check the proof's scope before sharing. See [grounded reports](report-compiler-v2.md).

Validation errors raise exceptions. No SDK function prints the audit to
standard output or exits according to the count of findings. Inspect the
summary in your own decision logic.

## R bridge

R needs `jsonlite` and a Python environment with this version of Biomount.
From a checkout, use the path below. For an installed wheel, locate the script
with `python -c "import biomount, pathlib; print(pathlib.Path(biomount.__file__).with_name('sdk.R'))"`.
Set `BIOMOUNT_PYTHON` to the intended Python executable when needed.

```r
source("biomount/sdk.R")
audit <- biomount_watch(demo = TRUE)
stopifnot(audit$summary$matches == 3)
checks <- biomount_evaluate_claims("rules.json", baseline = "baseline", current = "current")
proof <- biomount_build_report("rules.json", baseline = "baseline", current = "current")
stopifnot(checks$evaluation_id == proof$evaluation_id)
```

Use named arguments for the SDK options. The bridge runs one local Python
process per request and sends paths and text through standard input. Replies
are R lists. The bridge rejects `NA`, `NaN` and infinite values. Keep the
workspace and temporary directories private.

For the same synchronized history, use the named Python options directly.

```r
study <- biomount_watch(
  snapshot = "baseline", rules = "rules.claim", observatory = "feed-store",
  trusted_root = "trusted_root.json", expect = Sys.getenv("RELEASE_ID"),
  since = Sys.getenv("SINCE_MONTH"), max_age_days = 14L
)
stopifnot(identical(tail(unlist(study$observatory$release_ids), 1L), Sys.getenv("RELEASE_ID")))
```

For separate directories, R accepts `prior = list(c(path, release_id), ...)`.
