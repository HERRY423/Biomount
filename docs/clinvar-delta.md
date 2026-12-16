# Compare two ClinVar indexes offline

Use a local comparison to identify changed VariationIDs on one assembly before freezing and reviewing affected projects. Install two `clinvar-variants` releases with independently verified inputs. For each release set `TSV`, `URL`, `RELEASE` and `SHA256` to the local variant summary, its public source URL, release label and expected digest. Add `--complete-release` only after confirming that the input covers every VariationID in that release.

~~~bash
biomount data install clinvar-variants --input "$TSV" --source-url "$URL" \
  --release "$RELEASE" --sha256 "$SHA256"
~~~

Set `OLD_RELEASE` and `NEW_RELEASE` to the two installed labels. Choose a fresh output directory under restricted storage.

~~~bash
biomount advisory delta --baseline "$OLD_RELEASE" --current "$NEW_RELEASE" \
  --assembly GRCh38 --out private/clinvar-delta
~~~

The comparison defaults to GRCh38 and also accepts GRCh37. It checks both source and index SHA-256 values, index formats, review star table versions and coverage declarations. If either index lacks the requested assembly, the comparison stops. The active release remains unchanged.

The command prints `manifest.json` and writes it alongside `delta.jsonl`. The manifest records assembly, release labels, input digests, coverage, counts, the SHA-256 of `delta.jsonl` and the manifest digest `delta_id`. The reader merges both sides in numeric VariationID order. Equal records contribute only to counts. Other records appear one per line in `delta.jsonl`.

| `change` | Meaning |
| --- | --- |
| `changed` | Both sides contain the ID. `changed_fields` lists differences between `before` and `after`. Missing stars remain `null`. |
| `added` or `removed` | Only one side has the ID. The other declares complete coverage and lacks the ID on every assembly. Check the source for the reason. |
| `baseline_only` or `current_only` | The ID occurs on the requested assembly on one side. The other has limited coverage or a record on another assembly. This cannot establish withdrawal. |

The comparison uses `variant_summary` records aggregated by assembly. It covers allele and position, classification, review status and stars, submitters, dates, VRS ID and optional VCV revision. Gene lists, alternate source rows for multiple locations and XML-only fields fall outside scope. A location or revision change also counts as `changed`. Review individual fields before counting reclassifications.

Keep results private. They can expose panel membership, release names and source fields. A local delta cannot be installed directly as a public advisory. To review project impact, use a [local advisory and a registered study](quickstart.md#trace-a-change-to-a-figure).

## Reproduce the synthetic benchmark

Run from the repository root. The default uses 10,000 records per release. For the second command, allow at least 1 GiB of temporary storage for 3 million records per release.

~~~bash
python -m benchmarks.clinvar_delta
python -m benchmarks.clinvar_delta --rows 3000000
~~~

The [benchmark](../benchmarks/clinvar_delta.py) creates two GRCh38 inputs in an isolated temporary directory and changes the submitter count for one ID in every 1,000. It checks each affected ID and field, the totals and the delta digest, then clears the temporary data. At 3 million rows, expect 3,000 changed and 2,997,000 unchanged records.

`delta_seconds` includes CLI parsing, source and index verification, merge and output. It excludes generation, indexing and final validation. `peak_rss_kib` reports peak resident memory of the separate comparison process on Linux and `null` elsewhere. The short synthetic rows omit real field distributions, multiple assemblies and VCV XML parsing costs.

One Linux run with Python 3.12.14 and SQLite 3.53.1 took 12.692 seconds at 3 million rows per release with peak RSS of 26,176 KiB. Counts matched expectations. The SHA-256 of `delta.jsonl` was `30706d4a260df95f563590b4a1bc060a6a8f9bababf64d25adba3e97720c546c`. Timing and memory depend on the host.
