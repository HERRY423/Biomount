# A five-minute claim review

To track new support and conflicting observations across releases, [start a discovery session](discovery.md).

Compare the same condition on two versions of a record. Your colleague can repeat the check with the original evidence, your rule and one trusted digest.

Install the [0.4.1 wheel](quickstart.md#using-a-released-wheel) or the current checkout with `python -m pip install .` in a new virtual environment. Start with a fresh directory. The commands below run offline and use a small public ClinVar example.

```sh
bm init study
cd study
bm lock
bm cite --locked biomount.lock --key .review-key > draft.txt
bm verify --grounded --locked biomount.lock --key .review-key draft.txt
bm claim --locked biomount.lock --out proof
bm watch --locked biomount.lock
bm trace --locked biomount.lock
bm publish --locked biomount.lock --out crate
bm publish --locked biomount.lock --verify crate
```

| Check | Expected result |
| --- | --- |
| Open `review.claim` | Two conditions on one field of ClinVar record 598618 |
| Verify the draft | All four occurrences of the record ID and measured value are bound |
| Review the results | `below_two` becomes `now_false`, while `reviewed` is `still_holds` |
| Follow a dependency | Both claims use `gene/BRAF/record.json` and the proof points to `/clinvar_variants/rows/0/stars` |
| Replay the crate | The evaluation ID matches the claim run and `replayed` is true |

Keep the random `.review-key` outside the model's reach. Run issuance and verification in a trusted host. For a document review read [the exact language supported by the checker](grounded.md). The private key file stays local. Share the crate plus the two approved snapshots, rule source and study lock. Publish writes only a new directory. Use [independent trust and signatures](bcr.md) for work across teams.

## Apply the same check to a study

Place two verified snapshot directories at `baseline/` and `current/`, then write [review.claim](claim-language.md) beside them. Use `bm lock` on the directory. The lock stores snapshot IDs, the source hash, the graph digest and ordered claim IDs. It contains no host paths or secret key. Keep each revision in its own directory.

- Verify the lock with `bm lock --check --expect SHA256`. Use an independently obtained digest. Add `--expect-lock SHA256` to a locked call for the same check.
- Check a saved evaluation with `bm verify --locked biomount.lock --verify proof`. To block CI when any claim needs attention use `bm claim --locked biomount.lock --out new-proof --fail-on any`.
- To use arbitrary paths, pass [two snapshots or a workspace](quickstart.md#test-two-conditions-on-the-same-record) instead of a study lock.
- Use a [unified v2 lock](workflows.md) to evaluate workflow rows and bind paper lines in this same command path. For a snapshot-only study, add `--paper FILE --bind CLAIM LINE REFERENCE OUTPUT` to `bm lock` to include a manuscript. Standalone legacy workflow and [paper locks](public-feeds.md) remain supported by their original commands.
- Follow a verified subscription with `bm trace --name NAME` or `bm trace --bundle DIR --expect SHA256`. See [handoff verification](verified-handoff.md).

The [scope table](scope.md) explains how to handle missing evidence and classification changes.
