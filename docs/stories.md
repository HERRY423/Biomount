# Three one-minute reviews

Run each example from the same [initialized and locked study](study.md) with the checkout installed.

## Catch an unsupported edit

A writing assistant changes a number. First get two measured sentences, then try adding an unsupported p-value.

```sh
bm cite --locked biomount.lock --key .review-key > checked.txt
bm verify --grounded --locked biomount.lock --key .review-key checked.txt
printf 'p=0.01\n' >> checked.txt
bm verify --grounded --locked biomount.lock --key .review-key checked.txt
```

The second check exits 1. Review the flagged line before letting the host release the report. [How the gate works](grounded.md).

## Find the sentence that changed

```sh
bm watch --locked biomount.lock
bm trace --locked biomount.lock
```

ClinVar moved from one review star to two. Edit the sentence that said “fewer than two”. Keep the one that said “at least one”. The variant classification stayed unchanged. [Review the original record](https://www.ncbi.nlm.nih.gov/clinvar/variation/598618/).

## Send a review to a colleague

```sh
bm publish --locked biomount.lock --out handoff
bm publish --locked biomount.lock --verify handoff
```

The second command simulates the recipient. In a real handoff compare the digest received separately with `--expect-statement SHA256`. Use the same software version and send only the approved inputs listed in [the study](study.md). [Try a signed practice file](demo/README.md).
