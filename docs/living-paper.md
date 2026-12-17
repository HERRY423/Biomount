# Put verified measurements in a living paper

The [paper preprocessor](../scripts/living_paper.py) recomputes a claim graph from two public snapshots. It writes a count badge, the evaluation, both read sets and an optional manuscript with a source tooltip on each selected value. Run it before the HTML build of Quarto, MyST or Jupyter Book.

## Try the archived ClinVar comparison

Run this from the checkout with Python 3.9 or newer.

```bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
printf '%s\n' 'VCV000598618 went from {bm-cite} VCV000598618#2@baseline to {bm-cite} VCV000598618#2 review stars.' > "$work/intro.md"
python -I -S scripts/living_paper.py \
  --baseline "$work"/case/frozen/[0-9a-f]* \
  --current "$work"/case/drift/snapshots/[0-9a-f]* \
  --rules "$work/case/rules.json" --template "$work/intro.md" \
  --out "$work/review" --fail-on none
cat "$work/review/paper.md"
```

The two measurements are 1 and 2. The example reports 34 claims still true and 16 newly false. `claims.svg` shows the counts and `citations.json` records each value, status, snapshot and receipt. Keep the snapshots, rule source and evaluator version with the results. To compare a repeat run, pin the trusted evaluation with `--expect` and use a new directory.

Write `{bm-cite} hbb-id` for a single premise. Use `#2` for the second premise and `@baseline` after the index to select the earlier snapshot. Premises follow graph traversal order. The default side is current. Unknown names, ambiguous ordinals and unresolved claims stop generation. An explicit measured value from a false rule still renders with the rule status in the tooltip.

Only use slots in ordinary prose in trusted UTF-8 `.md` or `.qmd` sources up to 64 KiB. Substitution covers every marker including code examples. The script leaves surrounding text, markup and executable cells intact. It never runs a notebook or validates surrounding claims. Review templates before passing them to a renderer. HTML builds must allow inline spans for tooltips. Use the JSON ledger for renderers that strip HTML, or the [strict compiler](report-compiler-v2.md) for complete measurement coverage.

## Check a manuscript in CI

The [composite action](../.github/actions/claim-action/action.yml) needs a Bash runner and Python. This example assumes a reviewed copy of this checkout under `tools/Biomount` in the paper repository. Pin that code independently and protect its updates. Use read-only jobs without secrets. Treat the paper and all evidence as public.

```yaml
permissions:
  contents: read
jobs:
  paper:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@d23441a48e516b6c34aea4fa41551a30e30af803
        with:
          persist-credentials: false
      - uses: ./tools/Biomount/.github/actions/claim-action
        id: claims
        with:
          baseline: evidence/before
          current: evidence/after
          rules: results.claim
          template: paper.qmd
          out: paper-review
          fail-on: any
```

The action returns `evaluation_id`, `still_holds`, `now_false`, `undetermined` and `baseline_false`. Use `expect` for an independently reviewed evaluation ID. It writes outputs locally and has no upload or commit step. Display `paper-review/claims.svg` next to a reviewed build. A badge alone cannot authenticate a result.

| Gate | Nonzero exit after a valid evaluation |
| --- | --- |
| `any` (default) | Any claim failed at baseline, became false or lacks evidence |
| `false` | Failed at baseline or newly false |
| `none` | No status-based failure |

Invalid inputs and failed pins always stop the action. To find declared figures for a newly false rule, see [signed observation review](public-feeds.md).
