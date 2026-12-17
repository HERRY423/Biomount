# Contribute to Biomount

Start with one research statement, the field it depends on and the change a reviewer should see. Small fixes, examples of missing evidence and corrections to public source records are welcome. Use the [security policy](SECURITY.md) for sensitive reports and follow the [code of conduct](CODE_OF_CONDUCT.md).

## Reproduce a change

From a checkout with Python 3.9 or newer, run these commands in a fresh virtual environment. Installation can access a package index. The exercise runs locally.

```sh
python -m pip install -e . pytest jsonschema
python -m biomount watch --demo --text
python -m pytest -q tests/test_report.py tests/test_claim_packs.py
```

Expect three matching field changes and four uncovered fields. For a new behavior, include a passing case and a refusal, missing observation or invalidated claim. Run the affected tests and report any skipped optional backends. See the [full checks](.github/workflows/egress.yml) and [release guardrails](docs/maintenance.md).

For changes to biological readers, register unmodified public input, license and digest in [the upstream manifest](tests/upstream/sources.tsv). Exercise the bytes with the `upstream` fixture. Before committing run `python scripts/check_surface.py --write` and `python scripts/check_surface.py --base HEAD --test-samples`. Review the generated inventory and include it with your change.

## Propose a Claim Pack

1. Open a pack proposal with a public source, usage rights, two distinct snapshot IDs, expected outcomes and a willing maintainer. Exclude patient records and credentials.
2. Follow the [review-stars example](packs/clinvar/review-stars/1.0.0.json). Place the data-only v3 graph, field contract, maintainer handles and replay case at `packs/OWNER/NAME/VERSION.json`. Update [the registry](packs/registry.json) with the version and SHA-256 of those exact bytes. Keep older files intact.
3. Run `python -m biomount pack lint clinvar/review-stars` with your pack name. For another public pair add `--fixture DIR` with `baseline/` and `current/`. Keep the determinate replay case in the pack and test incomplete evidence separately. Include commands and results in the PR.
4. Ask for source and rule review under [governance](GOVERNANCE.md). A first contribution can add a missing-evidence regression to an existing pack.

Describe the effect on existing receipts, the exact revision tested and any migration. Check that your diff contains no local keys, private data, restricted records or machine paths.
