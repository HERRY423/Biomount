# Stable interchange formats

A study carries three versioned documents. Keep the exact original bytes for a signed replay. A digest of one representation never authenticates a reserialization.

| Contract | Version | Independent validation | Full validation |
| --- | --- | --- | --- |
| [Study lock](../schemas/lock-v1.schema.json) | 1.0.0 | Fixed keys, SHA-256 syntax and ordered claim IDs | `bm lock --check --expect SHA256` checks both manifests, every member, the source and the resolved graph |
| [Rule graph](../schemas/claim-v3.schema.json) | 3.0.0 | Structural shape and references | [Graph evaluation](claims-v3.md) checks reachability, types, bounds, cycles, receipts and missing evidence |
| [BCR statement](../schemas/bcr-v1.schema.json) | 1.0.0 | in-toto subject and predicate structure | [BCR replay](bcr.md) verifies original inputs, regenerated subjects and an independently selected trust policy |

Breaking field, unit, identity or truth changes require a new major contract. Minor releases may add optional capabilities with explicit negotiation. Keep strict readers for existing encodings. Patch releases clarify the contract or correct bugs. Every persisted graph or receipt needs a migration fixture and a negative test before a major change. Legacy consumers must reject unsupported majors. The three schemas are local contracts pending external review and registration.

The package version and contract versions move independently. Reproduce a receipt with the same build and kernel. RO-Crate records the package version too. A development build labeled 0.3.0 differs from the published release. Keep the wheel and its SHA-256 together with the trusted statement digest. Migrating flat JSON into a graph can merge identical conditions and change evaluation IDs. Retain the old rules, signed bytes and runtime to repeat an earlier review.

## What belongs in the core

New code must improve citation, verification, change review or handoff. Keep engine execution in upstream analysis tools. Prefer [workflow output bindings](workflows.md) and [locally tested rule packs](claim-packs.md). The current [release freeze](maintenance.md) still covers native statistical parity, spatial engines, KVM and PyO3. Review-only code never needs those backends. The optional Linux filesystem is built separately from 42 tracked paths including seven integrated fixes. Replacing it requires upstream support for the [local runtime changes](../rust/mcpfs/UPSTREAM.md) and a passing transport, deadline and mount comparison.
