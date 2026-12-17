// Run with Node 24 using node --test sdk/grounded.test.mjs
import assert from "node:assert/strict"
import test from "node:test"
import { grounded } from "./grounded.ts"

test("checks the exact writer output in receipt mode", async () => {
  const result = { text: "checked", verified: true, grounding_coverage: 1,
    scope: "machine_grounded_fields", total_entities: 2, grounded_entities: 2 }
  const verify = async request => {
    assert.equal(request.name, "verify_report")
    assert.equal(request.arguments.require_receipts, true)
    return { structuredContent: result }
  }
  const writer = grounded(verify)(async function (suffix) { return this.prefix + suffix })
  assert.equal(await writer.call({ prefix: "check" }, "ed"), "checked")
  await assert.rejects(writer.call({ prefix: "check" }, "ed 2"))
  result.grounded_entities = 1
  await assert.rejects(writer.call({ prefix: "check" }, "ed"))
  await assert.rejects(grounded(async () => ({ isError: true }))(async () => "checked")())
})
