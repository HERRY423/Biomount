// Stage 3 async method decorator or direct function wrapper.
// Supply an authenticated MCP client's bound callTool method from trusted host code.
type Verify = (request: {
  name: "verify_report"
  arguments: { template: string; require_receipts: true }
}) => Promise<{ isError?: boolean; structuredContent?: unknown }>

export function grounded(verify: Verify) {
  return function <This, Args extends unknown[]>(
    produce: (this: This, ...args: Args) => Promise<string>,
    _context?: ClassMethodDecoratorContext,
  ) {
    return async function (this: This, ...args: Args): Promise<string> {
      const text = await produce.apply(this, args)
      if (typeof text !== "string") throw new Error("Expected receipt text")
      const result = await verify({ name: "verify_report", arguments: { template: text, require_receipts: true } })
      const proof = result.structuredContent as Record<string, unknown> | undefined
      if (result.isError || !proof || proof.verified !== true || proof.text !== text ||
          proof.grounding_coverage !== 1 || proof.scope !== "machine_grounded_fields" ||
          !Number.isSafeInteger(proof.total_entities) || Number(proof.total_entities) <= 0 ||
          proof.total_entities !== proof.grounded_entities) {
        throw new Error("Unverified report")
      }
      return text
    }
  }
}
