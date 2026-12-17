"use strict";

// Only the pinned public ClinVar review-star profile is executable in this viewer.
async function replay(files, expected, decide) {
  const check = (ok, why = "Inconsistent proof") => { if (!ok) throw Error(why); };
  const hash = async bytes => Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256", bytes)),
    x => x.toString(16).padStart(2, "0")).join("");
  const names = ["statement.json", "baseline.reads.json", "current.reads.json", "claims.json",
    "dependencies.json", "ro-crate-metadata.json", "rules.json"];
  const raw = new Map();
  for (const file of files) {
    check(names.includes(file.name) && !raw.has(file.name) && file.size <= 4194304, "Unexpected file or size");
    raw.set(file.name, await file.arrayBuffer());
  }
  check(raw.size === names.length, "Select all seven JSON files");
  check(/^[0-9a-f]{64}$/.test(expected) && await hash(raw.get(names[0])) === expected, "Statement pin mismatch");
  const parse = name => JSON.parse(new TextDecoder("utf-8", {fatal:true}).decode(raw.get(name)));
  const statement = parse(names[0]), p = statement.predicate;
  check(statement._type === "https://in-toto.io/Statement/v1" &&
    statement.predicateType === "https://biomount.dev/claim/v1" && p.version === "1.0.0" &&
    p.semantics === "1.0" && statement.subject.length === 6, "Unsupported BCR");
  for (const name of names.slice(1)) {
    const subject = statement.subject.find(x => x.name === name);
    check(subject && subject.digest.sha256 === await hash(raw.get(name)), "Digest mismatch in " + name);
  }
  const graph = parse("rules.json"), proof = parse("claims.json");
  check(graph.format === "biomount.claim.v3" && proof.format === "biomount.claim-evaluation.v3" &&
    proof.redacted === false && proof.contains_sample_data === false && proof.evaluation_id === p.evaluation_id &&
    p.rules_sha256 === proof.rules_sha256 && graph.claims.length > 0 && graph.claims.length <= 4096 &&
    graph.claims.length === p.claims.length && p.claims.length === proof.claims.length);
  const sides = ["baseline", "current"], sets = sides.map(side => parse(side + ".reads.json"));
  sets.forEach((set,i) => check(set.snapshot_id === proof.snapshots[sides[i]] &&
    set.snapshot_id === p.snapshots[sides[i]] && set.contains_sample_data === false));
  const seen = new Map(), ops = ["==","!=","<","<=",">",">="];
  const star = n => Number.isInteger(n) && n >= 0 && n <= 4;
  function visit(key, depth) {
    check(depth <= 64 && Object.hasOwn(graph.nodes,key) && Object.hasOwn(proof.proof_tree,key));
    if (seen.has(key)) return seen.get(key);
    const node = graph.nodes[key], data = proof.proof_tree[key], op = data.operator;
    let values;
    if (op === "predicate") {
      check(node.field === "clinvar.review_status" && !data.reason && ops.includes(node.op) &&
        star(node.value) && JSON.stringify(data.selector) === JSON.stringify(node),
        "Use the full CLI for missing observations or other fields");
      values = sides.map((side,i) => {
        const obs = data[side], read = sets[i].reads[obs.receipt];
        check(star(obs.actual) && read.delivered > 0 && read.selection.pointer === obs.pointer &&
          read.selection.path === node.record && /^\/clinvar_variants\/rows\/\d+\/stars$/.test(obs.pointer));
        return decide(ops.indexOf(node.op), obs.actual, node.value);
      });
    } else {
      check(["not","all","any"].includes(op) && Object.keys(node).length === 1);
      const keys = op === "not" ? [node.not] : node[op];
      check(Array.isArray(keys) && keys.length && JSON.stringify(keys) === JSON.stringify(data.children));
      const children = keys.map(x => visit(x, depth + 1));
      values = sides.map((_,i) => op === "not" ? decide(8,children[0][i],0) :
        children.map(child => child[i]).reduce((a,b) => decide(op === "all" ? 6 : 7,a,b)));
    }
    sides.forEach((side,i) => check(values[i] <= 1 && data.logical[side] === !!values[i]));
    seen.set(key, values);
    return values;
  }
  const statuses = ["now_false","still_holds","undetermined","baseline_false"];
  const rows = graph.claims.map(({id,root},i) => {
    const values = visit(root,1), status = statuses[decide(9, ...values)];
    for (const row of [proof.claims[i], p.claims[i]]) check(row.id === id && row.root === root && row.status === status);
    sides.forEach((side,j) => check(proof.claims[i].logical[side] === !!values[j]));
    return {id, status};
  });
  check(seen.size === Object.keys(graph.nodes).length && seen.size === Object.keys(proof.proof_tree).length);
  for (const s of statuses) check(p.summary[s] === rows.filter(x => x.status === s).length && proof.summary[s] === p.summary[s]);
  return rows;
}

if (typeof module !== "undefined") module.exports = replay;
