"use strict";

// OpenSSH SSHSIG v1, Ed25519. Trust only the external key and principal.
async function checkSigner(blob, trust, principal, pin, check) {
  const enc = new TextEncoder(), ascii = b => new TextDecoder("utf-8", {fatal:true}).decode(b);
  const decode = s => Uint8Array.from(atob(s), c => c.charCodeAt(0));
  const concat = (...parts) => Uint8Array.from(parts.flatMap(p => Array.from(p)));
  const field = b => concat([b.length>>>24,b.length>>>16,b.length>>>8,b.length], b);
  function reader(buf) {
    let i = 0;
    const take = n => {check(n <= buf.length-i); i += n; return buf.slice(i-n,i);};
    const uint = () => new DataView(take(4).buffer).getUint32(0);
    return {take, uint, read: () => take(uint()), done: () => check(i === buf.length)};
  }
  check(trust.identity === principal && /^[A-Za-z0-9][A-Za-z0-9@._+-]{0,253}$/.test(principal),
    "Signer identity mismatch");
  const [type, key] = trust.key.trim().split(/\s+/);
  const armor = ascii(blob).trim().match(/^-----BEGIN SSH SIGNATURE-----\r?\n([A-Za-z0-9+/=\r\n]+)\r?\n-----END SSH SIGNATURE-----$/);
  check(type === "ssh-ed25519" && armor, "Expected an Ed25519 SSH signature");
  const sig = reader(decode(armor[1]));
  check(ascii(sig.take(6)) === "SSHSIG" && sig.uint() === 1);
  const pub = sig.read(), ns = sig.read(), reserved = sig.read(), alg = sig.read(), signature = reader(sig.read());
  sig.done();
  const namespace = "biomount-claim-bcr-v1";
  check(btoa(String.fromCharCode(...pub)) === key && ascii(ns) === namespace &&
    reserved.length === 0 && ascii(alg) === "sha512", "Wrong signer or namespace");
  const pk = reader(pub);
  check(ascii(pk.read()) === type && ascii(signature.read()) === type);
  const cryptoKey = await crypto.subtle.importKey("raw", pk.read(), "Ed25519", false, ["verify"]);
  const subject = JSON.stringify({identity:principal, namespace, sha256:pin}, null, 2) + "\n";
  const hash = new Uint8Array(await crypto.subtle.digest("SHA-512", enc.encode(subject)));
  const data = concat(enc.encode("SSHSIG"),field(ns),field(reserved),field(alg),field(hash));
  check(await crypto.subtle.verify("Ed25519", cryptoKey, signature.read(), data), "Invalid signature");
  pk.done(); signature.done();
}

async function replay(files, expected, kernel, trust = null) {
  const {bm_decide:decide, bm_compare:compare} = kernel;
  const check = (ok, why = "Inconsistent proof") => { if (!ok) throw Error(why); };
  const hash = async bytes => Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256", bytes)),
    x => x.toString(16).padStart(2, "0")).join("");
  const names = ["statement.json", "baseline.reads.json", "current.reads.json", "claims.json",
    "dependencies.json", "ro-crate-metadata.json", "rules.json"];
  const raw = new Map();
  for (const file of files) {
    check((names.includes(file.name) || file.name === "statement.sig" && file.size <= 65536) && !raw.has(file.name) && file.size <= 4194304, "Unexpected file or size");
    raw.set(file.name, await file.arrayBuffer());
  }
  check(names.every(n => raw.has(n)), "Select all seven JSON files");
  check(/^[0-9a-f]{64}$/.test(expected) && await hash(raw.get(names[0])) === expected, "Statement pin mismatch");
  const parse = name => JSON.parse(new TextDecoder("utf-8", {fatal:true}).decode(raw.get(name)));
  const statement = parse(names[0]), p = statement.predicate;
  check(statement._type === "https://in-toto.io/Statement/v1" &&
    statement.predicateType === "https://biomount.dev/claim/v1" && p.version === "1.0.0" &&
    p.semantics === "1.0" && statement.subject.length === 6, "Unsupported BCR");
  if (p.sshPrincipal || trust || raw.has("statement.sig")) {
    check(trust && p.sshPrincipal && raw.has("statement.sig"), "Supply a trusted key, principal and signature");
    await checkSigner(new Uint8Array(raw.get("statement.sig")),trust,p.sshPrincipal,expected,check);
  }
  for (const name of names.slice(1)) {
    const subject = statement.subject.find(x => x.name === name);
    check(subject && subject.digest.sha256 === await hash(raw.get(name)), "Digest mismatch in " + name);
  }
  const graph = parse("rules.json");
  const utf8 = new TextEncoder();
  // Exact scalar bytes matter for Python's 1.0 and 1e-05 spellings.
  const literals = new WeakMap();
  const proof = JSON.parse(new TextDecoder("utf-8", {fatal:true}).decode(raw.get("claims.json")),
    function(k, v, context) {
      if (k === "actual") literals.set(this, context?.source ?? JSON.stringify(v));
      return v;
    });
  for (const subject of statement.subject) {
    if (["baseline.reads.json","current.reads.json","dependencies.json"].includes(subject.name))
      check(proof.files_sha256[subject.name] === subject.digest.sha256, "Proof member mismatch");
  }

  check(graph.format === "biomount.claim.v3" && proof.format === "biomount.claim-evaluation.v3" &&
    proof.redacted === false && proof.contains_sample_data === false && proof.evaluation_id === p.evaluation_id &&
    p.rules_sha256 === proof.rules_sha256 && graph.claims.length > 0 && graph.claims.length <= 4096 &&
    graph.claims.length === p.claims.length && p.claims.length === proof.claims.length);
  const sides = ["baseline", "current"], sets = sides.map(side => parse(side + ".reads.json"));
  sets.forEach((set,i) => check(set.snapshot_id === proof.snapshots[sides[i]] &&
    set.snapshot_id === p.snapshots[sides[i]] && set.contains_sample_data === false));
  check(Object.keys(graph.nodes).length <= 4096 && new Set(graph.claims.map(c => c.id)).size === graph.claims.length);
  for (const data of Object.values(proof.proof_tree)) {
    if (data.operator !== "predicate" || data.reason) continue;
    for (const [i, side] of sides.entries()) {
      const obs = data[side], selection = sets[i].reads[obs.receipt].selection;
      const bytes = utf8.encode(literals.get(obs)+"\n");
      check(await hash(utf8.encode(JSON.stringify(selection,null,2)+"\n")) === obs.receipt &&
        bytes.length === selection.selection_size && await hash(bytes) === selection.payload_sha256,
        "Recorded value or selection differs from its receipt. Use a browser with JSON source support.");
    }
  }
  const seen = new Map(), ops = ["==","!=","<","<=",">",">="];
  const star = n => Number.isInteger(n) && n >= 0 && n <= 4;
  const categories = ["B","LB","VUS","LP","P","B/LB","P/LP","conflicting"];
  const probabilities = ["gnomad.af","gnomad.faf95_popmax","rna.differential.q","constraint.pLI"];
  const effects = ["rna.differential.log2fc","rna.differential.delta_log2_cpm","constraint.LOEUF","constraint.mis_z"];
  const counts = ["gnomad.an","gnomad.ac","clinvar.submitters"];
  const labels = ["gene.symbol","mane.select","vep.consequence","literature.retraction"];
  function decision(node, obs, set) {
    const read = set.reads[obs.receipt], sel = read.selection, field = node.field;
    const a = obs.actual, rule = node.predicate || node;
    const op = rule === node ? rule.op : ({eq:"==",ne:"!=",gt:">",ge:">=",lt:"<",le:"<="})[rule.op];
    check(read.delivered > 0 && read.delivered <= read.fetched && sel.path === node.record &&
      sel.byte_range[0] === 0 && sel.byte_range[1] === sel.selection_size &&
      /^[0-9a-f]{64}$/.test(sel.payload_sha256) && /^[0-9a-f]{64}$/.test(obs.receipt));
    check(!node.transform || node.transform === "abs" && effects.includes(field));
    if (field.startsWith("rna.")) {
      const target = {"rna.differential.q":"q_value","rna.differential.log2fc":"log2_fold_change",
        "rna.differential.delta_log2_cpm":"delta_log2_cpm"}[field];
      check(sel.selector?.field === "rna.differential" && sel.selector.column === (target || rule.column) &&
        (target ? obs.column === target : field === "rna.differential") &&
        sel.table_sha256 === obs.table_sha256 && (rule.column ?
          JSON.stringify(sel.selector.row) === JSON.stringify(node.row) :
          sel.selector.row.feature_id === node.feature_id && sel.selector.row.cell_type === node.cell_type));
    } else {
      check(typeof obs.pointer === "string" && sel.pointer === obs.pointer);
      if (field.startsWith("clinvar.")) {
        const suffix = ({"clinvar.review_status":"stars","clinvar.classification":"clnsig_class",
          "clinvar.submitters":"submitters"})[field];
        check(suffix && /^\/clinvar_variants\/rows\/\d+\//.test(obs.pointer) && obs.pointer.endsWith("/"+suffix));
      } else if (field === "workflow.cell") {
        check(node.record === "workflow/selection.json" &&
          sel.entity.key === node.key && sel.entity.row === node.row_id &&
          sel.entity.table_sha256 === obs.table_sha256 && sel.entity.row_sha256 === obs.row_sha256 &&
          obs.pointer === "/cells/" + node.column.replaceAll("~","~0").replaceAll("/","~1"));
      } else if (field.startsWith("gnomad.")) {
        const pool = node.stratum === "joint" ? "combined" : node.stratum;
        const col = field === "gnomad.faf95_popmax" ? "faf95/popmax" : field.split(".")[1];
        check(sel.pointer === "/population_frequency/"+pool+"/"+col && set.reads[obs.context_receipt]?.delivered > 0);
      }
    }
    check(op !== "in" || field.startsWith("clinvar.") || field === "gnomad.af");
    const values = op === "in" ? rule.value : [rule.value];
    check(Array.isArray(values) && values.length > 0 && (op === "in" || ops.includes(op)));
    const code = op === "in" ? 0 : ops.indexOf(op);
    const results = values.map(b => {
      check(typeof a === typeof b);
      if (field === "clinvar.review_status") {
        check(star(a) && star(b));
        return decide(code, a, b);
      }
      if (field === "clinvar.classification") {
        check(categories.includes(a) && categories.includes(b));
        return compare(3,code,categories.indexOf(a),categories.indexOf(b));
      }
      if (labels.includes(field) || (field === "workflow.cell" && typeof a === "string")) {
        check(field === "literature.retraction" ? typeof a === "boolean" : typeof a === "string");
        const dictionary = [a,b];
        return compare(3,code,0,dictionary.indexOf(b));
      }
      const column = node.column || rule.column;
      const kind = probabilities.includes(field) || (field === "workflow.cell" || field === "rna.differential") &&
        ["q_value","pvalue","padj","FDR","AF"].includes(column) ? 1 :
        counts.includes(field) ? 2 : effects.includes(field) || field === "workflow.cell" ||
        (field === "rna.differential" && ["log2_fold_change","delta_log2_cpm"].includes(column)) ? 0 : -1;
      check(typeof a === "number" && kind >= 0, "Unsupported field. Replay with the CLI.");
      return compare(kind,code,node.transform === "abs" ? Math.abs(a) : a,b);
    });
    check(results.every(x => x <= 1));
    return +results.includes(1);
  }
  const visiting = new Set(), missing = new Map();
  function visit(key, depth) {
    check(!visiting.has(key), "Cycle in proof");
    check(depth <= 64 && Object.hasOwn(graph.nodes,key) && Object.hasOwn(proof.proof_tree,key));
    if (seen.has(key)) return seen.get(key);
    visiting.add(key);
    const node = graph.nodes[key], data = proof.proof_tree[key], op = data.operator;
    let values;
    if (op === "predicate") {
      check(JSON.stringify(data.selector) === JSON.stringify(node) && data.children.length === 0);
      if (data.reason) {
        check(typeof data.reason === "string" && !data.baseline && !data.current);
        values = sides.map(() => compare(4,0,0,0));
        missing.set(key, [key]);
      } else {
        values = sides.map((side,i) => decision(node, data[side], sets[i]));
        missing.set(key, []);
      }
    } else {
      check(["not","all","any"].includes(op) && Object.keys(node).length === 1);
      const keys = op === "not" ? [node.not] : node[op];
      check(Array.isArray(keys) && keys.length && JSON.stringify(keys) === JSON.stringify(data.children));
      const children = keys.map(x => visit(x, depth + 1));
      missing.set(key, [...new Set(keys.flatMap(x => missing.get(x)))]);
      values = sides.map((_,i) => op === "not" ? decide(8,children[0][i],0) :
        children.map(child => child[i]).reduce((a,b) => decide(op === "all" ? 6 : 7,a,b)));
    }
    sides.forEach((side,i) => check(values[i] <= 2 && data.logical[side] === [false,true,null][values[i]]));
    visiting.delete(key);
    seen.set(key, values);
    return values;
  }
  const statuses = ["now_false","still_holds","undetermined","baseline_false"];
  const rows = graph.claims.map(({id,root},i) => {
    const values = visit(root,1), gaps = missing.get(root);
    const status = gaps.length ? "undetermined" : statuses[decide(9, ...values)];
    check(JSON.stringify(proof.claims[i].unresolved) === JSON.stringify(gaps) &&
      proof.claims[i].machine_grounded === !gaps.length && proof.claims[i].human_endorsed === false);
    for (const row of [proof.claims[i], p.claims[i]]) check(row.id === id && row.root === root && row.status === status);
    sides.forEach((side,j) => check(proof.claims[i].logical[side] === [false,true,null][values[j]]));
    return {id, status, gaps: gaps.map(k => proof.proof_tree[k].reason), logical: proof.claims[i].logical};
  });
  check(seen.size === Object.keys(graph.nodes).length && seen.size === Object.keys(proof.proof_tree).length);
  for (const s of statuses) check(p.summary[s] === rows.filter(x => x.status === s).length && proof.summary[s] === p.summary[s]);
  const discovery = await discoveryRows(rows, graph, proof, kernel.bm_belnap, name => hash(utf8.encode(JSON.stringify(name))));
  if (discovery) rows.discovery = discovery;
  if (Object.hasOwn(p,"discovery")) {
    for (const {root} of graph.claims) for (const side of sides)
      check(proof.proof_tree[root][side]?.table_sha256 === p.discovery.radar_sha256);
    rows.evidence = replayDiscovery(p.discovery, discovery, kernel, check);
  } else {
    rows.legacy = {graph, proof};
  }
  return rows;
}

// A named session projects two evidence bits into BCR v1. Recognize only
// complete, matching pairs after replay. Ordinary receipts keep their own rows.
async function discoveryRows(rows, graph, proof, belnap, hashName) {
  const pairs = new Map(), states = ["undetermined", "supported", "falsified", "conflicted"];
  let session;
  for (const [i, row] of rows.entries()) {
    const root = graph.claims[i].root, term = graph.nodes[root], data = proof.proof_tree[root];
    const match = /^(support|refute)\.(.+)$/.exec(term.column);
    if (!match || term.field !== "workflow.cell" || term.key !== "session" ||
        term.op !== "==" || term.value !== 1 || Object.keys(term).length !== 7 ||
        row.gaps.length || ![0,1].includes(data.baseline.actual) || ![0,1].includes(data.current.actual)) return;
    session ??= term.row_id;
    const [, polarity, id] = match;
    const expected = term.column.length <= 96 ? term.column : polarity + "." + await hashName(id);
    if (session !== term.row_id || row.id !== expected) return;
    if (!pairs.has(id)) pairs.set(id, {});
    const pair = pairs.get(id);
    if (pair[polarity]) return;
    pair[polarity] = row.logical;
  }
  const result = [], events = ["unchanged", "now_supported", "conflicted", "now_false", "now_falsified", "lost_evidence"];
  for (const [id, pair] of pairs) {
    if (!pair.support || !pair.refute) return;
    const state = side => belnap(3, Number(pair.support[side]), 2 * Number(pair.refute[side]));
    const a = state("baseline"), b = state("current"), event = events[belnap(4,a,b)];
    if (!event || !states[a] || !states[b]) throw Error("Invalid discovery decision");
    result.push({id, baseline:states[a], current:states[b], event});
  }
  return result;
}

// Recompute a linked study from its typed observations. A projection carrying
// only support/refutation bits retains the legacy, explicitly narrower view.
function replayDiscovery(doc, rows, kernel, check) {
  const states = ["undetermined","supported","falsified","conflicted"];
  const index = new Map(), depths = [], ops = ["all","any","not","merge","predicate"];
  const sides = ["baseline","current"], hex = x => /^[0-9a-f]{64}$/.test(x);
  const finite = x => typeof x === "number" && Number.isFinite(x);
  const same = (x,y) => JSON.stringify(x) === JSON.stringify(y);
  const nominal = (a,b) => typeof a === typeof b && kernel.bm_compare(3,0,0,Number(a !== b)) === 1;
  const close = (x,y) => finite(x) && finite(y) && Math.abs(x-y) <= Math.max(1e-14,1e-12*Math.max(Math.abs(x),Math.abs(y)));
  const pairs = new Map(), sources = new Map(), scopes = new Map();
  const probabilityFields = ["pvalue","padj","q_value","AF","FDR","INFO.AF"];
  const comparisons = ["==","!=","<","<=",">",">="];
  const handle = x => typeof x === "string" && /^@e[1-9][0-9]*$/.test(x);
  const probability = n => finite(n) && n >= 0 && n <= 1;
  const label = v => typeof v === "string" && v.length > 0 && [...v].length <= 256;
  const quantitative = doc.statistics === "1.1.0";
  check(doc.statistics === undefined || quantitative, "Unknown statistical rules");
  const digits = n => n === 0 ? 0 : n.toExponential().split("e")[0].replace(".","").length;
  const precision = n => n < 6 ? 0 : Math.min(n,15);
  check(rows && hex(doc.lock_sha256) && hex(doc.radar_sha256) &&
        Array.isArray(doc.nodes) && doc.nodes.length <= 4096 && Object.keys(doc.roots).length === rows.length);
  for (const family of doc.families) {
    const key = family.handle + ":" + family.side, members = new Map();
    check(handle(family.handle) && !pairs.has(key) && sides.includes(family.side));
    kernel.bm_data_reset();
    let dp = 0, dq = 0, omitted = 0;
    for (const [id,p,q] of family.rows) {
      check(label(id) && !members.has(id));
      if (quantitative && q === null) {
        const reason = family.excluded[id];
        check(Object.hasOwn(family.excluded,id) && (p === null
            ? ["raw_and_adjusted_missing","zero_mean","cook_outlier_reported"].includes(reason)
            : probability(p) && reason === "independent_filter_reported"), "Invalid BH exclusion");
        omitted++;
      } else {
        check(probability(p) && probability(q) && kernel.bm_push(p,q) === 0);
        dp = Math.max(dp,digits(p));
        dq = Math.max(dq,digits(q));
      }
      members.set(id, {pvalue:p, padj:q});
    }
    if (quantitative) check(Object.keys(family.excluded).length === omitted &&
        same(family.precision,[precision(dp),precision(dq)]), "Changed BH precision or family");
    check(kernel.bm_stat(quantitative ? 5 : 4, quantitative ? 100*precision(dp)+precision(dq) : 0) === 1,
          "Inconsistent BH family");
    pairs.set(key,members);
  }
  for (const key of pairs.keys()) {
    const [id] = key.split(":");
    check(sides.every(side => pairs.has(id + ":" + side)), "Incomplete BH family pair");
  }
  function leaf(node,side) {
    const {op,value,inputs} = node.test, source = node.readings[side];
    check(inputs.length > 0 && inputs.length <= 128 && inputs.length === source.observations.length);
    const values = source.observations.map((v,i) => {
      check(handle(v.handle) && Array.isArray(v.path) && v.path.length >= 1 && v.path.length <= 16 &&
            v.handle === inputs[i].handle && same(v.path,inputs[i].path) &&
            hex(v.receipt) && hex(v.source_sha256) && (v.actual === null || finite(v.actual) ||
            typeof v.actual === "string" || typeof v.actual === "boolean"));
      check(v.evidence_type === undefined || (v.kind === "table" &&
            ["observational","experimental"].includes(v.evidence_type)), "A prior cannot establish a reading");
      if (node.scope !== undefined) {
        check(inputs.length === 1 && hex(node.scope.context) && typeof node.scope.retracted === "boolean");
        if (scopes.has(v.handle)) check(same(scopes.get(v.handle),node.scope), "Inconsistent source scope");
        scopes.set(v.handle,node.scope);
      }
      const ref = v.handle + ":" + side;
      if (sources.has(ref)) check(sources.get(ref) === v.source_sha256, "Conflicting source digests");
      sources.set(ref,v.source_sha256);
      if (v.kind === "tool") check(!Object.hasOwn(v,"column") && label(v.tool));
      else {
        check(["table","anndata-var"].includes(v.kind) && v.path.length === 2 &&
              v.path.every(label) && label(v.key) && v.column !== v.key &&
              (v.column === v.path[1] || v.path[1] === "log2fc" && v.column === "log2FoldChange"));
        if (v.actual !== null) check(hex(v.row_sha256) && Number.isSafeInteger(v.line) && v.line >= 2);
      }
      if (probabilityFields.includes(v.column)) {
        if (v.actual !== null) check(probability(v.actual));
        if (op === "between") check(value.every(probability));
        else if (!["meta","posterior"].includes(op)) check(probability(value));
      }
      const family = pairs.get(v.handle + ":" + side);
      if (family && ["pvalue","padj"].includes(v.column))
        check((family.get(v.path[0])?.[v.column] ?? null) === v.actual);
      if (side === "current") {
        const prior = node.readings.baseline.observations[i];
        check(v.evidence_type === prior.evidence_type && v.column === prior.column && (!v.identity || !prior.identity || same(v.identity,prior.identity)));
      }
      return v.actual;
    });
    const x = values[0], code = comparisons.indexOf(op);
    check(["posterior","meta","between","labels","in"].includes(op) || code >= 0);
    if (op === "posterior" || op === "meta") {
      const keys = source.observations.map(v => JSON.stringify(
          [v.source_sha256, v.path.slice(0,-1), v.column ?? v.path.at(-1)]));
      check(new Set(keys).size === keys.length, "Repeated quantitative observation");
      check(Array.isArray(value) && value.length === 2 && value.every(finite));
      if (op === "posterior") check(value.every(x => x > 0 && x < 1));
      else check(values.length >= 4 && values.length % 2 === 0 && value[1] >= 0 && value[1] <= 100);
    } else {
      check(values.length === 1);
      if (op === "between") check(Array.isArray(value) && value.length === 2 && value.every(finite) && value[0] <= value[1]);
      else if (op === "labels" || op === "in") {
        check(Array.isArray(value) && (op === "in" ? value.length <= 128 : value.length === 3 && value.every(Array.isArray)));
        const labels = op === "in" ? value : value.flat();
        check(labels.length && labels.every(label) && new Set(labels).size === labels.length);
      } else {
        const info = source.observations[0].column === "INFO" && typeof value === "string" &&
                     value.length > 0 && [...value].length <= 131072;
        check(finite(value) || code <= 1 && (label(value) || info || typeof value === "boolean"));
      }
    }
    if (values.includes(null)) return 0;
    if (op === "posterior" || op === "meta") {
      check(values.every(finite));
      kernel.bm_data_reset();
      if (op === "posterior") {
        for (const v of values) check(kernel.bm_push(v,0) === 0);
        const p = kernel.bm_stat(3,value[0]);
        check(close(p,source.posterior), "Posterior mismatch");
        const opposing = quantitative && kernel.bm_stat(6,0) === 1;
        check(source.conflict_reason === (opposing ? "opposing_bayes_factors" : undefined));
        if (opposing) return 3;
        return p >= value[1] ? 1 : 2;
      }
      for (let i=0;i<values.length;i+=2) check(kernel.bm_push(values[i],values[i+1]) === 0);
      const [effect,q,i2] = [0,1,2].map(i => kernel.bm_stat(i,0));
      check(close(effect,source.effect) && close(q,source.q) && close(i2,source.i2_percent), "Pooled result mismatch");
      const heterogeneous = quantitative && i2 > value[1];
      check(source.conflict_reason === (heterogeneous ? "heterogeneity_above_limit" : undefined));
      if (heterogeneous) return 3;
      return effect > value[0] && i2 <= value[1] ? 1 : 2;
    }
    if (op === "labels" || op === "in") {
      check(typeof x === "string");
      const groups = op === "labels" ? value : [value];
      const at = groups.findIndex(names => names.some(y => nominal(x,y)));
      return at >= 0 ? at+1 : op === "in" ? 2 : 0;
    }
    let passed;
    if (op === "between") {
      check(finite(x) && value.length === 2 && value.every(finite));
      passed = kernel.bm_interval(x,value[0],value[1]);
    } else if (finite(x)) {
      check(finite(value));
      passed = kernel.bm_compare(0,code,x,value);
    } else {
      check(code <= 1 && typeof x === typeof value);
      passed = kernel.bm_compare(3,code,0,Number(x !== value));
    }
    check(passed <= 1);
    return passed ? 1 : 2;
  }
  const graph = [], roots = new Map(), used = new Set();
  kernel.bm_graph_reset();
  let edges = 0, changed = 0;
  for (const [i,node] of doc.nodes.entries()) {
    const op = ops.indexOf(node.op);
    check(op >= 0 && Array.isArray(node.children) && new Set(node.children).size === node.children.length &&
          (op === 4 ? node.children.length === 0 : op === 2 ? node.children.length === 1 : node.children.length >= 2));
    let depth = 1;
    for (const child of node.children) {
      const j = index.get(child);
      check(j < i && ++edges <= 16384 && kernel.bm_edge(j) === 0);
      depth = Math.max(depth,depths[j]+1);
    }
    check(depth <= 64 && !index.has(node.id) && /^(node|all)-[a-f0-9]{64}$/.test(node.id));
    index.set(node.id,i);
    depths.push(depth);
    const v = kernel.bm_node(op, op === 4 ? leaf(node,"baseline") : 0);
    check(v <= 3, "Invalid graph node");
    graph.push({id:node.id, op:node.op, children:node.children.map(k => index.get(k)),
                test:node.test, readings:node.readings, scope:node.scope, baseline:states[v]});
    if (op === 4) {
      const next = leaf(node,"current");
      check(states[v] === node.readings.baseline.state && states[next] === node.readings.current.state,
            "Measurement or rule does not replay");
      if (next !== v) {
        check(kernel.bm_stage(i,next) === 0);
        changed++;
      }
    }
  }
  const visited = kernel.bm_apply();
  check(visited >= changed && visited <= graph.length, "Invalid graph update");
  for (const [i,item] of graph.entries()) {
    item.current = states[kernel.bm_state(i)];
    check(item.current && (!item.test || item.current === item.readings.current.state));
    const upstream = item.children.some(child => graph[child].hasAction);
    item.action = !upstream && (item.op === "predicate" && item.current === "undetermined" ||
      ["predicate","merge"].includes(item.op) && item.current === "conflicted");
    item.hasAction = upstream || item.action;
  }
  for (const row of rows) {
    const i = index.get(doc.roots[row.id]);
    check(i !== undefined && sides.every(side => row[side] === graph[i][side]),
          "Evidence graph disagrees with projection");
    roots.set(row.id,i);
  }
  const todo = [...roots.values()];
  while (todo.length) {
    const i = todo.pop();
    if (!used.has(i)) { used.add(i); todo.push(...graph[i].children); }
  }
  check(used.size === graph.length);
  if (doc.bindings !== null) {
    const refs = new Map(), seen = new Set();
    check(doc.bindings.format === "biomount.manuscript-lock.v1" && hex(doc.bindings.manuscript_sha256) &&
          Array.isArray(doc.bindings.bindings) && doc.bindings.bindings.length > 0 && doc.bindings.bindings.length <= 10000);
    for (const binding of doc.bindings.bindings) {
      const {claim,reference,line,output} = binding;
      const token = JSON.stringify([claim,reference,line,output]);
      check(roots.has(claim) && Number.isSafeInteger(line) && line > 0 && typeof reference === "string" &&
            reference.length && label(output) && !seen.has(token));
      seen.add(token);
      if (!refs.has(claim)) refs.set(claim,new Set());
      refs.get(claim).add(reference);
    }
    for (const [claim,missing] of refs) {
      const stack = [roots.get(claim)], expanded = new Set();
      while (stack.length && missing.size) {
        const index = stack.pop();
        if (expanded.has(index)) continue;
        expanded.add(index);
        const current = graph[index];
        for (const item of current.readings?.current.observations || []) {
          missing.delete(item.path[0]);
          for (const id of Object.values(item.identity || {})) missing.delete(id);
        }
        stack.push(...current.children);
      }
      check(!missing.size, "Manuscript reference does not identify a claim observation");
    }
  }
  // Scoped numeric predicates can share one measured value. Never edit the
  // committed graph or use a simulation prior as a measurement.
  const groups = new Map(), aggregates = new Set();
  function field(v) {
    return v.column ? [v.key, v.path[0], v.column] : v.path;
  }
  for (const [i,node] of graph.entries()) {
    if (!node.test) continue;
    const observations = node.readings.current.observations;
    if (["meta","posterior"].includes(node.test.op)) {
      for (const v of observations) aggregates.add(JSON.stringify([v.handle,field(v)]));
      continue;
    }
    if (!node.scope || node.scope.retracted) continue;
    const v = observations[0], key = JSON.stringify([node.scope.context,field(v)]);
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(i);
    node.probability = probabilityFields.includes(v.column);
    node.canInfer = comparisons.indexOf(node.test.op) >= 2 &&
                    ["supported","falsified"].includes(node.current);
  }
  for (const ids of groups.values()) {
    const numeric = ids.every(i => {
      const {test,readings} = graph[i], v = readings.current.observations[0];
      return v.actual === null && (test.op === "between" || finite(test.value)) &&
             !aggregates.has(JSON.stringify([v.handle,field(v)]));
    });
    for (const i of ids) {
      if (numeric) graph[i].measurement = ids;
      if (ids.length > 1) graph[i].shared = true;
    }
  }
  function validInput(node, x) {
    return finite(x) && Math.abs(x) < 2**53 && (!node.probability || probability(x));
  }
  function infer(i, comparison, cutoff) {
    const node = graph[i], q = comparisons.indexOf(comparison);
    check(node.canInfer && q >= 2 && validInput(node,cutoff), "Invalid cutoff or premise");
    const answer = kernel.bm_subsume(comparisons.indexOf(node.test.op), node.test.value,
        states.indexOf(node.current), q, cutoff);
    return answer ? states[answer] : "needs_source";
  }
  function measure(i, x) {
    const ids = graph[i].measurement;
    check(ids && validInput(graph[i],x), "Invalid hypothetical measurement");
    const overrides = new Map();
    for (const j of ids) {
      const {op,value} = graph[j].test;
      const pass = op === "between" ? kernel.bm_interval(x,...value) :
        kernel.bm_compare(0,comparisons.indexOf(op),x,value);
      check(pass === 0 || pass === 1);
      overrides.set(j,pass === 1 ? 1 : 2);
    }
    const handle = kernel.bm_new();
    check(handle > 0, "No free scenario handle");
    try {
      for (const [j,node] of graph.entries()) {
        for (const c of node.children) check(kernel.bm_link(handle,c) === 0);
        const value = node.test ? overrides.get(j) ?? states.indexOf(node.current) : 0;
        const code = kernel.bm_append(handle,ops.indexOf(node.op),value);
        check(code >= 0 && code <= 3);
      }
      const out = new Map();
      for (const [name,j] of roots) {
        const state = states[kernel.bm_read(handle,j)];
        if (state !== graph[j].current) out.set(name,state);
      }
      return out;
    } finally {
      kernel.bm_drop(handle);
    }
  }
  return {graph, roots, changed, visited, bindings:doc.bindings, lock:doc.lock_sha256, infer, measure,
    probe: (id,scenario,root) => states[kernel.bm_probe(id,scenario,root)]};
}

if (typeof module !== "undefined") module.exports = replay;
