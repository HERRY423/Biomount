"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs");
const replay = require("./replay.js");
const [wasm, dir, pin] = process.argv.slice(2);
(async () => {
  const {instance} = await WebAssembly.instantiate(fs.readFileSync(wasm));
  const decide = instance.exports.bm_decide, bytes = [];
  for(let op=0;op<10;op++) for(let a=0;a<5;a++) for(let b=0;b<5;b++) bytes.push(decide(op,a,b));
  const files = fs.readdirSync(dir).filter(n => n.endsWith(".json"))
    .map(name => new File([fs.readFileSync(dir + "/" + name)], name));
  const rows = await replay(files, pin, instance.exports);
  assert.equal(rows.discovery, undefined);
  assert.deepEqual(rows.map(x => x.status), ["now_false", "still_holds"]);
  await assert.rejects(replay(files, "0".repeat(64), instance.exports), /pin mismatch/);
  await assert.rejects(replay(files.slice(1), pin, instance.exports), /seven JSON/);
  const bad = files.map(f => f.name === "claims.json" ? new File(["{}"], f.name) : f);
  await assert.rejects(replay(bad, pin, instance.exports), /Digest mismatch/);
  if (process.argv[5] === "extended") {
    const path = require("node:path"), root = path.dirname(dir);
    const states = JSON.parse(fs.readFileSync(path.join(root,"belnap.json"),"utf8"));
    for (const [op,a,b,expected] of states) assert.equal(instance.exports.bm_belnap(op,a,b), expected);
    const folder = path.join(root,"discovery");
    const sessionFiles = fs.readdirSync(folder).map(n => new File([fs.readFileSync(path.join(folder,n))],n));
    const sessionPin = require("node:crypto").createHash("sha256").update(fs.readFileSync(path.join(folder,"statement.json"))).digest("hex");
    const session = await replay(sessionFiles,sessionPin,instance.exports);
    assert.equal(session.length,32);
    assert.deepEqual(session.discovery, JSON.parse(fs.readFileSync(path.join(root,"transitions.json"),"utf8")));
    const gaps = JSON.parse(fs.readFileSync(path.join(root,"gaps.json"),"utf8"));
    const hash = raw => require("node:crypto").createHash("sha256").update(raw).digest("hex");
    for (const name of ["linked","linked-signed"]) {
      const folder = path.join(root,name);
      const files = fs.readdirSync(folder).map(n => new File([fs.readFileSync(path.join(folder,n))],n));
      const statement = fs.readFileSync(path.join(folder,"statement.json"));
      const trust = name === "linked" ? null :
        {identity:"test@example.org",key:fs.readFileSync(path.join(root,"review.pub"),"utf8")};
      const {evidence} = await replay(files,hash(statement),instance.exports,trust);
      assert.equal(evidence.graph.length,23);
      assert.equal(evidence.roots.size,12);
      assert.equal(evidence.changed,2);
      assert.equal(evidence.visited,2);
      for (const action of gaps.ranking) {
        const index = evidence.graph.findIndex(node => node.id === action.node);
        assert.ok(index >= 0);
        const saved = instance.exports.bm_state(index);
        for (const [state,scenario] of [[1,"supported"],[2,"falsified"]]) {
          for (const [claim,outcome] of Object.entries(action.scenarios[scenario])) {
            assert.equal(evidence.probe(index,state,evidence.roots.get(claim)),outcome);
            assert.equal(instance.exports.bm_state(index),saved);
          }
        }
      }
      if (trust) continue;
      // Re-pin a deliberately inconsistent projection to exercise the graph verifier.
      for (const edit of [
        doc => {doc.nodes.find(n => n.test?.op === "posterior").readings.current.posterior = 0.1;},
        doc => {doc.families[0].rows[0][2] = 0.9;},
        doc => {doc.roots.identity = doc.roots.posterior;},
        doc => {doc.families.pop();},
        doc => {doc.nodes.find(n => n.test?.op === "posterior").readings.current.observations[0].source_sha256 = "0".repeat(64);},
        doc => {doc.nodes.find(n => n.test?.op === "labels").readings.current.observations[0].column = "wrong";}
      ]) {
        const changed = JSON.parse(statement);
        edit(changed.predicate.discovery);
        const raw = JSON.stringify(changed);
        const bad = files.map(f => f.name === "statement.json" ? new File([raw],f.name) : f);
        await assert.rejects(replay(bad,hash(raw),instance.exports));
      }
    }
    const flow = path.join(root,"workflow");
    const flowFiles = fs.readdirSync(flow).map(n => new File([fs.readFileSync(path.join(flow,n))],n));
    const statement = fs.readFileSync(path.join(flow,"statement.json"));
    const combined = await replay(flowFiles,hash(statement),instance.exports);
    assert.deepEqual(combined.discovery.map(x=>[x.id,x.current]),
      [["review","undetermined"],["signal","supported"],["site","supported"]]);
    assert.equal(combined.evidence.visited,0);
    assert.equal(combined.evidence.bindings.bindings[0].output,"figure-1");
    const wrong = JSON.parse(statement);
    wrong.predicate.discovery.bindings.bindings[0].claim = "site";
    const altered = JSON.stringify(wrong);
    const invalid = flowFiles.map(f => f.name === "statement.json" ? new File([altered],f.name) : f);
    await assert.rejects(replay(invalid,hash(altered),instance.exports),/Manuscript reference/);
    const typed = JSON.parse(fs.readFileSync(path.join(root,"typed.json"),"utf8"));
    for (const [kind,op,a,b,value] of typed)
      assert.equal(instance.exports.bm_compare(kind,op,a,b),value);
    for (const invalid of [NaN, Infinity, -Infinity])
      assert.equal(instance.exports.bm_compare(0,0,invalid,invalid),255);
    for (const [name,status] of [["af",["still_holds"]],["mixed",["now_false","still_holds","baseline_false","undetermined"]],["signed",["now_false"]]]) {
      const folder = path.join(root,name);
      const bundle = fs.readdirSync(folder).map(n => new File([fs.readFileSync(path.join(folder,n))],n));
      const digest = require("node:crypto").createHash("sha256").update(fs.readFileSync(path.join(folder,"statement.json"))).digest("hex");
      const trust = name === "signed" ? {identity:"test@example.org", key:fs.readFileSync(path.join(root,"review.pub"),"utf8")} : null;
      const rows = await replay(bundle,digest,instance.exports,trust);
      assert.deepEqual(rows.map(r => r.status),status);
      if (trust) {
        await assert.rejects(replay(bundle,digest,instance.exports),/trusted key/);
        await assert.rejects(replay(bundle,digest,instance.exports,{...trust,identity:"other"}),/identity/);
        await assert.rejects(replay(bundle,digest,instance.exports,{...trust,key:"ssh-ed25519 AAAA"}),/Wrong signer/);
        const damaged = bundle.map(f => f.name.endsWith(".sig") ? new File(["corrupt"],f.name) : f);
        await assert.rejects(replay(damaged,digest,instance.exports,trust));
      }
    }
  } else process.stdout.write(Buffer.from(bytes));
})().catch(e => { console.error(e); process.exitCode = 1; });
