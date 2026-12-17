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
  const rows = await replay(files, pin, decide);
  assert.deepEqual(rows.map(x => x.status), ["now_false", "still_holds"]);
  await assert.rejects(replay(files, "0".repeat(64), decide), /pin mismatch/);
  await assert.rejects(replay(files.slice(1), pin, decide), /seven JSON/);
  const bad = files.map(f => f.name === "claims.json" ? new File(["{}"], f.name) : f);
  await assert.rejects(replay(bad, pin, decide), /Digest mismatch/);
  process.stdout.write(Buffer.from(bytes));
})().catch(e => { console.error(e); process.exitCode = 1; });
