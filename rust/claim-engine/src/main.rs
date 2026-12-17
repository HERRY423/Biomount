//! Local pipe protocol. Observation and rule IDs are dense ordinals, never project identifiers.

use biomount_claim_engine::{Engine, Test, Value};
use std::io::{self, BufRead, Write};
use std::time::Instant;

fn run() -> Result<(), &'static str> {
    let mut stream = io::stdin().lock().lines();
    let mut output = io::BufWriter::new(io::stdout().lock());
    let mut next = || {
        stream
            .next()
            .ok_or("unexpected end of input")?
            .map_err(|_| "error reading input")
    };
    if next()? != "biomount.incremental.v1" {
        return Err("unsupported protocol");
    }
    let mut values = Vec::new();
    loop {
        let line = next()?;
        if line == "rules" {
            break;
        }
        values.push(Value::parse(&line)?);
    }
    let mut engine = Engine::new(values);
    loop {
        let line = next()?;
        if line == "start" {
            break;
        }
        let mut words = line.split_ascii_whitespace();
        let mut rule = Vec::new();
        while let Some(index) = words.next() {
            let op = words.next().ok_or("missing predicate")?;
            let target = words.next().ok_or("missing target")?;
            rule.push((
                index.parse().map_err(|_| "invalid dependency")?,
                Test::parse(op, target)?,
            ));
        }
        engine.register(rule)?;
    }
    if engine.states().is_empty() {
        return Err("no claims");
    }
    output
        .write_all(engine.states())
        .and_then(|_| writeln!(output))
        .and_then(|_| output.flush())
        .map_err(|_| "write failed")?;
    let mut patch = Vec::new();
    loop {
        let line = next()?;
        match line.as_str() {
            "end" if patch.is_empty() => return Ok(()),
            "apply" => {
                let dirty = engine.update(&patch)?;
                writeln!(output, "{}", dirty.len()).map_err(|_| "write failed")?;
                for i in dirty {
                    writeln!(output, "{i} {}", char::from(engine.states()[i]))
                        .map_err(|_| "write failed")?;
                }
                output.flush().map_err(|_| "write failed")?;
                patch.clear();
            }
            _ => {
                let (key, token) = line.split_once(' ').ok_or("invalid patch")?;
                patch.push((
                    key.parse().map_err(|_| "invalid observation")?,
                    Value::parse(token)?,
                ));
            }
        }
    }
}

fn benchmark() -> Result<(), &'static str> {
    const OBS: usize = 100_000;
    const RULES: usize = 1_000_000;
    let start = Instant::now();
    let mut engine = Engine::new(vec![Value::Int(1); OBS]);
    for i in 0..RULES {
        engine.register(vec![(i % OBS, Test::AtLeast(Value::Int(2)))])?;
    }
    let build = start.elapsed().as_micros();
    let patch: Vec<_> = (0..OBS).step_by(1000).map(|i| (i, Value::Int(2))).collect();
    let start = Instant::now();
    let dirty = engine.update(&patch)?;
    let update = start.elapsed().as_micros();
    let start = Instant::now();
    if !engine.agrees_with_full_scan() || dirty.len() != 1000 {
        return Err("incremental/full mismatch");
    }
    let full = start.elapsed().as_micros();
    println!(
        r#"{{"synthetic":true,"rules":{RULES},"observations":{OBS},"changed":{},"rechecked":{},"build_us":{build},"incremental_us":{update},"full_scan_us":{full},"agrees":true}}"#,
        patch.len(),
        dirty.len()
    );
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let result = if args.is_empty() {
        run()
    } else if args == ["--decisions"] {
        // One byte per comparison. Used to compare native, WASM and Python.
        for op in 0..=9 {
            for a in 0..=4 {
                for b in 0..=4 {
                    let n = biomount_claim_engine::bm_decide(op, a, b);
                    io::stdout().write_all(&[n as u8]).expect("write failed");
                }
            }
        }
        Ok(())
    } else if args == ["--benchmark"] {
        benchmark()
    } else {
        Err("usage: biomount-claim-engine [--benchmark | --decisions]")
    };
    if let Err(error) = result {
        eprintln!("claim engine: {error}");
        std::process::exit(2);
    }
}
