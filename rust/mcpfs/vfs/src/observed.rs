//! Volatile per-mount observations of completed VFS operations. Never a citation.
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256, digest::Output};

use crate::{ToolOutput, ToolStatus};

const RESOURCES: usize = 8192;
const TOOLS: usize = 4096;
const STREAM_BYTES: usize = 16 * 1024 * 1024;
const START: &[u8] = b"{\"event\":\"start\",\"seq\":0,\"format\":\"biomount.observed.v1\",\"scope\":\"vfs_calls_only\"}\n";
const MID: &[u8] = b"],\"tools\":[";
const END: &[u8] = b"]}\n";
// Give every handle its original allowance. Sparse readers can borrow more
// slots from the mount, without allocating thousands of ranges for every open.
const BASE_RANGES: usize = 32;
const SHARED_RANGES: usize = 16_384;
const HANDLE_RANGES: usize = 4096;

#[derive(Default)]
pub(crate) struct Observed(Mutex<Journal>);

#[derive(Default)]
struct Journal {
    resources: BTreeMap<u64, Resource>,
    extra_ranges: usize,
    tools: Vec<Arc<[u8]>>,
    row_bytes: usize,
    generation: u64,
    events: Vec<Arc<[u8]>>,
    event_bytes: usize,
    overflow: bool,
    cache: [Option<Arc<[u8]>>; 2],
    dropped_resources: u64,
    dropped_tools: u64,
    truncated: bool,
}

impl Journal {
    fn prefix(&self) -> String {
        format!(
            r#"{{"format":"biomount.observed.v1","scope":"vfs_calls_only","dropped_resources":{},"dropped_tools":{},"truncated":{},"resources":["#,
            self.dropped_resources, self.dropped_tools, self.truncated
        )
    }

    fn len(&self, stream: bool) -> usize {
        if stream {
            START.len() + self.event_bytes
        } else {
            self.prefix().len()
                + MID.len()
                + END.len()
                + self.row_bytes
                + self.resources.len().saturating_sub(1)
                + self.tools.len().saturating_sub(1)
        }
    }

    // Only the changed resource is encoded on mutation. stat never scans the
    // journal and repeated opens share an immutable generation.
    fn update(&mut self, fh: u64) {
        let item = self.resources.get_mut(&fh).unwrap();
        self.row_bytes -= item.encoded.len();
        item.encoded = serde_json::to_vec(&item.render(fh)).unwrap().into();
        self.row_bytes += item.encoded.len();
    }

    fn append(&mut self, mut event: Value) {
        self.generation += 1;
        self.cache = [None, None];
        if self.overflow {
            return;
        }
        let seq = self.events.len() + 1;
        event["seq"] = json!(seq);
        let mut line = serde_json::to_vec(&event).unwrap();
        if self.truncated || self.event_bytes + line.len() + START.len() + 128 > STREAM_BYTES {
            self.overflow = true;
            self.truncated = true;
            line = serde_json::to_vec(&json!({"event":"truncated","seq":seq})).unwrap();
        }
        line.push(b'\n');
        self.event_bytes += line.len();
        self.events.push(line.into());
    }

    fn drop_resource(&mut self) {
        self.dropped_resources = self.dropped_resources.saturating_add(1);
        self.truncated = true;
        self.append(Value::default());
    }

    fn close(&mut self, fh: u64) {
        if let Some(r) = self.resources.get_mut(&fh)
            && !r.released
        {
            r.released = true;
            self.update(fh);
            self.append(json!({"event":"release","fh":fh}));
        }
    }
}

enum Source {
    Bytes { uri_sha256: String, sha256: String },
    Paged { projection_id: String },
}

struct Resource {
    encoded: Arc<[u8]>,
    source: Source,
    size: u64,
    released: bool,
    ranges: Vec<[u64; 2]>,
    overflow: bool,
}

impl Resource {
    // Return whether the snapshot row changed. Every successful nonempty
    // read still has an event even if it covered a previously visited range.
    fn record(&mut self, start: u64, len: usize, extra: &mut usize) -> bool {
        if self.overflow || len == 0 {
            return false;
        }
        // Count the actual returned slice, never the requested length. If the
        // adapter cannot account for a read, fail closed for this handle.
        let Some(end) = start.checked_add(len as u64).filter(|&n| n <= self.size) else {
            self.overflow = true;
            return true;
        };
        let ranges = &mut self.ranges;
        let first = ranges.partition_point(|r| r[1] < start);
        let last = ranges.partition_point(|r| r[0] <= end);
        if first == last {
            if ranges.len() == HANDLE_RANGES
                || (ranges.len() >= BASE_RANGES && *extra == SHARED_RANGES)
            {
                self.overflow = true;
                return true;
            }
            if ranges.len() >= BASE_RANGES {
                *extra += 1;
            }
            ranges.insert(first, [start, end]);
        } else {
            if first + 1 == last && ranges[first][0] <= start && ranges[first][1] >= end {
                return false;
            }
            let borrowed = ranges.len().saturating_sub(BASE_RANGES);
            ranges[first] = [ranges[first][0].min(start), ranges[last - 1][1].max(end)];
            ranges.drain(first + 1..last);
            *extra -= borrowed - ranges.len().saturating_sub(BASE_RANGES);
            // A sequence of grow/merge operations on different handles may
            // otherwise retain a large allocation for each sparse reader.
            if ranges.capacity() > 2 * ranges.len().max(BASE_RANGES) {
                ranges.shrink_to_fit();
            }
        }
        true
    }

    fn render(&self, fh: u64) -> Value {
        let state = if self.overflow {
            "coverage_overflow"
        } else if self.ranges.is_empty() {
            "open"
        } else if self.ranges == [[0, self.size]] {
            "byte_complete"
        } else {
            "observed_partial"
        };
        let mut row = json!({"fh": fh, "size": self.size, "released": self.released,
                             "ranges": self.ranges, "state": state});
        match &self.source {
            Source::Bytes { uri_sha256, sha256 } => {
                row["scope"] = json!("vfs_bytes");
                row["sha256"] = json!(sha256);
                row["uri_sha256"] = json!(uri_sha256);
            }
            Source::Paged { projection_id } => {
                row["scope"] = json!("paged_bytes");
                row["projection_id"] = json!(projection_id);
            }
        }
        row
    }
}

pub(crate) fn arguments(args: &Map<String, Value>) -> [u8; 32] {
    // Stream compact JSON directly into SHA-256. The map contains JSON values only.
    let mut hash = Sha256::new();
    serde_json::to_writer(&mut hash, args).expect("serializing JSON into a digest");
    hash.finalize().into()
}

impl Observed {
    fn insert(&self, fh: u64, size: u64, source: Source) {
        let mut j = self.0.lock().unwrap();
        if let Some(previous) = j.resources.get_mut(&fh) {
            // Never merge bytes belonging to two opens, even on handle wrap.
            previous.overflow = true;
            j.update(fh);
        }
        if j.resources.len() == RESOURCES || j.resources.contains_key(&fh) {
            j.drop_resource();
            return;
        }
        j.resources.insert(
            fh,
            Resource {
                encoded: Arc::default(),
                source,
                size,
                released: false,
                ranges: Vec::new(),
                overflow: false,
            },
        );
        j.update(fh);
        let item = j.resources[&fh].render(fh);
        j.append(json!({"event":"open","resource":item}));
    }

    pub(crate) fn open(&self, fh: u64, uri: &str, digest: &[u8; 32], size: u64) {
        self.insert(
            fh,
            size,
            Source::Bytes {
                uri_sha256: format!("{:x}", Sha256::digest(uri)),
                sha256: format!("{:x}", Output::<Sha256>::from(*digest)),
            },
        );
    }

    pub(crate) fn paged(&self, fh: u64, projection_id: &str, size: u64) {
        if projection_id.len() != 64 || !projection_id.bytes().all(|c| c.is_ascii_hexdigit()) {
            let mut j = self.0.lock().unwrap();
            j.drop_resource();
            return;
        }
        self.insert(
            fh,
            size,
            Source::Paged {
                projection_id: projection_id.into(),
            },
        );
    }

    pub(crate) fn read(&self, fh: u64, offset: u64, len: usize) {
        let mut j = self.0.lock().unwrap();
        let Journal {
            resources,
            extra_ranges,
            ..
        } = &mut *j;
        if let Some(r) = resources.get_mut(&fh) {
            if r.released {
                // A concurrent release beat an in-flight read. Never reopen it.
                j.truncated = true;
                j.append(Value::default());
                return;
            }
            if len == 0 {
                return;
            }
            let changed = r.record(offset, len, extra_ranges);
            if r.overflow {
                j.truncated = true;
            }
            if changed {
                j.update(fh);
            }
            j.append(json!({"event":"read","fh":fh,"offset":offset,"length":len}));
        }
    }

    pub(crate) fn release(&self, fh: u64) {
        self.0.lock().unwrap().close(fh);
    }

    pub(crate) fn clear_handles(&self) {
        let mut j = self.0.lock().unwrap();
        for fh in j.resources.keys().copied().collect::<Vec<_>>() {
            j.close(fh);
        }
    }

    pub(crate) fn tool(&self, fh: u64, name: &str, args_sha256: [u8; 32], out: &ToolOutput) {
        let status = match out.status {
            ToolStatus::Json => "json",
            ToolStatus::Text => "text",
            ToolStatus::Error => "error",
        };
        let entry = json!({
            "fh": fh, "status": status,
            "name_sha256": format!("{:x}", Sha256::digest(name)),
            "input_sha256": format!("{:x}", Output::<Sha256>::from(args_sha256)),
            "output_sha256": format!("{:x}", Sha256::digest(&out.bytes)),
        });
        let mut j = self.0.lock().unwrap();
        if j.tools.len() < TOOLS {
            let row = serde_json::to_vec(&entry).unwrap();
            j.row_bytes += row.len();
            j.tools.push(row.into());
        } else {
            j.dropped_tools = j.dropped_tools.saturating_add(1);
            j.truncated = true;
        }
        j.append(json!({"event":"tool","tool":entry}));
    }

    pub(crate) fn len(&self, stream: bool) -> usize {
        self.0.lock().unwrap().len(stream)
    }

    pub(crate) fn export(&self, stream: bool) -> Arc<[u8]> {
        let index = usize::from(stream);
        let j = self.0.lock().unwrap();
        if let Some(cached) = &j.cache[index] {
            return cached.clone();
        }
        let generation = j.generation;
        let size = j.len(stream);
        let (prefix, rows, tools) = if stream {
            (START.to_vec(), j.events.clone(), Vec::new())
        } else {
            (
                j.prefix().into_bytes(),
                j.resources.values().map(|r| r.encoded.clone()).collect(),
                j.tools.clone(),
            )
        };
        drop(j);
        let mut output = Vec::with_capacity(size);
        output.extend(prefix);
        for (i, row) in rows.iter().enumerate() {
            if !stream && i > 0 {
                output.push(b',');
            }
            output.extend_from_slice(row);
        }
        if !stream {
            output.extend_from_slice(MID);
            for (i, row) in tools.iter().enumerate() {
                if i > 0 {
                    output.push(b',');
                }
                output.extend_from_slice(row);
            }
            output.extend_from_slice(END);
        }
        debug_assert_eq!(output.len(), size);
        let bytes: Arc<[u8]> = output.into();
        let mut j = self.0.lock().unwrap();
        if j.generation == generation {
            j.cache[index] = Some(bytes.clone());
        }
        bytes
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn snapshot(log: &Observed) -> Value {
        serde_json::from_slice(&log.export(false)).unwrap()
    }

    #[test]
    fn ranges_are_per_handle_and_repeated_reads_do_not_fill_holes() {
        let log = Observed::default();
        for fh in [1, 2] {
            log.open(fh, "bio://private", &[42; 32], 10);
        }
        log.read(1, 10, 0);
        assert_eq!(snapshot(&log)["resources"][0]["state"], "open");
        for start in [7, 0, 1, 7, 6] {
            log.read(1, start, 3);
        }
        log.read(2, 4, 2);
        let entries = &snapshot(&log)["resources"];
        assert_eq!(entries[0]["state"], "observed_partial");
        assert_eq!(entries[0]["ranges"], json!([[0, 4], [6, 10]]));
        assert_eq!(entries[1]["ranges"], json!([[4, 6]]));
        log.read(1, 4, 2);
        log.release(1);
        let first = &snapshot(&log)["resources"][0];
        assert_eq!(first["state"], "byte_complete");
        assert_eq!(first["released"], true);
        assert_eq!(first["sha256"], "2a".repeat(32));
        assert_eq!(first["ranges"], json!([[0, 10]]));
        assert_eq!(snapshot(&log)["truncated"], false);
    }

    #[test]
    fn pages_have_ranges_but_never_claim_a_resource_digest() {
        let log = Observed::default();
        log.open(1, "empty", &[0; 32], 0);
        log.read(1, 0, 0);
        log.paged(2, &"e".repeat(64), 1);
        log.read(2, 0, 1);
        log.open(3, "other", &[3; 32], 4);
        log.clear_handles();
        log.read(3, 0, 4);
        let view = snapshot(&log);
        assert_eq!(view["truncated"], true);
        for row in view["resources"].as_array().unwrap() {
            assert_eq!(row["released"], true);
            if row["fh"] == 2 {
                assert_eq!(row["state"], "byte_complete");
            } else {
                assert_eq!(row["state"], "open");
            }
        }
        assert_eq!(view["resources"][1]["scope"], "paged_bytes");
        assert!(view["resources"][1].get("sha256").is_none());
        assert_eq!(view["resources"][1]["projection_id"], "e".repeat(64));
    }

    #[test]
    fn sparse_pages_keep_byte_exact_holes_and_return_merged_slots() {
        let log = Observed::default();
        log.paged(1, &"a".repeat(64), 256 * 65536);
        for i in (0..256).rev() {
            log.read(1, i * 65536, 1);
        }
        let view = snapshot(&log);
        assert_eq!(view["truncated"], false);
        let row = &view["resources"][0];
        assert_eq!(row["state"], "observed_partial");
        assert_eq!(row["ranges"].as_array().unwrap().len(), 256);
        assert_eq!(row["ranges"][200], json!([200 * 65536, 200 * 65536 + 1]));
        assert_eq!(log.0.lock().unwrap().extra_ranges, 256 - BASE_RANGES);
        log.read(1, 1, 256 * 65536 - 2);
        assert_eq!(log.0.lock().unwrap().extra_ranges, 0);
        assert_eq!(snapshot(&log)["resources"][0]["state"], "observed_partial");
        log.read(1, 256 * 65536 - 1, 1);
        assert_eq!(snapshot(&log)["resources"][0]["state"], "byte_complete");
        assert_eq!(log.len(false), log.export(false).len());
    }

    #[test]
    fn overflow_is_sticky() {
        let log = Observed::default();
        log.open(1, "fragmented", &[1; 32], 1024);
        // Simulate the rest of the mount holding all shared range slots.
        log.0.lock().unwrap().extra_ranges = SHARED_RANGES;
        for i in 0..BASE_RANGES {
            log.read(1, i as u64 * 2, 1);
        }
        assert_eq!(snapshot(&log)["truncated"], false);
        log.read(1, BASE_RANGES as u64 * 2, 1);
        log.read(1, 0, 1024);
        log.open(2, "overshoot", &[2; 32], 1024);
        log.read(2, u64::MAX, 1);
        log.open(3, "budget", &[3; 32], 10_000);
        {
            let mut j = log.0.lock().unwrap();
            let item = j.resources.get_mut(&3).unwrap();
            let mut extra = 0;
            for i in 0..HANDLE_RANGES {
                assert!(item.record(i as u64 * 2, 1, &mut extra));
            }
            assert_eq!(extra, HANDLE_RANGES - BASE_RANGES);
            assert!(!item.overflow);
            assert!(item.record(9000, 1, &mut extra));
            assert!(item.overflow);
            assert!(!item.record(0, 10000, &mut extra));
            j.update(3);
        }
        let view = snapshot(&log);
        assert_eq!(view["truncated"], true);
        for row in view["resources"].as_array().unwrap() {
            assert_eq!(row["state"], "coverage_overflow");
        }
    }

    #[test]
    fn separate_revisions_cannot_be_joined_by_reusing_a_handle() {
        let log = Observed::default();
        log.open(7, "record", &[1; 32], 4);
        log.read(7, 0, 2);
        log.open(7, "record", &[2; 32], 4);
        log.read(7, 2, 2);
        let view = snapshot(&log);
        assert_eq!(view["resources"][0]["state"], "coverage_overflow");
        assert_eq!(view["dropped_resources"], 1);
    }

    #[test]
    fn observations_exclude_raw_names_bodies_and_tool_arguments() {
        let log = Observed::default();
        log.open(1, "bio://gene/secret", &[0; 32], 1);
        let input = json!({"target":"secret"});
        let hash = arguments(input.as_object().unwrap());
        let out = ToolOutput {
            status: ToolStatus::Error,
            bytes: b"secret error".to_vec(),
        };
        log.tool(2, "secret-tool", hash, &out);
        let view = snapshot(&log);
        assert!(!view.to_string().contains("secret"));
        let row = &view["tools"][0];
        assert_eq!(row["status"], "error");
        assert_eq!(
            row["input_sha256"],
            format!("{:x}", Sha256::digest(input.to_string()))
        );
        assert_eq!(
            row["output_sha256"],
            format!("{:x}", Sha256::digest(&out.bytes))
        );
    }

    #[test]
    fn stat_is_incremental_and_export_is_pinned_to_a_generation() {
        let log = Observed::default();
        for stream in [true, false] {
            assert_eq!(log.len(stream), log.export(stream).len());
        }
        log.open(1, "secret", &[1; 32], 64);
        let opened = log.export(true);
        assert!(Arc::ptr_eq(&opened, &log.export(true)));
        log.read(1, 12, 20);
        log.release(1);
        let stream = log.export(true);
        assert!(stream.starts_with(&opened));
        assert!(!String::from_utf8_lossy(&stream).contains("secret"));
        for (i, line) in stream.split_inclusive(|v| *v == b'\n').enumerate() {
            let obj: Value = serde_json::from_slice(line).unwrap();
            assert_eq!(obj["seq"], i);
            assert_eq!(obj["event"], ["start", "open", "read", "release"][i]);
        }
        for stream in [false, true] {
            assert_eq!(log.len(stream), log.export(stream).len());
            assert!(Arc::ptr_eq(&log.export(stream), &log.export(stream)));
        }
    }

    #[test]
    fn dropping_later_entries_is_visible() {
        let log = Observed::default();
        let out = ToolOutput {
            status: ToolStatus::Json,
            bytes: b"{}".to_vec(),
        };
        for i in 0..=RESOURCES {
            log.open(i as u64, "u", &[1; 32], 1);
        }
        for i in 0..=TOOLS {
            log.tool(i as u64, "t", [32; 32], &out);
        }
        let view = snapshot(&log);
        assert_eq!(view["resources"].as_array().unwrap().len(), RESOURCES);
        assert_eq!(view["tools"].as_array().unwrap().len(), TOOLS);
        assert_eq!(view["dropped_resources"], 1);
        assert_eq!(view["dropped_tools"], 1);
        assert_eq!(view["truncated"], true);
    }
}
