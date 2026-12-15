//! Volatile per-mount observations of completed VFS operations. Never a citation.
use std::collections::BTreeMap;
use std::sync::Mutex;

use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256, digest::Output};

use crate::{ToolOutput, ToolStatus};

const RESOURCES: usize = 512;
const TOOLS: usize = 256;
const FRAGMENTS: usize = 32;

#[derive(Default)]
pub(crate) struct Observed(Mutex<Journal>);

#[derive(Default, Clone)]
struct Journal {
    resources: BTreeMap<u64, Resource>,
    tools: Vec<Value>,
    dropped_resources: u64,
    dropped_tools: u64,
    truncated: bool,
}

#[derive(Clone)]
enum Source {
    Bytes { uri_sha256: String, sha256: String },
    Paged { projection_id: String },
}

#[derive(Clone)]
struct Resource {
    source: Source,
    size: u64,
    released: bool,
    ranges: Vec<[u64; 2]>,
    overflow: bool,
}

impl Resource {
    fn record(&mut self, start: u64, len: usize) {
        if self.overflow || len == 0 || matches!(self.source, Source::Paged { .. }) {
            return;
        }
        // Count the actual returned slice, never the requested length. If the
        // adapter cannot account for a read, fail closed for this handle.
        let Some(end) = start.checked_add(len as u64).filter(|&n| n <= self.size) else {
            self.overflow = true;
            return;
        };
        let ranges = &mut self.ranges;
        let first = ranges.partition_point(|r| r[1] < start);
        let last = ranges.partition_point(|r| r[0] <= end);
        if first == last {
            if ranges.len() == FRAGMENTS {
                self.overflow = true;
                return;
            }
            ranges.insert(first, [start, end]);
        } else {
            ranges[first] = [ranges[first][0].min(start), ranges[last - 1][1].max(end)];
            ranges.drain(first + 1..last);
        }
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
                row["scope"] = json!("open_only");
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
        }
        if j.resources.len() == RESOURCES || j.resources.contains_key(&fh) {
            j.dropped_resources = j.dropped_resources.saturating_add(1);
            j.truncated = true;
            return;
        }
        j.resources.insert(
            fh,
            Resource {
                source,
                size,
                released: false,
                ranges: Vec::new(),
                overflow: false,
            },
        );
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
            j.truncated = true;
            j.dropped_resources = j.dropped_resources.saturating_add(1);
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
        if let Some(r) = j.resources.get_mut(&fh) {
            if r.released {
                // A concurrent release beat an in-flight read. Never reopen it.
                j.truncated = true;
                return;
            }
            r.record(offset, len);
            if r.overflow {
                j.truncated = true;
            }
        }
    }

    pub(crate) fn release(&self, fh: u64) {
        if let Some(r) = self.0.lock().unwrap().resources.get_mut(&fh) {
            r.released = true;
        }
    }

    pub(crate) fn clear_handles(&self) {
        for r in self.0.lock().unwrap().resources.values_mut() {
            r.released = true;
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
            j.tools.push(entry);
        } else {
            j.dropped_tools = j.dropped_tools.saturating_add(1);
            j.truncated = true;
        }
    }

    pub(crate) fn snapshot(&self) -> Vec<u8> {
        let j = self.0.lock().unwrap().clone();
        let resources: Vec<_> = j
            .resources
            .iter()
            .map(|(&fh, row)| row.render(fh))
            .collect();
        let mut bytes = serde_json::to_vec(&json!({
            "format": "biomount.observed.v1", "scope": "vfs_calls_only",
            "resources": resources, "tools": j.tools, "truncated": j.truncated,
            "dropped_resources": j.dropped_resources, "dropped_tools": j.dropped_tools,
        }))
        .unwrap();
        bytes.push(b'\n');
        bytes
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn snapshot(log: &Observed) -> Value {
        serde_json::from_slice(&log.snapshot()).unwrap()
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
    fn empty_paged_and_released_handles_never_gain_coverage() {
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
            assert_eq!(row["state"], "open");
        }
        assert_eq!(view["resources"][1]["scope"], "open_only");
        assert_eq!(view["resources"][1]["projection_id"], "e".repeat(64));
    }

    #[test]
    fn overflow_is_sticky() {
        let log = Observed::default();
        log.open(1, "fragmented", &[1; 32], 1024);
        for i in 0..=FRAGMENTS {
            log.read(1, i as u64 * 2, 1);
        }
        log.read(1, 0, 1024);
        log.open(2, "overshoot", &[2; 32], 1024);
        log.read(2, u64::MAX, 1);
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
