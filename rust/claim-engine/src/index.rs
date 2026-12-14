//! Read-only inverted index over snapshot dependency digests. No rule or evidence evaluation.
//! The host must authenticate the complete file before trusting its identity.
use std::slice;

const HEADER: usize = 116;
const ENTRY: usize = 36;

fn number(field: &[u8]) -> usize {
    u32::from_be_bytes(field.try_into().expect("fixed-width field")) as usize
}

pub struct Index<'a> {
    directory: &'a [u8],
    postings: &'a [u8],
    claims: usize,
}

impl<'a> Index<'a> {
    fn layout(raw: &'a [u8]) -> Option<Self> {
        if raw.len() < HEADER || raw.len() > 256 << 20 || &raw[..8] != b"BMIDX001" {
            return None;
        }
        let claims = number(&raw[104..108]);
        let keys = number(&raw[108..112]);
        let edges = number(&raw[112..116]);
        let start = HEADER.checked_add(keys.checked_mul(ENTRY)?)?;
        if claims == 0
            || keys == 0
            || claims > edges
            || edges > 16_000_000
            || start.checked_add(edges.checked_mul(4)?)? != raw.len()
        {
            return None;
        }
        Some(Self {
            directory: &raw[HEADER..start],
            postings: &raw[start..],
            claims,
        })
    }

    fn end(&self, i: usize) -> usize {
        if i == 0 {
            0
        } else {
            number(&self.directory[i * ENTRY - 4..i * ENTRY])
        }
    }

    fn range(&self, i: usize) -> Option<&'a [u8]> {
        let start = self.end(i).checked_mul(4)?;
        let end = self.end(i + 1).checked_mul(4)?;
        if start >= end {
            return None;
        }
        self.postings.get(start..end)
    }

    /// Validate total coverage, strictly sorted digests and canonical posting lists.
    pub fn open(raw: &'a [u8]) -> Option<Self> {
        let index = Self::layout(raw)?;
        let mut seen = vec![false; index.claims];
        let mut prev = None;
        for (i, entry) in index.directory.chunks_exact(ENTRY).enumerate() {
            let digest = &entry[..32];
            if prev.is_some_and(|p| p >= digest) {
                return None;
            }
            prev = Some(digest);
            let mut last = None;
            for item in index.range(i)?.chunks_exact(4) {
                let n = number(item);
                if last.is_some_and(|m| m >= n) {
                    return None;
                }
                *seen.get_mut(n)? = true;
                last = Some(n);
            }
        }
        if index.end(index.directory.len() / ENTRY) != index.postings.len() / 4
            || seen.contains(&false)
        {
            return None;
        }
        Some(index)
    }

    /// Union of affected zero-based claim ordinals. Unknown keys fail closed.
    pub fn affected(&self, keys: &[u8]) -> Option<Vec<u32>> {
        if keys.is_empty() || keys.len() % 32 != 0 || keys.len() > 32 * 65_536 {
            return None;
        }
        let mut result = Vec::new();
        let mut previous = None;
        for key in keys.chunks_exact(32) {
            if previous.is_some_and(|p| p >= key) {
                return None;
            }
            previous = Some(key);
            let (mut lo, mut hi) = (0, self.directory.len() / ENTRY);
            while lo < hi {
                let mid = (lo + hi) / 2;
                if &self.directory[mid * ENTRY..mid * ENTRY + 32] < key {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            if self.directory.get(lo * ENTRY..lo * ENTRY + 32)? != key {
                return None;
            }
            let rows = self.range(lo)?;
            if result.len() + rows.len() / 4 > self.postings.len() / 4 {
                return None;
            }
            for item in rows.chunks_exact(4) {
                let n = number(item);
                if n >= self.claims {
                    return None;
                }
                result.push(n as u32);
            }
        }
        result.sort_unstable();
        result.dedup();
        Some(result)
    }
}

/// With key_len=0 perform full validation. Otherwise return the required number of
/// output slots, writing the entire union only if it fits. Return -1 on rejection.
///
/// # Safety
/// The caller must supply readable, immutable byte ranges of the indicated lengths.
/// Nonzero capacity requires a distinct, writable, aligned buffer of that many u32s.
/// Call with key_len=0 once before querying the same immutable bytes.
#[no_mangle]
pub unsafe extern "C" fn biomount_claim_query_v1(
    raw: *const u8,
    len: usize,
    keys: *const u8,
    key_len: usize,
    out: *mut u32,
    capacity: usize,
) -> isize {
    if raw.is_null() || len > 256 << 20 || key_len > 32 * 65_536 {
        return -1;
    }
    // SAFETY: input lifetimes and alignment are guaranteed by the caller as above.
    let raw = unsafe { slice::from_raw_parts(raw, len) };
    if key_len == 0 {
        return if Index::open(raw).is_some() { 0 } else { -1 };
    }
    if keys.is_null() || (capacity != 0 && out.is_null()) {
        return -1;
    }
    let keys = unsafe { slice::from_raw_parts(keys, key_len) };
    let Some(ids) = Index::layout(raw).and_then(|idx| idx.affected(keys)) else {
        return -1;
    };
    if ids.len() <= capacity && !ids.is_empty() {
        // SAFETY: the destination is a disjoint caller-provided array of capacity u32s.
        unsafe {
            std::ptr::copy_nonoverlapping(ids.as_ptr(), out, ids.len());
        }
    }
    ids.len() as isize
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Vec<u8> {
        let mut raw = vec![0; 104];
        raw[..8].copy_from_slice(b"BMIDX001");
        for value in [3u32, 2, 4] {
            raw.extend(value.to_be_bytes());
        }
        for key in [1u8, 2] {
            raw.extend([key; 32]);
            raw.extend((u32::from(key) * 2).to_be_bytes());
        }
        for row in [0u32, 1, 1, 2] {
            raw.extend(row.to_be_bytes());
        }
        raw
    }

    #[test]
    fn union_and_capacity() {
        let raw = fixture();
        let index = Index::open(&raw).unwrap();
        assert_eq!(index.affected(&[2; 32]), Some(vec![1, 2]));
        assert_eq!(index.affected(&[0; 32]), None);
        let keys = [[1u8; 32], [2; 32]].concat();
        assert_eq!(index.affected(&keys), Some(vec![0, 1, 2]));
        let mut slot = 77u32;
        let n = unsafe {
            biomount_claim_query_v1(
                raw.as_ptr(),
                raw.len(),
                keys.as_ptr(),
                keys.len(),
                &mut slot,
                1,
            )
        };
        assert_eq!((n, slot), (3, 77));
    }

    #[test]
    fn reject_malformed_layout_and_rows() {
        let raw = fixture();
        for len in 0..raw.len() {
            assert!(Index::open(&raw[..len]).is_none());
        }
        for pos in [0, 104, 108, 112, 116, 148, 184, 188, 200] {
            let mut altered = raw.clone();
            altered[pos] = 255;
            assert!(Index::open(&altered).is_none());
        }
    }
}
