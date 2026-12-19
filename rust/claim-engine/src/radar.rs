//! Exact search over a host-owned mapping of big-endian 64-bit key fingerprints.
//! The host verifies the mapping digest and compares full keys in the selected page.

pub(super) fn search(bytes: &[u8], hash: u64) -> i64 {
    let (mut left, mut right) = (0, bytes.len() / 8);
    let needle = hash.to_be_bytes();
    while left < right {
        let mid = left + (right - left) / 2;
        match bytes[mid * 8..mid * 8 + 8].cmp(&needle) {
            std::cmp::Ordering::Less => left = mid + 1,
            std::cmp::Ordering::Greater => right = mid,
            std::cmp::Ordering::Equal => return mid as i64,
        }
    }
    -1
}

/// Return the ordinal, -1 for absence or -2 for an invalid buffer length.
///
/// # Safety
/// Caller owns one readable mapping of at least len bytes for the duration of
/// this call. It must neither mutate nor close it until the call returns.
#[no_mangle]
pub unsafe extern "C" fn bm_radar_find(ptr: *const u8, len: usize, hash: u64) -> i64 {
    if ptr.is_null() || len > 256 << 20 || len % 8 != 0 {
        return -2;
    }
    // SAFETY: the pinned host allocation is borrowed only during this call.
    search(unsafe { std::slice::from_raw_parts(ptr, len) }, hash)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mapped_ordinals() {
        let keys = [0, 1, 42, 1_u64 << 63, u64::MAX];
        let bytes: Vec<_> = keys.iter().flat_map(|x| x.to_be_bytes()).collect();
        for (i, hash) in keys.iter().enumerate() {
            assert_eq!(
                unsafe { bm_radar_find(bytes.as_ptr(), bytes.len(), *hash) },
                i as i64
            );
        }
        assert_eq!(search(&bytes, 2), -1);
        assert_eq!(search(&[], 0), -1);
        assert_eq!(unsafe { bm_radar_find(bytes.as_ptr(), 7, 0) }, -2);
    }
}
