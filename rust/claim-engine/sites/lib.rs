//! Optional radar-only prefilter. Every possible site or annotation hit, header,
//! unsupported record and parser error goes through the regular VCF parser.
#[path = "../src/radar.rs"]
mod index;
use sha2::{Digest, Sha256};

fn allele(s: &[u8]) -> bool {
    (1..=200).contains(&s.len()) && s.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

fn number(bytes: &[u8]) -> Option<u64> {
    bytes.iter().all(u8::is_ascii_digit).then_some(())?;
    std::str::from_utf8(bytes).ok()?.parse().ok()
}

// A leading byte 1 selects delta_shards.ordered. Older filters reject this
// prefix rather than probing an ordered index with the SHA-only layout.
fn layout(prefix: &[u8]) -> Option<(&[u8], Option<u64>)> {
    let tagged = prefix.strip_prefix(&[1]);
    let raw = tagged.unwrap_or(prefix);
    let (month, assembly) = match raw {
        [_, _, _, _, b'-', _, _, b'|', build @ ..] => {
            let y = number(&raw[..4])?;
            let m = number(&raw[5..7])?;
            if y < 1000 || !(1..=12).contains(&m) {
                return None;
            }
            (y * 12 + m, build)
        }
        build => (0, build),
    };
    let build = match assembly {
        b"GRCh37:" => 0,
        b"GRCh38:" => 1,
        _ => return None,
    };
    Some((raw, tagged.map(|_| (month << 40) | (build << 39))))
}

// These keys share neither the assembly nor the date namespace of a genomic
// site. Preserve all possible matches, including hash collisions. The caller
// still checks the full keys and their relationship to the site.
fn alias_absent(index: &[u8], ordered: bool, tag: &[u8], value: &[u8]) -> bool {
    let mut digest = Sha256::new();
    digest.update(tag);
    digest.update(value);
    let hash = u64::from_be_bytes(digest.finalize()[..8].try_into().unwrap());
    let key = if ordered { hash | 1 << 63 } else { hash };
    index::search(index, key) == -1
}

// Numeric IDs on ClinVar rows allow an identity check on a matching site.
// They do not themselves generate site findings (see radar._matches). In the
// following closed subset of INFO, only ALLELEID and CLNHGVS can produce
// additional lookup keys. Do not infer either of them from the numeric ID.
fn clinical_miss(index: &[u8], ordered: bool, id: &[u8], info: &[u8]) -> bool {
    if !(1..=12).contains(&id.len())
        || id[0] == b'0'
        || !id.iter().all(u8::is_ascii_digit)
        || !info.iter().all(u8::is_ascii_graphic)
    {
        return false;
    }
    let mut seen = [&b""[..]; 48];
    let mut allele_id = false;
    for (i, item) in info.split(|b| *b == b';').enumerate() {
        let Some(at) = item.iter().position(|b| *b == b'=') else {
            return false;
        };
        let (key, value) = (&item[..at], &item[at + 1..]);
        if i >= seen.len() || seen[..i].contains(&key) || value.is_empty() {
            return false;
        }
        seen[i] = key;
        match key {
            b"ALLELEID" => {
                allele_id = true;
                if value.len() > 12
                    || value[0] == b'0'
                    || !value.iter().all(u8::is_ascii_digit)
                    || !alias_absent(index, ordered, b"ALLELEID:", value)
                {
                    return false;
                }
            }
            b"CLNHGVS" => {
                // The Python parser unquotes encoded values and validates
                // contigs. Only probe the unmodified, single-valued form.
                if !value.starts_with(b"NC_")
                    || value.iter().any(|b| matches!(b, b'%' | b',' | b'|' | b'='))
                    || !alias_absent(index, ordered, b"CLNHGVS:", value)
                {
                    return false;
                }
            }
            b"CLNSIG" | b"AF_ESP" | b"AF_EXAC" | b"AF_TGP" | b"CLNDN" | b"CLNDNINCL"
            | b"CLNDISDB" | b"CLNDISDBINCL" | b"CLNREVSTAT" | b"CLNSIGCONF" | b"CLNSIGINCL"
            | b"CLNSIGSCV" | b"CLNVC" | b"CLNVCSO" | b"CLNVI" | b"DBVARID" | b"GENEINFO"
            | b"MC" | b"ONCDN" | b"ONCDNINCL" | b"ONCDISDB" | b"ONCDISDBINCL" | b"ONC"
            | b"ONCINCL" | b"ONCREVSTAT" | b"ONCSCV" | b"ONCCONF" | b"ORIGIN" | b"RS"
            | b"SCIDN" | b"SCIDNINCL" | b"SCIDISDB" | b"SCIDISDBINCL" | b"SCIREVSTAT" | b"SCI"
            | b"SCIINCL" | b"SCISCV" => {}
            // Includes CSQ, ANN, VCV, VRS_ID, VariationID and future fields.
            _ => return false,
        }
    }
    allele_id
}

/// Return the site key only if no independent annotation needs Python.
fn site_probe((prefix, ordered): (&[u8], Option<u64>), row: &[u8], index: &[u8]) -> Option<u64> {
    let mut fields = row
        .strip_suffix(b"\r")
        .unwrap_or(row)
        .split(|b| *b == b'\t');
    let chrom = fields.next()?;
    let chrom = chrom.strip_prefix(b"chr").unwrap_or(chrom);
    let pos = fields.next()?;
    let id = fields.next()?;
    let reference = fields.next()?;
    let alternate = fields.next()?;
    if !matches!(
        chrom,
        [b'1'..=b'9'] | [b'1', b'0'..=b'9'] | [b'2', b'0'..=b'2'] | b"X" | b"Y" | b"MT"
    ) || !(1..=9).contains(&pos.len())
        || pos[0] == b'0'
        || !pos.iter().all(u8::is_ascii_digit)
        || reference == alternate
        || !allele(reference)
        || !allele(alternate)
        || fields.next()? != b"."
        || !matches!(fields.next()?, b"." | b"PASS")
    {
        return None;
    }
    let info = fields.next()?;
    let simple = info == b"."
        && (id == b"."
            || id
                .strip_prefix(b"rs")
                .is_some_and(|s| !s.is_empty() && s.iter().all(u8::is_ascii_digit)));
    if fields.next().is_some() || !(simple || clinical_miss(index, ordered.is_some(), id, info)) {
        return None;
    }
    if let (Some(base), [r], [a]) = (ordered, reference, alternate) {
        let contig = match chrom {
            b"X" => 23,
            b"Y" => 24,
            b"MT" => 25,
            _ => number(chrom)?,
        };
        let code = |b| b"ACGT".iter().position(|c| c == b).map(|i| i as u64);
        return Some(base | (contig << 34) | (number(pos)? << 4) | (code(r)? << 2) | code(a)?);
    }
    let mut digest = Sha256::new();
    digest.update(prefix);
    digest.update(chrom);
    for field in [pos, reference, alternate] {
        digest.update(b"-");
        digest.update(field);
    }
    let hash = u64::from_be_bytes(digest.finalize()[..8].try_into().ok()?);
    Some(if ordered.is_some() {
        hash | (1 << 63)
    } else {
        hash
    })
}

// Complete LF-delimited rows only. A fingerprint collision always keeps the row.
fn select(index: &[u8], prefix: &[u8], data: &[u8], out: &mut [u32]) -> Option<usize> {
    let prefix = layout(prefix)?;
    let mut retained = 0;
    let mut start = 0;
    for (line, row) in data.strip_suffix(b"\n")?.split(|b| *b == b'\n').enumerate() {
        let end = start + row.len();
        if !site_probe(prefix, row, index).is_some_and(|hash| index::search(index, hash) == -1) {
            let i = 3 * retained;
            out.get_mut(i..i + 3)?
                .copy_from_slice(&[line as u32, start as u32, end as u32]);
            retained += 1;
        }
        start = end + 1;
    }
    Some(retained)
}

/// Write (zero-based line, start, end before LF) triples. Return the number of
/// retained rows, or -1 to process the whole block with the regular parser.
///
/// # Safety
/// The caller provides three readable, immutable buffers and one aligned,
/// disjoint output of cap u32s, all live for this call. No pointer is retained.
#[no_mangle]
pub unsafe extern "C" fn bm_radar_filter_v1(
    index: *const u8,
    n: usize,
    prefix: *const u8,
    size: usize,
    data: *const u8,
    len: usize,
    out: *mut u32,
    cap: usize,
) -> i64 {
    if index.is_null()
        || n == 0
        || n > 256 << 20
        || n % 8 != 0
        || prefix.is_null()
        || !(7..=16).contains(&size)
        || data.is_null()
        || len == 0
        || len > 1 << 20
        || out.is_null()
        || cap > 3 << 20
    {
        return -1;
    }
    // SAFETY: checked length bounds, buffers borrowed according to the host contract.
    let count = unsafe {
        select(
            std::slice::from_raw_parts(index, n),
            std::slice::from_raw_parts(prefix, size),
            std::slice::from_raw_parts(data, len),
            std::slice::from_raw_parts_mut(out, cap),
        )
    };
    count.map_or(-1, |k| k as i64)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fingerprint(prefix: (&[u8], Option<u64>), row: &[u8]) -> Option<u64> {
        site_probe(prefix, row, &[])
    }

    #[test]
    fn key_encodings_match_the_published_index() {
        assert_eq!(
            fingerprint(
                layout(b"GRCh38:").unwrap(),
                b"chr1\t42\trs9\tA\tT\t.\tPASS\t.\r"
            ),
            Some(0x6e4291e321102cc2)
        );
        assert_eq!(
            fingerprint(
                layout(b"2026-11|GRCh37:").unwrap(),
                b"MT\t1\t.\tAT\tC\t.\t.\t."
            ),
            Some(0x16b6e2b532bf2082)
        );
    }

    #[test]
    fn ordered_words_match_the_bundled_catalog() {
        for (prefix, row, expected) in [
            (
                "\x01GRCh38:",
                "chr1\t42\trs9\tA\tT\t.\tPASS\t.\r",
                0x84000002a3,
            ),
            (
                "\x012026-11|GRCh37:",
                "MT\t1\t.\tAT\tC\t.\t.\t.",
                0x96b6e2b532bf2082,
            ),
            (
                "\x012026-11|GRCh37:",
                "MT\t999999999\t.\tC\tG\t.\t.\t.",
                0x5f0367b9ac9ff6,
            ),
            ("\x01GRCh37:", "X\t400\t.\tA\tC\t.\t.\t.", 0x5c00001901),
            ("\x01GRCh38:", "chrY\t40\t.\tT\tA\t.\t.\t.", 0xe00000028c),
        ] {
            assert_eq!(
                fingerprint(layout(prefix.as_bytes()).unwrap(), row.as_bytes()),
                Some(expected)
            );
        }
        for bad in ["\x02GRCh38:", "\x012026-00|GRCh38:", "\x01202a-11|GRCh38:"] {
            assert!(layout(bad.as_bytes()).is_none());
        }
    }

    #[test]
    fn absence_requires_a_simple_verified_key() {
        let mut out = [0u32; 9];
        let hit = 0x6e4291e321102cc2_u64.to_be_bytes();
        let data = b"1\t41\t.\tA\tT\t.\t.\t.\n1\t42\t.\tA\tT\t.\t.\t.\n\nother\n";
        assert_eq!(select(&hit, b"GRCh38:", data, &mut out), Some(3));
        assert_eq!([out[0], out[3], out[6]], [1, 2, 3]);
        assert_eq!(
            &data[out[1] as usize..out[2] as usize],
            b"1\t42\t.\tA\tT\t.\t.\t."
        );
        assert_eq!(select(&hit, b"GRCh38:", data, &mut out[..8]), None);
        assert_eq!(select(&hit, b"GRCh38:", b"partial", &mut out), None);
        assert_eq!(select(&hit, b"unknown", data, &mut out), None);
    }

    #[test]
    fn numeric_rows_keep_all_annotation_candidates_in_both_layouts() {
        let row = b"1\t42\t123\tA\tT\t.\tPASS\tALLELEID=81;CLNHGVS=NC_000001.11:g.42A>T;CLNSIG=Benign;ORIGIN=1\r\n";
        let reordered = b"1\t42\t123\tA\tT\t.\tPASS\tAF_EXAC=0.001;ORIGIN=1;CLNSIG=Benign;CLNHGVS=NC_000001.11:g.42A>T;ALLELEID=81\n";
        let missing = b"1\t42\t123\tA\tT\t.\tPASS\tAF_EXAC=0.001;ORIGIN=1;CLNSIG=Benign\n";
        let mut slots = [0u32; 3];
        // Values from delta_shards.fingerprint / ordered. The date prefix
        // belongs only to the site. Aliases stay global.
        for (prefix, keys) in [
            (
                &b"GRCh38:"[..],
                [
                    0x6e4291e321102cc2_u64,
                    0x6dfd8073d2f8853a,
                    0x44def35a1ec27819,
                ],
            ),
            (
                &b"\x012026-11|GRCh38:"[..],
                [0x5f0384000002a3, 0xedfd8073d2f8853a, 0xc4def35a1ec27819],
            ),
        ] {
            assert_eq!(select(&[0; 8], prefix, row, &mut slots), Some(0));
            assert_eq!(select(&[0; 8], prefix, reordered, &mut slots), Some(0));
            assert_eq!(select(&[0; 8], prefix, missing, &mut slots), Some(1));
            for key in keys {
                assert_eq!(select(&key.to_be_bytes(), prefix, row, &mut slots), Some(1));
                assert_eq!(
                    select(&key.to_be_bytes(), prefix, reordered, &mut slots),
                    Some(1)
                );
            }
        }
    }

    #[test]
    fn ambiguous_ids_annotations_and_parser_errors_are_never_filtered() {
        for suffix in [
            "VCV=VCV000000003",
            "VariationID=1",
            "VRS_ID=ga4gh:VA.12345",
            "CSQ=foo",
            "ANN=G",
            "ALLELEID=18",
            "CLNSIG=x;CLNSIG=y",
            "CLNHGVS=NC_000001.11:g.42A%3ET",
            "CLNHGVS=NC_10,NC_11",
            "CLNHGVS=NC_01;CLNHGVS=NC_02",
            "CLNSIG=",
            "CLNDN=x\tGT\t1",
            "NEW_FIELD=1",
            "CLNSIG",
            "",
            " ;",
            "OTHER=à",
        ] {
            let row = format!("1\t42\t123\tA\tT\t.\t.\tALLELEID=81;{suffix}\n");
            assert_eq!(
                select(&[0; 8], b"GRCh38:", row.as_bytes(), &mut [0; 3]),
                Some(1)
            );
        }
    }

    #[test]
    fn malformed_or_annotated_records_go_to_the_regular_parser() {
        for row in [
            "1\t01\t.\tA\tC\t.\t.\t.",
            "1\t1\t.\tA\tA\t.\t.\t.",
            "1\t1\t.\tA\tC,G\t.\t.\t.",
            "1\t1\t.\tA\tC\t.\t.\tVCV=99",
            "1\t1\tVCV1\tA\tC\t.\t.\t.",
            "1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1",
            "chr23\t1\t.\tA\tC\t.\t.\t.",
            "1\t1\t.\tA\tC\t.\t.\t.\t",
            "1\t1\t.\tA\tC\t.\t.",
        ] {
            for prefix in ["GRCh38:", "\x01GRCh38:"] {
                assert!(fingerprint(layout(prefix.as_bytes()).unwrap(), row.as_bytes()).is_none());
            }
        }
    }
}
