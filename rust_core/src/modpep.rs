use std::collections::HashSet;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::slice;
use std::str;

/// Exact `ArrayUtils.FloorIndex(double[] a, double x)`: largest index `i` with `a[i] <= x`, or `-1`.
#[inline]
fn floor_index_f64(a: &[f64], x: f64) -> i64 {
    if a.is_empty() || x < a[0] {
        return -1;
    }
    let mut lo = 0usize;
    let mut hi = a.len();
    while lo + 1 < hi {
        let mid = (lo + hi) >> 1;
        if a[mid] <= x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo as i64
}

#[inline]
fn floor_index_i64(a: &[i64], x: i64) -> usize {
    if a.len() <= 1 || x <= a[0] {
        return 0;
    }
    let mut lo = 0usize;
    let mut hi = a.len();
    while lo + 1 < hi {
        let mid = (lo + hi) >> 1;
        if a[mid] <= x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Exact binary lower-bound replacement for `ModifiedPeptideSet.MoveToMass`:
/// matches `for (num = position / binSize; num < masses.Length - 1 && masses[num] < mass; num++) {} num--;`
#[no_mangle]
pub unsafe extern "C" fn mq_rust_lower_bound_mass(
    masses_ptr: *const f64,
    masses_len: i64,
    start_bin: i64,
    target_mass: f64,
) -> i64 {
    if masses_ptr.is_null() || masses_len <= 0 {
        return 0;
    }
    let masses = slice::from_raw_parts(masses_ptr, masses_len as usize);
    let mut lo = if start_bin < 0 { 0usize } else { start_bin as usize };
    let mut hi = (masses_len as usize) - 1;
    if lo > hi {
        lo = hi;
    }
    while lo < hi {
        let mid = lo + ((hi - lo) >> 1);
        if *masses.get_unchecked(mid) < target_mass {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if lo == 0 {
        0
    } else {
        (lo - 1) as i64
    }
}

/// Zero-allocation native Rust 20-byte shard scanner replacing `ModifiedPeptideSet.GetPeptideIndices`
/// + `GetPeptidesInRange` + `GetPeptidesInBin`.
/// Reads raw 20-byte `(i64 peptideIndex, f64 mass, i32 modHash)` records directly from `modPeptides{i}`
/// without allocating millions of managed `DatabaseModifiedPeptidePair` heap objects.
/// Returns the number of unique sorted peptide indices written to `out_indices` (`-1` on I/O error).
#[no_mangle]
pub unsafe extern "C" fn mq_rust_collect_peptide_indices(
    folder_utf8: *const u8,
    folder_len: i32,
    max_entries: i32,
    min_masses_ptr: *const f64,
    max_masses_ptr: *const f64,
    ranges_len: i32,
    query_mass: f64,
    bin_masses_ptr: *const f64,
    bin_masses_len: i32,
    counts_ptr: *const i64,
    index_lengths_ptr: *const i64,
    index_floors_ptr: *const i64,
    n_shards: i32,
    bin_size: i64,
    out_indices: *mut i64,
) -> i32 {
    if folder_utf8.is_null()
        || folder_len <= 0
        || max_entries <= 0
        || min_masses_ptr.is_null()
        || max_masses_ptr.is_null()
        || ranges_len <= 0
        || bin_masses_ptr.is_null()
        || bin_masses_len <= 0
        || n_shards <= 0
        || bin_size <= 0
        || out_indices.is_null()
    {
        return -1;
    }

    let folder_bytes = slice::from_raw_parts(folder_utf8, folder_len as usize);
    let folder = match str::from_utf8(folder_bytes) {
        Ok(s) => s,
        Err(_) => return -1,
    };

    let nr = ranges_len as usize;
    let min_masses = slice::from_raw_parts(min_masses_ptr, nr);
    let max_masses = slice::from_raw_parts(max_masses_ptr, nr);
    let bin_masses = slice::from_raw_parts(bin_masses_ptr, bin_masses_len as usize);
    let ns = n_shards as usize;
    let counts = slice::from_raw_parts(counts_ptr, ns);
    let index_lengths = slice::from_raw_parts(index_lengths_ptr, ns);
    let index_floors = slice::from_raw_parts(index_floors_ptr, ns);

    let max_cap = max_entries as usize;
    let mut seen: HashSet<i64> = HashSet::with_capacity(max_cap.min(65536));
    let mut files: Vec<Option<File>> = (0..ns).map(|_| None).collect();
    let mut raw_buf: Vec<u8> = Vec::new();

    // Exact match for `int num = ArrayUtils.FloorIndex(minMasses, mass);`
    let start_r_i64 = floor_index_f64(min_masses, query_mass);
    if start_r_i64 < 0 {
        return -1; // Fall back to stock if FloorIndex == -1
    }
    let start_r = start_r_i64 as usize;

    'outer: for r in start_r..nr {
        let lo_m = if r == start_r { query_mass } else { min_masses[r] };
        let hi_m = max_masses[r];
        let needed = (max_cap - seen.len()) as i64;
        if needed <= 0 {
            break;
        }

        let mut b_start = floor_index_f64(bin_masses, lo_m);
        if b_start == -1 {
            b_start = 0;
        }
        let b_end = floor_index_f64(bin_masses, hi_m);
        if b_end < b_start {
            continue;
        }

        // Emulate GetPeptidesInRange(lo_m, hi_m, needed) + foreach inserting into HashSet
        let mut range_collected = 0i64;
        let mut range_peps: Vec<i64> = Vec::new();

        for b in b_start..=b_end {
            let shard = floor_index_i64(index_floors, b);
            if files[shard].is_none() {
                let p = format!("{}/modPeptides{}", folder, shard);
                match File::open(&p) {
                    Ok(f) => files[shard] = Some(f),
                    Err(_) => return -1,
                }
            }
            let f = files[shard].as_mut().unwrap();
            let local_bin = b - index_floors[shard];
            let n_recs = if local_bin < index_lengths[shard] - 1 {
                bin_size
            } else {
                counts[shard] - bin_size * local_bin
            };
            if n_recs <= 0 {
                continue;
            }
            let byte_offset = (bin_size as u64) * 20 * (local_bin as u64);
            let byte_len = (n_recs as usize) * 20;
            if f.seek(SeekFrom::Start(byte_offset)).is_err() {
                return -1;
            }
            if raw_buf.len() < byte_len {
                raw_buf.resize(byte_len, 0);
            }
            if f.read_exact(&mut raw_buf[..byte_len]).is_err() {
                return -1;
            }

            for rec in raw_buf[..byte_len].chunks_exact(20) {
                let pep_idx = i64::from_le_bytes(rec[0..8].try_into().unwrap());
                let mass = f64::from_le_bytes(rec[8..16].try_into().unwrap());
                if mass >= lo_m && mass <= hi_m {
                    range_peps.push(pep_idx);
                    range_collected += 1;
                }
            }
            if range_collected >= needed {
                break;
            }
        }

        for pep_idx in range_peps {
            seen.insert(pep_idx);
            if seen.len() >= max_cap {
                break 'outer;
            }
        }
    }

    let mut out_vec: Vec<i64> = seen.into_iter().collect();
    out_vec.sort_unstable();
    let len = out_vec.len();
    slice::from_raw_parts_mut(out_indices, len).copy_from_slice(&out_vec);
    len as i32
}

/// Sequential 1 MB buffered scan of 20-byte modified-peptide shard file `path`
/// sampling `mass` at indices `0, bin_size, 2 * bin_size, ...` into `out_masses`.
/// Returns number of sampled bins written (`-1` on error).
#[no_mangle]
pub unsafe extern "C" fn mq_rust_sample_shard_masses(
    path_utf8: *const u8,
    path_len: i32,
    record_count: i64,
    bin_size: i64,
    out_masses: *mut f64,
    expected_bins: i64,
) -> i64 {
    if path_utf8.is_null() || path_len <= 0 || record_count <= 0 || bin_size <= 0 || out_masses.is_null() {
        return -1;
    }
    let path_str = match str::from_utf8(slice::from_raw_parts(path_utf8, path_len as usize)) {
        Ok(s) => s,
        Err(_) => return -1,
    };
    let mut f = match File::open(path_str) {
        Ok(file) => file,
        Err(_) => return -1,
    };

    const CHUNK_RECS: usize = 65536; // 1.31 MB sequential buffer
    let mut buf = vec![0u8; CHUNK_RECS * 20];
    let out = slice::from_raw_parts_mut(out_masses, expected_bins as usize);

    let mut pos = 0i64;
    let mut next = 0i64;
    let mut dst = 0usize;

    while pos < record_count {
        let take = ((record_count - pos) as usize).min(CHUNK_RECS);
        if f.read_exact(&mut buf[..take * 20]).is_err() {
            return -1;
        }
        let end_pos = pos + (take as i64);
        while next < end_pos {
            let off = ((next - pos) as usize) * 20 + 8;
            if dst >= out.len() {
                return -1;
            }
            out[dst] = f64::from_le_bytes(buf[off..off + 8].try_into().unwrap());
            dst += 1;
            next += bin_size;
        }
        pos = end_pos;
    }

    if (dst as i64) != expected_bins {
        return -1;
    }
    dst as i64
}
