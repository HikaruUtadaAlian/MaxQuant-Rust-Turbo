use std::fs::File;
use std::io::{BufRead, BufReader};
use std::slice;
use std::str;

/// Fast single-pass `.apl` precursor `(mz, charge)` scanner for `AndromedaAnalysis.GetMassRanges`.
/// Stock `GetMassRanges` parses EVERY MS2 peak (`Split('\t')` + 2x `double.Parse` + list resize)
/// across the entire `.apl` file solely to read `mz=` and `charge=` headers!
/// This scanner skips 98%+ of lines with a single leading-byte check (`b'm'`, `b'c'`, `b'p'`).
///
/// If `cap == 0` or `out_mz.is_null()`, returns the total entry count so caller can allocate exact arrays,
/// or caller can pass a generous buffer and re-call only if `returned_count > cap`.
#[no_mangle]
pub unsafe extern "C" fn mq_rust_scan_apl_precursors(
    path_utf8: *const u8,
    path_len: i32,
    out_mz: *mut f64,
    out_charge: *mut i32,
    cap: i32,
) -> i32 {
    if path_utf8.is_null() || path_len <= 0 {
        return -1;
    }
    let path_str = match str::from_utf8(slice::from_raw_parts(path_utf8, path_len as usize)) {
        Ok(s) => s,
        Err(_) => return -1,
    };
    let file = match File::open(path_str) {
        Ok(f) => f,
        Err(_) => return -1,
    };
    let mut reader = BufReader::with_capacity(131072, file);
    let mut line = Vec::with_capacity(256);

    let mut in_block = false;
    let mut cur_mz = 0.0_f64;
    let mut cur_charge = 0_i32;
    let mut count = 0usize;
    let max_cap = if cap > 0 && !out_mz.is_null() && !out_charge.is_null() {
        cap as usize
    } else {
        0usize
    };

    loop {
        line.clear();
        let n = match reader.read_until(b'\n', &mut line) {
            Ok(0) => break,
            Ok(n) => n,
            Err(_) => return -1,
        };
        let mut s = &line[..n];
        if let Some(rest) = s.strip_prefix(b"\xEF\xBB\xBF") {
            s = rest;
        }
        while !s.is_empty() && (s[0] == b' ' || s[0] == b'\t' || s[0] == b'\r' || s[0] == b'\n') {
            s = &s[1..];
        }
        while !s.is_empty() && (s[s.len() - 1] == b' ' || s[s.len() - 1] == b'\t' || s[s.len() - 1] == b'\r' || s[s.len() - 1] == b'\n') {
            s = &s[..s.len() - 1];
        }
        if s.is_empty() {
            continue;
        }
        // Fast reject: peak lines always start with an ASCII digit '0'..'9'
        let first = s[0];
        if first.is_ascii_digit() {
            continue;
        }
        if s.starts_with(b"peaklist start") {
            in_block = true;
            cur_mz = 0.0;
            cur_charge = 0;
        } else if s.starts_with(b"mz") {
            if let Some(eq) = s.iter().position(|&b| b == b'=') {
                if let Ok(val_str) = str::from_utf8(&s[eq + 1..]) {
                    if let Ok(v) = val_str.trim().parse::<f64>() {
                        cur_mz = v;
                    } else {
                        return -1;
                    }
                }
            }
        } else if s.starts_with(b"charge") {
            if let Some(eq) = s.iter().position(|&b| b == b'=') {
                if let Ok(raw_c) = str::from_utf8(&s[eq + 1..]) {
                    // Match `AplParser.Next()` exact suffix rules:
                    //   if (text2.EndsWith("+")) text2 = text2[..^1];
                    //   if (text2.EndsWith("-")) text2 = "-" + text2[..^1];
                    //   int.TryParse(text2, out result2)
                    let mut c_str = raw_c;
                    if let Some(stripped) = c_str.strip_suffix('+') {
                        c_str = stripped;
                    }
                    cur_charge = if let Some(stripped) = c_str.strip_suffix('-') {
                        let trimmed = stripped.trim();
                        if trimmed.starts_with('-') || trimmed.starts_with('+') {
                            0
                        } else {
                            trimmed.parse::<i32>().map(|v| -v).unwrap_or(0)
                        }
                    } else {
                        c_str.trim().parse::<i32>().unwrap_or(0)
                    };
                }
            }
        } else if s.starts_with(b"peaklist end") {
            if !in_block {
                return -1;
            }
            if count < max_cap {
                *out_mz.add(count) = cur_mz;
                *out_charge.add(count) = cur_charge;
            }
            count += 1;
            in_block = false;
        }
    }

    count as i32
}
