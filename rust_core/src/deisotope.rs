use crate::MQ_SULPHUR_SHIFT;
use std::slice;

/// Native Rust replacement for `SpectrumDeIsotoping.CollectFittingMasses` first-hit lookup.
/// Notice both branches of `SpectrumDeIsotoping.GetMatches` (`array.Length == 1` and `else`)
/// ONLY ever use `array[0]`! Returning the exact first matching index eliminates allocating
/// `List<int>` + `int[]` on every single isotope step while preserving exact float32 sulfur cast:
/// `double num = Math.Max(Math.Max(massErrors[index], massErrors[i]), (float)(Molecule.sulphurShift / (double)charge));`
#[no_mangle]
pub unsafe extern "C" fn mq_rust_find_first_fitting_mass(
    index: i32,
    target_mass: f64,
    masses_ptr: *const f64,
    errors_ptr: *const f64,
    len: i32,
    charge: i32,
) -> i32 {
    if masses_ptr.is_null() || errors_ptr.is_null() || len <= 0 || index < 0 || index >= len {
        return -1;
    }
    let n = len as usize;
    let idx = index as usize;
    let masses = slice::from_raw_parts(masses_ptr, n);
    let errors = slice::from_raw_parts(errors_ptr, n);

    let err_idx = errors[idx];
    // Preserve exact C# `(double)(float)(Molecule.sulphurShift / (double)charge)` truncation!
    let sulphur_tol = ((MQ_SULPHUR_SHIFT / (charge as f64)) as f32) as f64;
    let base_tol = if err_idx > sulphur_tol { err_idx } else { sulphur_tol };

    for i in 0..n {
        if i == idx {
            continue;
        }
        let ei = errors[i];
        let tol = if ei > base_tol { ei } else { base_tol };
        if (target_mass - masses[i]).abs() <= tol {
            return i as i32;
        }
    }
    -1
}
