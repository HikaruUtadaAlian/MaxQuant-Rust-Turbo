//! Bit-identical native Rust acceleration core for MaxQuant v2.7.x (`MsLib`).
//!
//! Designed as a zero-external-dependency FFI shared library (`libmaxquant_rust_core.so` / `.dylib`)
//! loaded by `MaxQuantTurboHook` (.NET 8 `DOTNET_STARTUP_HOOKS`) via P/Invoke.
//! Every kernel preserves MaxQuant's exact IEEE-754 floating-point arithmetic, tie-breaking,
//! banker's rounding (`round_ties_even`), and physical constants.

pub mod apl;
pub mod deisotope;
pub mod modpep;
pub mod score;

/// Exact IEEE-754 constants extracted directly from MaxQuant v2.7.5.0 `MqUtil.dll`.
pub const MQ_MASS_PROTON: f64 = f64::from_bits(0x3FF0_1DCD_EDA1_3D2E); // 1.0072764666
pub const MQ_SULPHUR_SHIFT: f64 = f64::from_bits(0x3F86_59D5_F3E2_C800); // 0.010913535600000301
pub const MQ_ISOTOPE_DIFF: f64 = f64::from_bits(0x3FF0_0BD6_4545_F000); // 1.002889891241466

#[no_mangle]
pub extern "C" fn mq_rust_version() -> u32 {
    400 // v0.4.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deisotope::mq_rust_find_first_fitting_mass;
    use crate::modpep::mq_rust_lower_bound_mass;
    use crate::score::{closest_index_m, gammln, get_min_topx, mq_rust_score_func, score_func_impl};

    #[test]
    fn test_ieee754_physical_constants() {
        assert_eq!(MQ_MASS_PROTON.to_bits(), 0x3FF0_1DCD_EDA1_3D2E);
        assert_eq!(MQ_SULPHUR_SHIFT.to_bits(), 0x3F86_59D5_F3E2_C800);
        assert_eq!(MQ_ISOTOPE_DIFF.to_bits(), 0x3FF0_0BD6_4545_F000);
        assert_eq!(mq_rust_version(), 400);
    }

    #[test]
    fn test_bankers_rounding_get_min_topx() {
        assert_eq!(get_min_topx(799.9, false), 4);
        assert_eq!(get_min_topx(800.0, false), 4);
        // At mass = 1200.0: 4.0 - (400/800)*3 = 2.5 -> MidpointRounding.ToEven -> 2 (NOT 3!)
        assert_eq!(get_min_topx(1200.0, false), 2);
        assert_eq!(get_min_topx(1600.0, false), 1);
        assert_eq!(get_min_topx(2200.0, true), 1);
    }

    #[test]
    fn test_closest_index_tie_breaking() {
        let spec = [100.0_f64, 200.0_f64, 300.0_f64];
        // Exact midpoint 150.0: 100 + 200 < 2 * 150 is 300 < 300 (false) -> chooses lower index 0
        assert_eq!(closest_index_m(&spec, 150.0), 0);
        assert_eq!(closest_index_m(&spec, 150.0000001), 1);
        assert_eq!(closest_index_m(&spec, 50.0), 0);
        assert_eq!(closest_index_m(&spec, 350.0), 2);
    }

    #[test]
    fn test_lanczos_gammln_and_binomial_score_memo() {
        // ln(Gamma(1)) = 0, ln(Gamma(6)) = ln(120)
        assert!((gammln(1.0) - 0.0).abs() < 1e-11);
        assert!((gammln(6.0) - 120.0_f64.ln()).abs() < 1e-11);

        let direct = score_func_impl(42, 11, 8, 100.0, false, 0.0, 0.0);
        let memo1 = mq_rust_score_func(42, 11, 8, 100.0, 0, 0.0, 0.0);
        let memo2 = mq_rust_score_func(42, 11, 8, 100.0, 0, 0.0, 0.0);
        assert_eq!(direct.to_bits(), memo1.to_bits());
        assert_eq!(memo1.to_bits(), memo2.to_bits());
    }

    #[test]
    fn test_lower_bound_mass_matches_stock_linear_scan() {
        let masses = [500.0, 510.0, 520.0, 520.0, 530.0, 540.0];
        for start in 0..masses.len() as i64 {
            for &target in &[495.0, 500.0, 515.0, 520.0, 535.0, 540.0, 600.0] {
                let mut num = start as usize;
                while num < masses.len() - 1 && masses[num] < target {
                    num += 1;
                }
                let expected = if num == 0 { 0 } else { (num as i64) - 1 };
                let got = unsafe {
                    mq_rust_lower_bound_mass(masses.as_ptr(), masses.len() as i64, start, target)
                };
                assert_eq!(got, expected, "start={start}, target={target}");
            }
        }
    }

    #[test]
    fn test_deisotope_float32_sulphur_truncation() {
        let charge = 3;
        let s_f64 = MQ_SULPHUR_SHIFT / (charge as f64);
        let s_f32 = (s_f64 as f32) as f64;
        // s_f32 < s_f64 for charge=3! Verify float32 truncation is respected:
        assert!(s_f32 < s_f64);
        let masses = [500.0_f64, 501.00288989_f64];
        let errors = [0.0001_f64, 0.0001_f64];

        let inside_f32 = masses[1] + s_f32 * 0.999999;
        let between_f32_and_f64 = masses[1] + 0.5 * (s_f32 + s_f64);

        let hit1 = unsafe {
            mq_rust_find_first_fitting_mass(0, inside_f32, masses.as_ptr(), errors.as_ptr(), 2, charge)
        };
        let hit2 = unsafe {
            mq_rust_find_first_fitting_mass(0, between_f32_and_f64, masses.as_ptr(), errors.as_ptr(), 2, charge)
        };
        assert_eq!(hit1, 1);
        assert_eq!(hit2, -1);
    }

    #[test]
    fn test_apl_bom_and_charge_suffixes() {
        use crate::apl::mq_rust_scan_apl_precursors;
        use std::io::Write;
        let path = std::env::temp_dir().join(format!("mq_rust_apl_test_{}.apl", std::process::id()));
        {
            let mut f = std::fs::File::create(&path).unwrap();
            f.write_all(b"\xEF\xBB\xBFpeaklist start\nmz=512.25\ncharge=2+\n120.1\t999\npeaklist end\n").unwrap();
            f.write_all(b"peaklist start\nmz=612.5\ncharge=3-\npeaklist end\n").unwrap();
            f.write_all(b"peaklist start\nmz=712.5\ncharge=-2-\npeaklist end\n").unwrap();
            f.write_all(b"peaklist start\nmz=812.5\ncharge=4\npeaklist end\n").unwrap();
        }
        let p_str = path.to_str().unwrap();
        let mut mzs = [0.0_f64; 8];
        let mut chs = [0_i32; 8];
        let n = unsafe {
            mq_rust_scan_apl_precursors(p_str.as_ptr(), p_str.len() as i32, mzs.as_mut_ptr(), chs.as_mut_ptr(), 8)
        };
        let _ = std::fs::remove_file(&path);
        assert_eq!(n, 4);
        assert_eq!(mzs[0], 512.25);
        assert_eq!(chs[0], 2);
        assert_eq!(chs[1], -3);
        assert_eq!(chs[2], 0); // "-2-" -> "--2" fails int.TryParse -> 0, exact match with AplParser!
        assert_eq!(chs[3], 4);
    }
}
