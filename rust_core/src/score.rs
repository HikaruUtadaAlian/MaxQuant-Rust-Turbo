use std::cell::RefCell;
use std::slice;

/// Lanczos `Gammln` matching `MsLib.Search.AndromedaScoreFunction.Gammln` line-for-line.
#[inline(always)]
pub fn gammln(x: f64) -> f64 {
    let mut num = x + 5.5;
    num -= (x + 0.5) * num.ln();
    let mut num2 = 1.000000000190015_f64;
    num2 += 76.18009172947146_f64 / (x + 1.0);
    num2 += -86.50532032941678_f64 / (x + 2.0);
    num2 += 24.01409824083091_f64 / (x + 3.0);
    num2 += -1.231739572450155_f64 / (x + 4.0);
    num2 += 0.001208650973866179_f64 / (x + 5.0);
    num2 += -5.395239384953e-06_f64 / (x + 6.0);
    -num + (2.5066282746310007_f64 * num2 / x).ln()
}

#[inline(always)]
pub fn ln_prob(n: f64, k: f64, lnp: f64, lnq: f64) -> f64 {
    (-k) * lnp - (n - k) * lnq - gammln(n + 1.0) + gammln(k + 1.0) + gammln(n - k + 1.0)
}

/// Exact `AndromedaScoreFunction.ScoreFuncImpl` preserving left-to-right IEEE-754 summation order.
#[inline]
pub fn score_func_impl(
    n: i32,
    k: i32,
    topx: i32,
    topx_window: f64,
    fixed_p: bool,
    lnp: f64,
    lnq: f64,
) -> f64 {
    let (lnp2, lnq2) = if fixed_p {
        (lnp, lnq)
    } else {
        let mut p = (topx as f64) / topx_window;
        if p > 0.5 {
            p = 0.5;
        }
        (p.ln(), (1.0 - p).ln())
    };
    let nf = n as f64;
    let mut sum = 0.0_f64;
    let mut i = k;
    while i <= n {
        sum += (-ln_prob(nf, i as f64, lnp2, lnq2)).exp();
        i += 1;
    }
    let neg_ln = -sum.ln();
    let log10 = 10.0_f64.ln();
    10.0 * neg_ln / log10
}

struct LazyScoreTable {
    key: (u64, bool, u64, u64),
    rows: Vec<Option<Box<[f64]>>>, // 500 * 64 slots
}

impl LazyScoreTable {
    fn new() -> Self {
        Self {
            key: (0, false, 0, 0),
            rows: Vec::new(),
        }
    }

    #[inline]
    fn get(
        &mut self,
        n: i32,
        k: i32,
        topx: i32,
        topx_window: f64,
        fixed_p: bool,
        lnp: f64,
        lnq: f64,
    ) -> f64 {
        if (n as u32) >= 500 || (k as u32) > (n as u32) || ((topx - 1) as u32) >= 64 {
            return score_func_impl(n, k, topx, topx_window, fixed_p, lnp, lnq);
        }
        let key = (topx_window.to_bits(), fixed_p, lnp.to_bits(), lnq.to_bits());
        if self.rows.is_empty() || self.key != key {
            self.key = key;
            self.rows.clear();
            self.rows.resize_with(500 * 64, || None);
        }
        let slot_idx = (n as usize) * 64 + ((topx - 1) as usize);
        let row = self.rows[slot_idx].get_or_insert_with(|| vec![f64::NAN; (n as usize) + 1].into_boxed_slice());
        let ku = k as usize;
        let v = row[ku];
        if v.is_nan() {
            let computed = score_func_impl(n, k, topx, topx_window, fixed_p, lnp, lnq);
            row[ku] = computed;
            computed
        } else {
            v
        }
    }
}

struct MatchScratch {
    used: Vec<u8>,
    matched: Vec<u8>,
    k: Vec<i32>,
    n: Vec<i32>,
}

impl MatchScratch {
    fn new() -> Self {
        Self {
            used: Vec::with_capacity(512),
            matched: Vec::with_capacity(512),
            k: Vec::with_capacity(128),
            n: Vec::with_capacity(16),
        }
    }
}

thread_local! {
    static SCORE_TABLE: RefCell<LazyScoreTable> = RefCell::new(LazyScoreTable::new());
    static SCRATCH: RefCell<MatchScratch> = RefCell::new(MatchScratch::new());
}

/// Exact `AndromedaScorePositioning.GetMinTopx` using IEEE-754 banker's rounding (`round_ties_even`).
#[inline(always)]
pub fn get_min_topx(precursor_mass: f64, _positioning: bool) -> i32 {
    if precursor_mass <= 800.0 {
        return 4;
    }
    if precursor_mass >= 1600.0 {
        return 1;
    }
    (4.0 - (precursor_mass - 800.0) / 800.0 * 3.0).round_ties_even() as i32
}

/// Exact `AndromedaScore.ClosestIndexM` preserving `array[num] + array[num4] < 2.0 * value`.
#[inline(always)]
pub fn closest_index_m(arr: &[f64], value: f64) -> i32 {
    let n = arr.len();
    if n == 0 {
        return -1;
    }
    let mut lo = 0usize;
    let mut hi = n;
    while lo < hi {
        let mid = (lo + hi) / 2;
        let mv = unsafe { *arr.get_unchecked(mid) };
        if value < mv {
            hi = mid;
        } else if value > mv {
            lo = mid + 1;
        } else {
            return mid as i32;
        }
    }
    if lo == 0 {
        return 0;
    }
    if lo == n {
        return (n - 1) as i32;
    }
    let prev = lo - 1;
    unsafe {
        if *arr.get_unchecked(lo) + *arr.get_unchecked(prev) < 2.0 * value {
            lo as i32
        } else {
            prev as i32
        }
    }
}

#[inline]
fn eval_score_func_m(
    n_counts: &[i32],
    nlen: usize,
    k_counts: &[i32],
    topx: i32,
    mass: f64,
    has_ranks: bool,
    positioning: bool,
    topx_window: f64,
    fixed_p: bool,
    lnp: f64,
    lnq: f64,
) -> (f64, i32) {
    SCORE_TABLE.with(|tbl_cell| {
        let mut tbl = tbl_cell.borrow_mut();
        let eval_ind = |tbl: &mut LazyScoreTable, ind: usize| -> (f64, i32) {
            let mut best = 0.0_f64;
            let mut best_m = 0_i32;
            let min_t = get_min_topx(mass, positioning) - 1;
            let floor_t = if min_t < topx - 1 { min_t } else { topx - 1 };
            let n2 = n_counts[ind];
            let base_k = ind * (topx as usize);
            let mut t = topx - 1;
            while t >= floor_t {
                if t >= 0 {
                    let km = k_counts[base_k + (t as usize)];
                    let s = tbl.get(n2, km, t + 1, topx_window, fixed_p, lnp, lnq);
                    if s > best {
                        best = s;
                        best_m = km;
                    }
                }
                t -= 1;
            }
            (best, best_m)
        };

        let (mut best_score, mut best_matches) = eval_ind(&mut tbl, 0);
        if nlen <= 1 || !has_ranks {
            return (best_score, best_matches);
        }
        for ind in 1..nlen {
            let (s2, m2) = eval_ind(&mut tbl, ind);
            if s2 > best_score {
                best_score = s2;
                best_matches = m2;
            }
        }
        (best_score, best_matches)
    })
}

#[no_mangle]
pub extern "C" fn mq_rust_score_func(
    n: i32,
    k: i32,
    topx: i32,
    topx_window: f64,
    fixed_p: u8,
    lnp: f64,
    lnq: f64,
) -> f64 {
    SCORE_TABLE.with(|cell| {
        cell.borrow_mut()
            .get(n, k, topx, topx_window, fixed_p != 0, lnp, lnq)
    })
}

/// Native Rust replacement for `AndromedaScore.ScoreQSearchEngineM` + `CountMatchesQSearchEngineM`
/// + `ClosestIndexM` + `ScoreFuncM`.
#[no_mangle]
pub unsafe extern "C" fn mq_rust_score_q_search_engine_m(
    tolerance: f64,
    is_ppm: u8,
    topx: i32,
    nmasses: i32,
    masses_ptr: *const f64,
    dependent_ptr: *const i16,
    ranks_ptr: *const i16,
    nspec: i32,
    spec_masses_ptr: *const f64,
    spec_topx_ptr: *const i32,
    eval_nlen: i32,
    precursor_mass: f64,
    bins_ptr: *const u8,
    nbins: i32,
    bin_inds_ptr: *const i32,
    topx_window: f64,
    fixed_p: u8,
    lnp: f64,
    lnq: f64,
    top_intens_ptr: *const i32,
    ntop_intens: i32,
    out_nmatches: *mut i32,
) -> f64 {
    let n_top = if !top_intens_ptr.is_null() && ntop_intens > 0 {
        ntop_intens as usize
    } else {
        0usize
    };
    let nlen = n_top + 1;
    let score_nlen = if eval_nlen <= 1 {
        1usize
    } else {
        (eval_nlen as usize).min(nlen)
    };
    let topx_u = if topx > 0 { topx as usize } else { 0usize };
    let klen = nlen * topx_u;
    let nm = if nmasses > 0 { nmasses as usize } else { 0usize };
    let ns = if nspec > 0 && !spec_masses_ptr.is_null() {
        nspec as usize
    } else {
        0usize
    };

    let has_ranks = !ranks_ptr.is_null();

    let (score, nmatches) = SCRATCH.with(|sc_cell| {
        let mut sc = sc_cell.borrow_mut();
        sc.k.clear();
        sc.k.resize(klen, 0);
        sc.n.clear();
        sc.n.resize(nlen, 0);

        if ns > 0 && nm > 0 {
            sc.matched.clear();
            sc.matched.resize(nm, 0);
            sc.used.clear();
            sc.used.resize(ns, 0);

            let masses = slice::from_raw_parts(masses_ptr, nm);
            let spec_masses = slice::from_raw_parts(spec_masses_ptr, ns);
            let spec_topx = slice::from_raw_parts(spec_topx_ptr, ns);
            let bin_inds = slice::from_raw_parts(bin_inds_ptr, nm);
            let bins = if !bins_ptr.is_null() && nbins > 0 {
                slice::from_raw_parts(bins_ptr, nbins as usize)
            } else {
                &[]
            };
            let top_intens = if n_top > 0 {
                slice::from_raw_parts(top_intens_ptr, n_top)
            } else {
                &[]
            };

            let ppm_mode = is_ppm != 0;

            for i in 0..nm {
                if !dependent_ptr.is_null() {
                    let dep = *dependent_ptr.add(i);
                    if dep >= 0 && sc.matched[dep as usize] == 0 {
                        continue;
                    }
                }

                sc.n[0] += 1;
                if has_ranks && n_top > 0 {
                    let r = (*ranks_ptr.add(i)) as i32;
                    for ti in 0..n_top {
                        if r < top_intens[ti] {
                            sc.n[ti + 1] += 1;
                        }
                    }
                }

                let m = masses[i];
                let b_idx = bin_inds[i];
                if b_idx >= nbins || (b_idx >= 0 && (b_idx as usize) < bins.len() && bins[b_idx as usize] == 0) {
                    continue;
                }

                let s_idx = closest_index_m(spec_masses, m);
                if s_idx < 0 {
                    continue;
                }
                let su = s_idx as usize;
                let diff = (m - spec_masses[su]).abs();
                let tol = if ppm_mode { tolerance * m * 1e-6 } else { tolerance };
                // Preserve exact C# `if (!(num7 < num8)) continue;` (handles NaN identically!)
                if !(diff < tol) {
                    continue;
                }

                if sc.used[su] == 0 {
                    let st = spec_topx[su];
                    let start_t = if st < 0 { 0 } else { st as usize };
                    if has_ranks && n_top > 0 {
                        let r = (*ranks_ptr.add(i)) as i32;
                        for t in start_t..topx_u {
                            sc.k[t] += 1;
                            for ti in 0..n_top {
                                if r < top_intens[ti] {
                                    sc.k[(ti + 1) * topx_u + t] += 1;
                                }
                            }
                        }
                    } else {
                        for t in start_t..topx_u {
                            sc.k[t] += 1;
                        }
                    }
                    sc.used[su] = 1;
                }
                sc.matched[i] = 1;
            }
        }

        eval_score_func_m(
            &sc.n,
            score_nlen,
            &sc.k,
            topx,
            precursor_mass,
            has_ranks,
            false,
            topx_window,
            fixed_p != 0,
            lnp,
            lnq,
        )
    });

    if !out_nmatches.is_null() {
        *out_nmatches = nmatches;
    }
    score
}

/// Native Rust kernel for `AndromedaScorePositioning.ScoreQSafeFast` (PTM site localization hot loop).
/// Writes matched `masses` indices `[0..num_matched)` into `out_matched_idx` so C# constructs `PeakAnnotation[]`.
#[no_mangle]
pub unsafe extern "C" fn mq_rust_score_q_safe_fast(
    tolerance: f64,
    is_ppm: u8,
    topx: i32,
    nmasses: i32,
    masses_ptr: *const f64,
    dependent_ptr: *const i16,
    ranks_ptr: *const i16,
    nspec: i32,
    spec_masses_ptr: *const f64,
    spec_topx_ptr: *const i32,
    precursor_mass: f64,
    positioning: u8,
    topx_window: f64,
    fixed_p: u8,
    lnp: f64,
    lnq: f64,
    top_intens_ptr: *const i32,
    ntop_intens: i32,
    out_matched_idx: *mut i32,
    out_matched_len: *mut i32,
) -> f64 {
    let n_top = if !top_intens_ptr.is_null() && ntop_intens > 0 {
        ntop_intens as usize
    } else {
        0usize
    };
    let nlen = n_top + 1;
    let topx_u = if topx > 0 { topx as usize } else { 0usize };
    let klen = nlen * topx_u;
    let nm = if nmasses > 0 { nmasses as usize } else { 0usize };
    let ns = if nspec > 0 && !spec_masses_ptr.is_null() {
        nspec as usize
    } else {
        0usize
    };
    let has_ranks = !ranks_ptr.is_null();

    let mut matched_count = 0i32;

    let (score, _) = SCRATCH.with(|sc_cell| {
        let mut sc = sc_cell.borrow_mut();
        sc.k.clear();
        sc.k.resize(klen, 0);
        sc.n.clear();
        sc.n.resize(nlen, 0);

        if ns > 0 && nm > 0 {
            sc.matched.clear();
            sc.matched.resize(nm, 0);
            sc.used.clear();
            sc.used.resize(ns, 0);

            let masses = slice::from_raw_parts(masses_ptr, nm);
            let spec_masses = slice::from_raw_parts(spec_masses_ptr, ns);
            let spec_topx = slice::from_raw_parts(spec_topx_ptr, ns);
            let top_intens = if n_top > 0 {
                slice::from_raw_parts(top_intens_ptr, n_top)
            } else {
                &[]
            };
            let first_spec = spec_masses[0];
            let last_spec = spec_masses[ns - 1];
            let ppm_mode = is_ppm != 0;

            for i in 0..nm {
                if !dependent_ptr.is_null() {
                    let dep = *dependent_ptr.add(i);
                    if dep >= 0 && sc.matched[dep as usize] == 0 {
                        continue;
                    }
                }
                sc.n[0] += 1;
                if has_ranks && n_top > 0 {
                    let r = (*ranks_ptr.add(i)) as i32;
                    for ti in 0..n_top {
                        if r < top_intens[ti] {
                            sc.n[ti + 1] += 1;
                        }
                    }
                }

                let m = masses[i];
                let tol = if ppm_mode { tolerance * m * 1e-6 } else { tolerance };
                // Exact boundary check in CountMatchesQSafeFast:
                // if (num5 <= num2 - num6 || num5 >= num3 + num6) continue;
                if m <= first_spec - tol || m >= last_spec + tol {
                    continue;
                }

                let s_idx = closest_index_m(spec_masses, m);
                let su = s_idx as usize;
                let diff = (m - spec_masses[su]).abs();
                if !(diff < tol) {
                    continue;
                }

                if sc.used[su] == 0 {
                    let st = spec_topx[su];
                    let start_t = if st < 0 { 0 } else { st as usize };
                    if has_ranks && n_top > 0 {
                        let r = (*ranks_ptr.add(i)) as i32;
                        for t in start_t..topx_u {
                            sc.k[t] += 1;
                            for ti in 0..n_top {
                                if r < top_intens[ti] {
                                    sc.k[(ti + 1) * topx_u + t] += 1;
                                }
                            }
                        }
                    } else {
                        for t in start_t..topx_u {
                            sc.k[t] += 1;
                        }
                    }
                    sc.used[su] = 1;
                }

                if !out_matched_idx.is_null() {
                    *out_matched_idx.add(matched_count as usize) = i as i32;
                }
                matched_count += 1;
                sc.matched[i] = 1;
            }
        }

        eval_score_func_m(
            &sc.n,
            nlen,
            &sc.k,
            topx,
            precursor_mass,
            has_ranks,
            positioning != 0,
            topx_window,
            fixed_p != 0,
            lnp,
            lnq,
        )
    });

    if !out_matched_len.is_null() {
        *out_matched_len = matched_count;
    }
    score
}
