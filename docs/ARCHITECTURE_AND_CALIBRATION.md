# Architecture, Bottleneck Analysis & Multi-Round Calibration Report

> **Important Notice:** `MaxQuant-Rust-Turbo` is an independent, non-affiliated `.NET 8` `DOTNET_STARTUP_HOOKS` + zero-dependency native **Rust** FFI (`libmaxquant_rust_core`) runtime acceleration plugin for official **MaxQuant v2.7.x**. It contains **zero** proprietary MaxQuant binaries or decompiled MaxQuant source files and leaves the official MaxQuant installation directory **100% untouched on disk**.

---

## 1. Why Hybrid `.NET 8` StartupHook + Native Rust FFI?

MaxQuant v2.7.x is compiled for `.NET 8` (`MaxQuantCmd.dll`, `MaxQuantTask.dll`, `MsLib.dll`, `MqUtil.dll`) and executes a 45-stage proteomics workflow where Thermo `.raw` / Bruker `.d` vendor libraries, XML serialization, FDR tables, and workflow orchestration live in managed C#, while **>85% of search & indexing wall-clock time** is concentrated in six tight CPU and binary-I/O hot paths inside `MsLib.dll` and `MqUtil.dll`:

```mermaid
flowchart LR
    A["Official MaxQuant v2.7.x\n(100% Untouched DLLs on Disk)"] --> B[".NET 8 Runtime\nDOTNET_STARTUP_HOOKS"]
    B --> C["MaxQuantTurboHook.dll\n(C# Harmony Prefixes & IL Transpilers)"]
    C --> D["libmaxquant_rust_core.so / .dylib\n(Zero-Dependency Native Rust AVX2 FFI)"]
    C --> E["WorkDispatcher & Slurm Fan-Out\n(Atomic Work-Stealing, Workstation GC, Zero Pipe Deadlock)"]
    D --> F1["RustScoreQ\n(AndromedaScore.ScoreQSearchEngineM)"]
    D --> F2["RustPositioning\n(AndromedaScorePositioning.ScoreQSafeFast)"]
    D --> F3["RustModPepScan\n(20-Byte Binary Shard Scanner & LowerBound)"]
    D --> F4["RustDeisotope\n(Float32 Sulfur-Shift Isotope Matcher)"]
    D --> F5["RustAplScan\n(128 KB Buffered .apl Precursor Scanner)"]
```

Rewriting those six hot loops in zero-dependency native Rust (`lto = "fat"`, `codegen-units = 1`, `x86-64-v3` AVX2, `glibc 2.17` baseline) while hooking them in-memory via `.NET 8` `DOTNET_STARTUP_HOOKS` achieves native Rust speed **without modifying a single byte of any official MaxQuant binary** and **without breaking vendor raw-reader compatibility**.

---

## 2. Six Bottlenecks Eliminated (Zero Core Algorithm Change)

| # | MaxQuant Subsystem | Root Bottleneck in Stock v2.7.5.0 | Rust + `.NET 8` Hook Solution | Mathematical Equivalence Guarantee |
|---|---|---|---|---|
| **1** | `CachedAndromedaScore..ctor` & `ScoreFunc` | Eagerly precomputes a dense `500 × 500 × TopX` table (**251.5M `LnProb` + 754.5M `Gammln` calls ≈ 56 s of 100% CPU**) on **every nonempty `.apl` chunk**! | Universal constructor prefix sets `cacheSize = 0` (`O(1)` init) and redirects `ScoreFunc` to thread-local lazy memoization backed by `mq_rust_score_func`. | Exact Lanczos `Gammln` coefficients and left-to-right `k..=n` summation order (`0 ULP` difference across all tested `(n, k, topx)`). |
| **2** | `AndromedaScore.ScoreQSearchEngineM` | Per-candidate `new bool[nmasses]`, `new float[klen]`, `ClosestIndexM` binary search, and binomial scoring across millions of peptide-spectrum comparisons. | Replaced end-to-end by `mq_rust_score_q_search_engine_m` using zero-allocation `thread_local!` buffers and unmanaged `[Cdecl]` function pointers. | Exact `array[lo] + array[prev] < 2.0 * value` midpoint tie-break, `!(diff < tol)` NaN semantics, explicit `eval_nlen` window, and `f64::round_ties_even()` banker's rounding at `mass = 1200.0`. |
| **3** | `AndromedaScorePositioning.ScoreQSafeFast` | Allocates `float[]`, `bool[]`, and `PeakAnnotation[]` on every PTM localization permutation (`Acetyl (K)`, `Lactylation (K)`, `Kbhb`, etc.). | `mq_rust_score_q_safe_fast` evaluates all fragment matches & binomial localization scores in Rust and writes matched annotation indices into a reusable buffer. | Identical `m <= first_spec - tol \|\| m >= last_spec + tol` guard and identical `n = 0, k = 0` behavior on empty spectra. |
| **4** | `ModifiedPeptideSet` (`Finish`, `MoveToMass`, `GetPeptideIndices`) | `Finish()` writes and re-reads temporary `modPeptides.ind_tm{i}` files; `MoveToMass` scans mass bins linearly `O(N)`; `GetPeptideIndices` boxes millions of 20-byte records into managed `DatabaseModifiedPeptidePair` heap objects. | `mq_rust_sample_shard_masses` (1.31 MB sequential scan), `mq_rust_lower_bound_mass` (`O(log N)` binary lower-bound), and `mq_rust_collect_peptide_indices` (direct 20-byte `(i64, f64, i32)` shard scan). | Exact `1 + l * binSize - 1 == l * binSize` bin sampling and identical `HashSet<long>` unique sorted peptide-index output. |
| **5** | `SpectrumDeIsotoping.CollectFittingMasses` | Allocates `List<int>` + `.ToArray()` on every isotope-envelope step even though `GetMatches` only ever reads `result[0]`. | `mq_rust_find_first_fitting_mass` scans in registers and returns the exact first matching peak index. | Preserves exact `MqUtil.Mol.Molecule.sulphurShift` (`0x3F8659D5F3E2C800`) and C# `(double)(float)(sulphurShift / (double)charge)` single-precision truncation. |
| **6** | `AndromedaAnalysis.GetMassRanges` & `WorkDispatcher` | `GetMassRanges` parses 100% of MS2 fragment peak lines (`Split('\t')` + `2× double.Parse`) just to read `mz=` and `charge=`; `SearchFile` sleeps `2×` per `.apl` and uses static round-robin; unbounded Server GC spawns `N_cores²` GC threads across `MaxQuantTask` processes. | `mq_rust_scan_apl_precursors` skips 98%+ of lines via single-byte leading-digit check (`10–11×` faster); atomic file-claim work-stealing + persistent peptide-index reuse + Workstation GC default + async pipe draining. | Exact `MqUtil.Mol.Molecule.massProton` (`0x3FF01DCDEDA13D2E`), UTF-8 BOM handling, `AplParser` `charge=` suffix rules, and index-stable interval merging. |

---

## 3. Exact Physical Constants Calibrated Against `MqUtil.dll`

During binary-level verification against MaxQuant v2.7.5.0 (`MqUtil.dll`), we confirmed that MaxQuant uses its own exact 64-bit IEEE-754 constants (which differ slightly in the last decimal places from CODATA-2018 values). Hard-coding their exact 64-bit bit patterns in `rust_core/src/lib.rs` was essential for achieving **zero bit-mismatches**:

- `MQ_MASS_PROTON` = `f64::from_bits(0x3FF0_1DCD_EDA1_3D2E)` (`1.0072764666`)
- `MQ_SULPHUR_SHIFT` = `f64::from_bits(0x3F86_59D5_F3E2_C800)` (`0.010913535600000301`)
- `MQ_ISOTOPE_DIFF` = `f64::from_bits(0x3FF0_0BD6_4545_F000)` (`1.002889891241466`)

---

## 4. Multi-Round Differential Calibration Results

### Round 1 — 70,250-Vector Baseline Differential Calibration (`fulab`, Linux `x86_64`)

Directly comparing unmodified official `MsLib.dll` (`STOCK`) against `MaxQuantTurboHook.dll` + `libmaxquant_rust_core.so` (`RUST_R1`) using 64-bit FNV-1a hashes over raw IEEE-754 output bits:

| Kernel / Subsystem | Test Vectors | Stock C# `MsLib.dll` Hash | Rust Hybrid (`MQ_RUST=1`) Hash | ULP Error | Kernel Time (Stock -> Rust) |
|---|---:|---|---|---:|---:|
| `CachedAndromedaScore.ScoreFunc` | 10,000 + `500×500×16` init | `0x5E93FCC6C827DEE0` | `0x5E93FCC6C827DEE0` | **`0 ULP`** | `72,714.24 ms -> 1,177.07 ms` (`61.8×`*) |
| `AndromedaScore.ScoreQSearchEngineM` | 25,000 (PPM/Da/dep/ranks/ties) | `0xECD00D2008EC1BD2` | `0xECD00D2008EC1BD2` | **`0 ULP`** | `345.09 ms -> 180.57 ms` (`1.91×`) |
| `AndromedaScorePositioning.ScoreQSafeFast` | 10,000 (PTM localization) | `0x5D6DEFA4EDCCD7A1` | `0x5D6DEFA4EDCCD7A1` | **`0 ULP`** | `230.69 ms -> 119.95 ms` (`1.92×`) |
| `SpectrumDeIsotoping.CollectFittingMasses` | 25,000 (`float32` sulfur boundary) | `0x6C2B3B1E9A64298A` | `0x6C2B3B1E9A64298A` | **`0 diff`** | `95.36 ms -> 17.67 ms` (`5.40×`) |
| `ModifiedPeptideSet` (`Finish`/`GetPeptideIndices`/`MoveToMass`) | 250 range + cursor sweeps | `0xE14A5E0EB509B3C0` | `0xE14A5E0EB509B3C0` | **`0 diff`** | `96.93 ms -> 46.82 ms` (`2.07×`) |
| `AndromedaAnalysis.GetMassRanges` | 2,500 spectra × 20 passes | `0x75B49900B9D7E3DC` | `0x75B49900B9D7E3DC` | **`0 ULP`** | `4,645.25 ms -> 457.18 ms` (`10.16×`) |

*\*Round 1 revealed that `CachedScoreCtorPrefix` only intercepted `cacheSize == 500 && !parallel`, leaving `cacheSize == 120` to run eager initialization for `1.17 s` — fixed immediately in Round 2.*

### Round 2 — 75,500-Vector 3-Way Adversarial & Multi-Threaded Calibration (`STOCK == CSHARP == RUST`)

In Round 2 we audited `CachedAndromedaScore.cs` and `AplParser.cs` line-by-line and applied four boundary hardening refinements:
1. Generalized `CachedScoreCtorPrefix` to `cacheSize > 0` (including `parallel: true`, verified thread-safe across 8 concurrent `Parallel.For` threads via `thread_local!` / `[ThreadStatic]` tables — **12-chunk production `CachedAndromedaScore` benchmark dropped from `676.40 s` to `0.59 s = 1,138.5×` faster**).
2. Added explicit `eval_nlen` window propagation to `mq_rust_score_q_search_engine_m` when `nlen < topIntens.Length + 1`.
3. Added UTF-8 BOM (`0xEF 0xBB 0xBF`) stripping and exact malformed negative-charge (`charge=-2-` -> `0`) parity with `AplParser.Next()` in `apl.rs`.
4. Enforced index-stable tie sorting in `GetMassRangesPrefix` and tested 3-shard duplicate boundary mass runs + `maxEntries = 1` saturation in `ModifiedPeptideSet`.

All three execution modes (`STOCK_R2`, `CSHARP_R2` fallback with `MQ_RUST=0`, and `RUST_R2` with `MQ_RUST=1`) produced **100% identical 64-bit hashes across every subsystem**:

| Kernel / Subsystem | Vectors & Adversarial Cases | `STOCK_R2` Hash | `CSHARP_R2` (`MQ_RUST=0`) | `RUST_R2` (`MQ_RUST=1`) | Match |
|---|---:|---|---|---|---|
| `ScoreFunc` + 8-thread `Parallel.For` | 12,048 | `0x41C3E2033CCB6E8F` | `0x41C3E2033CCB6E8F` | `0x41C3E2033CCB6E8F` | **EXACT (`0 ULP`)** |
| `ScoreQSearchEngineM` (`nlen` override + ties) | 26,000 | `0x90E5C86438D97AC2` | `0x90E5C86438D97AC2` | `0x90E5C86438D97AC2` | **EXACT (`0 ULP`)** |
| `ScoreQSafeFast` (PTM site localization) | 10,000 | `0x5D6DEFA4EDCCD7A1` | `0x5D6DEFA4EDCCD7A1` | `0x5D6DEFA4EDCCD7A1` | **EXACT (`0 ULP`)** |
| `SpectrumDeIsotoping` (`float32` sulfur boundary) | 25,000 | `0x6C2B3B1E9A64298A` | `0x6C2B3B1E9A64298A` | `0x6C2B3B1E9A64298A` | **EXACT (`0 diff`)** |
| `ModifiedPeptideSet` (3 shards + dup masses + `max=1`) | 310 sweeps | `0x8E8F16945BA49A7D` | `0x8E8F16945BA49A7D` | `0x8E8F16945BA49A7D` | **EXACT (`0 diff`)** |
| `AndromedaAnalysis.GetMassRanges` (UTF-8 BOM + ties) | 50,000 spectra | `0x16AB6AAF6D1C1CCA` | `0x16AB6AAF6D1C1CCA` | `0x16AB6AAF6D1C1CCA` | **EXACT (`0 ULP`)** |

### Round 3 — Full 45-Stage End-to-End Orbitrap `.raw` Calibration & Speedup Benchmark (`fulab`)

Running all 45 MaxQuant v2.7.5.0 stages end-to-end on a 572 MB Thermo Orbitrap `.raw` file (`8` threads):
- **21 / 21 Andromeda `.res` files:** `100%` SHA-256 byte-for-byte identical (`diffs = []`).
- **All 7 `combined/txt/*.txt` tables:** `100%` SHA-256 byte-for-byte identical (`msms.txt` `584b4f7b6fb09dbc`, `evidence.txt` `18ebd7664862646a`, `peptides.txt` `4207075fd2ad86b7`, `modificationSpecificPeptides.txt` `979aa8d08ac754bd`, `proteinGroups.txt` `64f022cf0f1b4497`, `Oxidation (M)Sites.txt` `04a5597fde344cd6`, `summary.txt` `4456328c0a2ef87e`).
- **Andromeda search stages combined (`First` + `Main` + `Second Peptide`):** **`466.42 s -> 81.36 s` (`5.73×` faster)**; PTM localization (`Finish protein assembly`): **`56.02 s -> 24.44 s` (`2.29×` faster)**; full 45-stage run: **`1,166.37 s -> 651.57 s` (`1.79×` faster)**.

---

## 5. Round 4 — Multi-PTM × Multi-Scale Reproducibility Against Published Authors' MaxQuant Tables

To test `MaxQuant-Rust-Turbo` across diverse lysine acylations (`Kac`, `Khib`, `Kcr`, `Ksucc`), species (prokaryotic, plant, porcine, murine), quantification modes (Label-Free DDA & TMT Reporter-Ion MS2), and file counts/sizes, we processed four public ProteomeXchange / iProX datasets and compared our `*Sites.txt` outputs against the original authors' published MaxQuant tables (`docs/multiptm_author_benchmark.json`):

1. **`PXD060797` (`IPX0011080002`, `Kac +42.0106 Da`, *S. mutans*, `0.65 GB`, 1 `.raw`, TMT6plex, Author `v1.6.15.0`)**:
   - **Same-version Stock `v2.7.5.0` vs `MaxQuant-Rust-Turbo`:** `Acetyl (K)Sites.txt` is **100.0% SHA-256 identical** (`d08311274ed3da61 == d08311274ed3da61`, `1,096 == 1,096` sites).
   - **Against published author table (`v1.6.15.0`):** `1,096` vs `1,020` sites (`1.075×`), **`99.5%` 15-mer sequence-window recall (`1,015 / 1,020`)**, **`99.5%` `(Protein, Position)` overlap (`1,027 / 1,032`)**, **`99.4%` Class I (`Prob >= 0.75`) overlap**, and shared-site Andromeda score Pearson **`r = 0.9954`**.
   - *Runtime calibration insight:* Profiling TMT6plex runs also revealed that MaxQuant spawns up to `4,000` short-lived `Joining_temporary_mass_lists` leaf processes per run; adding `MQ_TURBO_SKIP_LEAF_HOOK=1` in `StartupHook.Initialize()` bypasses Harmony/Rust startup inside those 1-ms file-join processes.
2. **`PXD042160` (`IPX0005513001`, `Khib +86.0368 Da`, *Sus scrofa*, `0.38 GB`, 1 `.raw`, Label-Free, Author `v1.5.2.8`)**:
   - **Site count:** **`4,533` vs `4,531` (`1.000×`)** across a 73-million modified-peptide search space.
   - **Overlap & score correlation:** **`87.8%` 15-mer recall (`3,950 / 4,499`)**, **`92.3%` Class I overlap**, and shared-site score Pearson **`r = 0.9325`** despite comparing modern 2026 UniProt *Sus scrofa* against the author's 2018 `Sus scrofa20180506.fasta`.
3. **`PXD015645` (`IPX0001791001`, `Kcr +68.0262 Da`, *Mus musculus* Swiss-Prot, `1.15 GB`, 2 `.raw`, `85,668` MS2 scans, TMT, Author `v1.5.2.8`)**:
   - **Site count:** **`4,945` vs `4,526` (`1.093×`)** (`4,862` vs `4,481` Class I sites).
   - **Overlap & score correlation:** **`95.3%` 15-mer recall (`4,305 / 4,516`, Jaccard `83.7%`)**, **`95.2%` `(Protein, Position)` overlap (`4,842 / 5,087`, Jaccard `83.9%`)**, **`95.2%` Class I overlap**, and shared-site score Pearson **`r = 0.9389`**.
4. **`PXD008475` (`IPX0001091001`, `Ksucc +100.0160 Da`, *Fragaria vesca*, `0.79 GB`, 3 `.raw`, Exact FASTA, Label-Free, Author `v1.4.1.2` from 2014)**:
   - **Site count:** **`251` vs `236` unique `Succ(K)` site IDs (`1.064×`)**, `40.7%` (`96 / 236`) exact `(Protein, Position)` and 15-mer match, score Pearson **`r = 0.7204`**, illustrating upstream MaxQuant `v1.4.1.2` (2014 1D empirical PEP, `maxMissedCleavages = 2`) vs `v2.7.5.0` (2025 multi-feature XGBoost PEP, `maxMissedCleavages = 4`) FDR boundary differences on low-depth plant datasets while `MaxQuant-Rust-Turbo` itself remains 100% bit-identical to Stock `v2.7.5.0`.

