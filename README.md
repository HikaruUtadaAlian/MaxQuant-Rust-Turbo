# MaxQuant-Rust-Turbo

**Zero-Algorithm-Change Native Rust (AVX2 FFI) + `.NET 8` StartupHook Runtime Accelerator & Multi-Node Slurm Dispatcher for MaxQuant v2.7.x**

**基于零依赖 Rust 原生内核 (`libmaxquant_rust_core`) 与 `.NET 8` `DOTNET_STARTUP_HOOKS` 的 MaxQuant v2.7.x 零算法改动加速与超算多节点并发插件**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Rust: Zero-External-Crates](https://img.shields.io/badge/Rust-1.78%2B%20(Zero%20Deps)-orange.svg)](rust_core/Cargo.toml)
[![.NET: 8.0 StartupHook](https://img.shields.io/badge/.NET-8.0%20StartupHook-512BD4.svg)](MaxQuantTurboHook/MaxQuantTurboHook.csproj)
[![Calibration: 0-ULP Bit-Exact](https://img.shields.io/badge/Calibration-0%20ULP%20Bit--Exact-brightgreen.svg)](docs/ARCHITECTURE_AND_CALIBRATION.md)

---

## ⚠️ Important Notice & Clear Attribution / 重要声明与版权标注

> **Please read carefully before use / 使用前请仔细阅读：**
>
> 1. **Independent Open-Source Acceleration Plugin (非官方独立开源加速插件)**
>    `MaxQuant-Rust-Turbo` is an **independent, third-party runtime acceleration plugin** authored from scratch in **Rust** and **C# (.NET 8)**. It is **not** affiliated with, endorsed by, or an official product of the Max Planck Institute of Biochemistry or Prof. Jürgen Cox's laboratory.
>    本项目是由研究者独立用 **Rust + C# (.NET 8)** 编写的运行时加速插件，与德国马普生物化学研究所（Max Planck Institute of Biochemistry）及 Jürgen Cox 课题组无官方隶属关系。
>
> 2. **Zero Proprietary Files & Zero Disk Modification (不含任何闭源文件、不改动原版任何字节)**
>    - This repository contains **100% original open-source Rust and C# hook code only** (MIT Licensed). It redistributes **ZERO** official MaxQuant binaries (`.dll` / `.exe`), **ZERO** decompiled MaxQuant files, and **ZERO** vendor raw-reader libraries.
>    - Your existing MaxQuant installation folder remains **100% untouched on disk** (safe for shared lab servers where colleagues rely on unmodified MaxQuant). Acceleration activates **only in memory** when launched via `scripts/mq_turbo_run.sh` (or `DOTNET_STARTUP_HOOKS`).
>    - Users must download official **MaxQuant v2.7.x** directly from **[https://www.maxquant.org/](https://www.maxquant.org/)** and comply with its official license terms.
>
> 3. **Zero Core Scientific Algorithm Change (零核心科学算法改动，多轮逐位校正)**
>    Every optimization preserves MaxQuant and Andromeda's exact mathematical formulas, IEEE-754 64-bit physical constants, Lanczos `Gammln` binomial scoring, midpoint banker's rounding (`round_ties_even`), single-precision `(float)(sulphurShift / charge)` isotope tolerance truncation, PTM site localization, and target-decoy FDR control.
>
> 4. **Mandatory Academic Citations (学术论文引用要求)**
>    When publishing results processed with MaxQuant + `MaxQuant-Rust-Turbo`, **always cite the original MaxQuant and Andromeda papers**:
>    - Cox, J. & Mann, M. *Nature Biotechnology* **26**, 1367–1372 (2008). https://doi.org/10.1038/nbt.1511
>    - Cox, J. *et al.* *Journal of Proteome Research* **10**(4), 1794–1805 (2011). https://doi.org/10.1021/pr101065j

---

## 🚀 Why MaxQuant-Rust-Turbo? / 核心解决的六大底层瓶颈

Profiling MaxQuant v2.7.5.0 on high-core Linux servers (64–128 threads, open/multi-PTM searches such as lysine lactylation, β-hydroxybutyrylation, acetylation, succinylation, crotonylation) revealed six severe CPU, memory-allocation, and process-dispatch bottlenecks that waste **70%–95%** of search wall-clock time without contributing to scientific accuracy:

1. **`CachedAndromedaScore` Eager Table Explosion (`1,138.5×` faster)**
   Stock `AndromedaAnalysis` constructs a dense `500 × 500 × TopX` binomial lookup table (**251.5 million `LnProb` + 754.5 million `Gammln` calls ≈ 56 s of 100% CPU**) on **every single nonempty `.apl` chunk**! Replaced by `O(1)` initialization + thread-local lazy memoization backed by native Rust `mq_rust_score_func` (`676.40 s -> 0.59 s` across 12 chunks, `0 ULP` error).
2. **Native Rust `AndromedaScore` & PTM Localization FFI Kernels (`RustScoreQ` & `RustPositioning`)**
   Replaces `AndromedaScore.ScoreQSearchEngineM` and `AndromedaScorePositioning.ScoreQSafeFast` with zero-allocation native Rust AVX2 kernels (`libmaxquant_rust_core.so` / `.dylib`) invoked via zero-overhead C# 9 unmanaged `[Cdecl]` function pointers (`delegate* unmanaged[Cdecl]<...>`).
3. **Native Rust `.apl` Precursor Header Scanner (`10.2×–11.2×` faster)**
   Stock `AndromedaAnalysis.GetMassRanges` parses 100% of MS2 fragment peak lines (`String.Split('\t')` + `2× double.Parse`) solely to extract `mz=` and `charge=`. Rust `mq_rust_scan_apl_precursors` uses a 128 KB buffer and single-byte leading-digit rejection to skip 98%+ of lines.
4. **Native Rust 20-Byte Binary Modified-Peptide Index Scanner (`RustModPepScan` + `MQ3_FINISH` + `MQ3_CURSOR`)**
   - Eliminates temporary `modPeptides.ind_tm{i}` disk write + re-read I/O during `Preparing searches` (`mq_rust_sample_shard_masses`).
   - Replaces `O(N)` linear mass-bin seeking in `ModifiedPeptideSet.MoveToMass` with `O(log N)` binary lower-bound (`mq_rust_lower_bound_mass`).
   - Scans raw 20-byte `(i64 peptideIndex, f64 mass, i32 modHash)` records directly in Rust (`mq_rust_collect_peptide_indices`) without boxing millions of managed heap objects.
5. **Native Rust Isotope Sulfur-Shift Matcher (`5.4×` faster)**
   Replaces `SpectrumDeIsotoping.CollectFittingMasses` (`List<int>` + `int[]` allocation per isotope step) with a register-only first-hit Rust kernel preserving exact `(double)(float)(0.010913535600000301 / charge)` truncation.
6. **High-Concurrency Dispatch, Atomic Work-Stealing & Slurm Multi-Node Fan-Out**
   - Eliminates `2× Thread.Sleep` delays per `.apl` file and reuses open `ProteinSet` / `PeptideSet` / `ModifiedPeptideSet` handles across chunks within each worker.
   - Replaces static round-robin (`i = jobIndex; i += jobCount`) with atomic file-claim work-stealing so fast cores never sit idle behind heavy high-mass `.apl` stragglers.
   - Fixes `WorkDispatcher` 64 KB stdout/stderr pipe deadlocks, defaults to Workstation GC per external worker process (preventing `N_cores²` Server-GC thread explosions on 112-core servers), and supports native Slurm `srun` multi-node task fan-out (`MQ_TURBO_SLURM=1`).

---

## 🔬 Multi-Round Iterative Calibration Proof / 多轮反复逐位校正验证

To guarantee **zero scientific drift**, `MaxQuant-Rust-Turbo` underwent three iterative rounds of differential calibration directly against unmodified official MaxQuant v2.7.5.0 on Linux `x86_64` (full report in [`docs/ARCHITECTURE_AND_CALIBRATION.md`](docs/ARCHITECTURE_AND_CALIBRATION.md)):

### Round 1 & Round 2 — 75,500+ Randomized, Boundary, Adversarial & Multi-Threaded Vectors

Comparing 64-bit FNV-1a hashes over raw IEEE-754 output bits across **official Stock `MsLib.dll`**, **Pure-C# Fallback (`MQ_RUST=0`)**, and **Native Rust Hybrid (`MQ_RUST=1`)**:

| Subsystem / Kernel | Adversarial & Boundary Coverage | Stock MaxQuant v2.7.5.0 | Pure-C# Hook (`MQ_RUST=0`) | Native Rust FFI (`MQ_RUST=1`) | Bitwise Result |
|---|---|---|---|---|---|
| `ScoreFunc` (12,048 vecs + 8-thread `Parallel.For`) | `FixedP=true/false`, `n >= 500`, arbitrary `cacheSize`, concurrent threads | `0x41C3E2033CCB6E8F` | `0x41C3E2033CCB6E8F` | `0x41C3E2033CCB6E8F` | **`0 ULP` Exact** |
| `ScoreQSearchEngineM` (26,000 vecs) | PPM & Da, dependent neutral-loss chains, `nlen` overrides, tie midpoints, banker's rounding at `1200.0 Da` | `0x90E5C86438D97AC2` | `0x90E5C86438D97AC2` | `0x90E5C86438D97AC2` | **`0 ULP` Exact** |
| `ScoreQSafeFast` (10,000 vecs) | PTM site localization permutations, empty MS2 spectra (`n=0, k=0`), rank thresholds | `0x5D6DEFA4EDCCD7A1` | `0x5D6DEFA4EDCCD7A1` | `0x5D6DEFA4EDCCD7A1` | **`0 ULP` Exact** |
| `SpectrumDeIsotoping` (25,000 vecs) | Exact boundary between `float32` and `float64` `sulphurShift / charge` (`z = 1..6`) | `0x6C2B3B1E9A64298A` | `0x6C2B3B1E9A64298A` | `0x6C2B3B1E9A64298A` | **`0 diff` Exact (`5.4×`)** |
| `ModifiedPeptideSet` (310 multi-shard sweeps) | 3 binary shards, duplicate boundary mass runs, tight `maxEntries=1` saturation, `MoveToMass` cursor | `0x8E8F16945BA49A7D` | `0x8E8F16945BA49A7D` | `0x8E8F16945BA49A7D` | **`0 diff` Exact (`2.1×`)** |
| `AndromedaAnalysis.GetMassRanges` (50,000 spectra) | UTF-8 BOM `.apl`, `charge=2`/`2+`/`3+`, identical `min1` tie intervals, empty MS2 blocks | `0x16AB6AAF6D1C1CCA` | `0x16AB6AAF6D1C1CCA` | `0x16AB6AAF6D1C1CCA` | **`0 ULP` Exact (`11.2×`)** |

### Round 3 — Full 45-Stage End-to-End Orbitrap `.raw` Calibration & Speedup Benchmark

Executed end-to-end across all 45 MaxQuant v2.7.5.0 stages on a real 572 MB Thermo Orbitrap `.raw` run (`8` worker threads, human reference FASTA subset, `Carbamidomethyl (C)` fixed + `Oxidation (M)`, `Acetyl (Protein N-term)`, `Acetyl (K)` variable modifications):

- **End-to-End 45-Stage Wall Time:** **`1,166.37 s` (Stock) $\rightarrow$ `651.57 s` (`MaxQuant-Rust-Turbo v0.4.0`)** (**`1.79×` overall pipeline speedup**, **`44.1%` total wall-time reduction**, including fixed single-file Thermo `.raw` 3D peak detection).
- **Combined Andromeda Search Stages (`First Search` + `Main Search` + `Second Peptide Search`):** **`466.42 s` $\rightarrow$ `81.36 s` (`5.73×` faster!)**
- **Binary & Scientific Equivalence (`100.0%` SHA-256 Byte-for-Byte Match):**
  - **`21 / 21` Andromeda `.res` search output files:** **100% SHA-256 identical (`0` byte differences)**
  - **All 7 final `combined/txt/*.txt` tables:** **100% SHA-256 identical** (`msms.txt`: `464 == 464` rows, `584b4f7b6fb09dbc`; `evidence.txt`: `352 == 352` rows, `18ebd7664862646a`; `peptides.txt`: `196 == 196` rows, `4207075fd2ad86b7`; `modificationSpecificPeptides.txt`: `205 == 205` rows, `979aa8d08ac754bd`; `proteinGroups.txt`: `58 == 58` rows, `64f022cf0f1b4497`; `Oxidation (M)Sites.txt`: `04a5597fde344cd6 == 04a5597fde344cd6`).

| MaxQuant Pipeline Stage (`#runningTimes.txt`) | Official Stock v2.7.5.0 | `MaxQuant-Rust-Turbo v0.4.0` | Stage Speedup |
|---|---:|---:|---:|
| `Second peptide search` | `157.06 s` | **`25.41 s`** | **`6.18×`** |
| `MS/MS first search` | `160.18 s` | **`28.79 s`** | **`5.56×`** |
| `MS/MS main search` | `149.18 s` | **`27.17 s`** | **`5.49×`** |
| `Finish protein assembly` (PTM site localization) | `56.02 s` | **`24.44 s`** | **`2.29×`** |
| `Preparing searches` (`ModifiedPeptideSet.Finish`) | `166.09 s` | **`128.86 s`** | **`1.29×`** |
| `Deisotoping` (`SpectrumDeIsotoping`) | `107.10 s` | **`86.79 s`** | **`1.23×`** |
| **Total 45-Stage Wall-Clock Time** | **`1,166.37 s`** | **`651.57 s`** | **`1.79×`** |

### Round 4 — Multi-PTM × Multi-Scale Validation Against Published Authors' MaxQuant Results / 跨修饰、跨规模真实发表数据集位点复现对比

To verify both **same-version bit-exactness** (`Stock v2.7.5.0` vs `MaxQuant-Rust-Turbo`) and **cross-version biological reproducibility** against published proteomics studies across diverse lysine acylations, species, quantification chemistries (Label-Free & TMT), and dataset scales, we re-searched four public ProteomeXchange / iProX datasets end-to-end and compared the resulting `*Sites.txt` tables directly against the original authors' deposited MaxQuant outputs ([`docs/multiptm_author_benchmark.json`](docs/multiptm_author_benchmark.json)):

| Dataset (`PXD` / `iProX`) | Modification (`ΔMass`) | Scale, Species & Mode | Author MQ Ver. | Identified Sites (`Rust-Turbo` vs `Author`) | Site Ratio | `15-mer` Window Recall / Overlap | Class I (`Prob ≥ 0.75`) Overlap | Shared-Site Score Pearson `r` |
|---|---|---|---|---:|---:|---:|---:|---:|
| **`PXD060797`** (`IPX0011080002`)* | **`Kac`** (`+42.0106 Da`) | Small Prokaryotic (`0.65 GB`, 1 `.raw`, *S. mutans*, TMT6plex) | `v1.6.15.0` | **`1,096`** vs `1,020` | **`1.075×`** | **`99.5%`** (`1,015 / 1,020`) | **`99.4%`** | **`0.9954`** |
| **`PXD042160`** (`IPX0005513001`) | **`Khib`** (`+86.0368 Da`) | Single-Run Mammalian (`0.38 GB`, 1 `.raw`, *Sus scrofa*, Label-Free) | `v1.5.2.8` | **`4,533`** vs `4,531` | **`1.000×`** | **`87.8%`** (`3,950 / 4,499`) | **`92.3%`** | **`0.9325`** |
| **`PXD015645`** (`IPX0001791001`) | **`Kcr`** (`+68.0262 Da`) | Larger 2-Fraction Mammalian (`1.15 GB`, 2 `.raw`, *M. musculus* Swiss-Prot, TMT) | `v1.5.2.8` | **`4,945`** vs `4,526` | **`1.093×`** | **`95.3%`** (`4,305 / 4,516`) | **`95.2%`** | **`0.9389`** |
| **`PXD008475`** (`IPX0001091001`) | **`Ksucc`** (`+100.0160 Da`) | Medium 3-Replicate Plant (`0.79 GB`, 3 `.raw`, *F. vesca* exact FASTA, Label-Free) | `v1.4.1.2` | **`251`** vs `236` | **`1.064×`** | `40.7%` (`96 / 236`)† | `41.2%` | **`0.7204`** |

*\*On **`PXD060797`** (`TMT6plex`), we also ran an unmodified **Official Stock MaxQuant v2.7.5.0** baseline side-by-side: Stock `v2.7.5.0` and `MaxQuant-Rust-Turbo` produced **100.0% byte-for-byte SHA-256 identical `Acetyl (K)Sites.txt`** (`d08311274ed3da61 == d08311274ed3da61`, `1,096 == 1,096` sites).*
*†`PXD008475` is a low-depth (~240-site) 2014 plant dataset originally searched with **MaxQuant v1.4.1.2** (`maxMissedCleavages = 2`, legacy 1D empirical PEP) vs modern **v2.7.5.0** (`maxMissedCleavages = 4`, XGBoost multi-feature PEP rescoring), yielding nearly identical site counts (`251` vs `236`, `1.064×`) while reflecting 11 years of upstream MaxQuant PEP/FDR boundary evolution on borderline low-intensity spectra.*

---

## 🛠️ Build & Quick Start / 编译与快速使用指南

### Prerequisites / 环境要求
- Official **MaxQuant v2.7.x** (downloaded from [https://www.maxquant.org/](https://www.maxquant.org/), which bundles `.NET 8` under `MaxQuant/dotnet8/dotnet` or uses system `.NET 8 SDK`).
- **Rust Toolchain** (`rustc` / `cargo >= 1.78`, zero external crate downloads required!) + **.NET 8 SDK** (`dotnet`).

### 1. One-Command Build / 一键编译

```bash
git clone https://github.com/HikaruUtadaAlian/MaxQuant-Rust-Turbo.git
cd MaxQuant-Rust-Turbo
./scripts/build.sh
```

This runs all 7 Rust IEEE-754 unit tests (`cargo test --release`), compiles `libmaxquant_rust_core.so` (Linux) / `libmaxquant_rust_core.dylib` (macOS), compiles `MaxQuantTurboHook.dll`, and stages them together in `MaxQuantTurboHook/bin/Release/net8.0/`.

### 2. Run Accelerated MaxQuant (Zero Modification to Original MaxQuant Folder!) / 单机多核加速运行

```bash
./scripts/mq_turbo_run.sh /path/to/MaxQuant_v2.7.5.0 /path/to/mqpar.xml
```

To run an unmodified Stock MaxQuant baseline with the exact same launcher for A/B comparison:

```bash
./scripts/mq_turbo_run.sh /path/to/MaxQuant_v2.7.5.0 /path/to/mqpar.xml --stock
```

### 3. Run Multi-Node Slurm Cluster Fan-Out / 超算 Slurm 多节点并发运行

```bash
MQ_TURBO_SLURM=1 \
MQ_TURBO_SLURM_PART=normal \
MQ_TURBO_SLURM_CPUS=1 \
MQ_TURBO_SLURM_TIME=06:00:00 \
  ./scripts/mq_turbo_run.sh /path/to/MaxQuant_v2.7.5.0 /path/to/mqpar.xml
```

### 4. Run Standalone 75,500-Vector Differential Calibration Against Your Own MaxQuant / 自行复现逐位差分校正

```bash
export MAXQUANT_BIN=/path/to/MaxQuant_v2.7.5.0/bin
dotnet build calibration/DifferentialCalibration.csproj -c Release
cp -f "$MAXQUANT_BIN"/*.dll calibration/bin/Release/net8.0/

# 1) Official Stock baseline
dotnet calibration/bin/Release/net8.0/DifferentialCalibration.dll STOCK

# 2) Rust-accelerated hybrid
DOTNET_STARTUP_HOOKS="$(pwd)/MaxQuantTurboHook/bin/Release/net8.0/MaxQuantTurboHook.dll" \
MQ_TURBO=1 MQ_RUST=1 \
  dotnet calibration/bin/Release/net8.0/DifferentialCalibration.dll RUST
```

---

## ⚙️ Environment Variable Controls / 细粒度开关（可逐项独立启停）

| Variable | Default | Description |
|---|---:|---|
| `MQ_TURBO` | `1` | Master switch (`0` disables all hooks and runs 100% stock MaxQuant) |
| `MQ_RUST` | `1` | Enable native Rust FFI shared library (`0` falls back to pure-C# `TurboV3` patches) |
| `MQ_RUST_SCORE` | `1` | Native Rust `AndromedaScore.ScoreQSearchEngineM` kernel |
| `MQ_RUST_POS` | `1` | Native Rust `AndromedaScorePositioning.ScoreQSafeFast` PTM localization kernel |
| `MQ_RUST_MODPEP` | `1` | Native Rust 20-byte binary modified-peptide index scanner |
| `MQ_RUST_DEISO` | `1` | Native Rust `SpectrumDeIsotoping` float32 sulfur-shift kernel |
| `MQ_RUST_APL` | `1` | Native Rust 128 KB buffered `.apl` precursor header scanner |
| `MQ3_SCORE` | `1` | Lazy `CachedAndromedaScore` memoization (eliminates 251.5M eager `LnProb` calls/chunk) |
| `MQ3_FINISH` | `1` | Direct 20-byte block scan in `ModifiedPeptideSet.Finish` |
| `MQ3_CURSOR` | `1` | `O(log N)` binary search `MoveToMass` + `O(1)` single-shard `FastFloor` |
| `MQ_TURBO_WORKSTEAL` | `1` | Cross-process atomic `.apl` work-stealing + persistent peptide-index handle reuse |
| `MQ_TURBO_SKIP_LEAF_HOOK` | `1` | Fast-return before loading Harmony/Rust inside `Joining_temporary_mass_lists` leaf micro-tasks |
| `MQ_TURBO_SLURM` | `0` | Dispatch parallel `MaxQuantTask.dll` jobs across Slurm nodes via `srun` |
| `DOTNET_gcServer` | `0` | Safe Workstation GC per worker process (if set to `1`, `DOTNET_GCHeapCount` defaults to `2`) |

---

## 📂 Repository Structure / 仓库结构

```text
MaxQuant-Rust-Turbo/
├── LICENSE                                  # MIT License (for all code in this repository)
├── NOTICE.md                                # Explicit non-affiliation & official MaxQuant citation notice
├── README.md                                # Bilingual documentation (English & 中文)
├── rust_core/                               # Zero-dependency native Rust FFI crate (cdylib + rlib)
│   ├── Cargo.toml
│   └── src/
│       ├── lib.rs                           # Exact MqUtil IEEE-754 constants + 7 unit tests
│       ├── score.rs                         # Lanczos Gammln, binomial cache, ScoreQSearchEngineM, ScoreQSafeFast
│       ├── modpep.rs                        # 20-byte binary shard scanner, Finish sampler, LowerBoundMass
│       ├── deisotope.rs                     # Float32 sulfur-shift first-hit isotope matcher
│       └── apl.rs                           # 128 KB buffered .apl precursor header scanner
├── MaxQuantTurboHook/                       # .NET 8 DOTNET_STARTUP_HOOKS assembly
│   ├── MaxQuantTurboHook.csproj             # References Lib.Harmony 2.3.3 via NuGet (no proprietary DLLs)
│   ├── StartupHook.cs                       # Process dispatch, work-stealing, index reuse, Slurm fan-out
│   ├── TurboV3.cs                           # Lazy score transpiler, Finish/MoveToMass patches, ScoreGuard
│   └── RustNative.cs                        # Unmanaged [Cdecl] function pointers & Harmony FFI bridges
├── calibration/                             # Reproducible 75,500-vector differential calibration suite
│   ├── DifferentialCalibration.csproj       # Links user's local $(MAXQUANT_BIN) at build time
│   └── Program.cs
├── scripts/
│   ├── build.sh                             # One-command Rust + .NET 8 build & test script
│   └── mq_turbo_run.sh                      # Production single-node & Slurm launcher
└── docs/
    ├── ARCHITECTURE_AND_CALIBRATION.md      # Deep-dive bottleneck & 4-round calibration report
    └── multiptm_author_benchmark.json       # Multi-PTM × multi-scale author comparison metrics
```

---

## 📜 License

All original Rust and C# source code in this repository is released under the **[MIT License](LICENSE)**. See **[`NOTICE.md`](NOTICE.md)** for third-party notices and required citations for MaxQuant & Andromeda.
