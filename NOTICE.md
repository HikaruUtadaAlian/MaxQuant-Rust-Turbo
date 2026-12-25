# Third-Party Notices & Non-Affiliation Statement / 第三方声明与非官方附属说明

## 1. Non-Affiliation & Official MaxQuant Requirement (非官方声明与官方软件获取要求)

**MaxQuant-Rust-Turbo** is an **independent, open-source runtime acceleration plugin** (`DOTNET_STARTUP_HOOKS` + native Rust FFI shared library) developed for high-throughput proteomics research.

- **Not affiliated with or endorsed by the Max Planck Institute of Biochemistry or Jürgen Cox's group.**
- **Zero proprietary files included:** This repository does **NOT** redistribute, bundle, or modify on disk any proprietary MaxQuant binaries (`MaxQuantCmd.dll`, `MaxQuantTask.dll`, `MsLib.dll`, `MqUtil.dll`, etc.), decompiled MaxQuant source code, or vendor MS reader libraries (such as Thermo `RawFileReader`).
- **Official installation required:** To use this acceleration plugin, users must independently download and accept the license terms of official **MaxQuant (v2.7.x / .NET 8)** from **[https://www.maxquant.org/](https://www.maxquant.org/)**.
- **Zero core algorithm modification:** All hot-path optimizations (Rust FFI Andromeda binomial scoring, PTM localization scoring, `.apl` precursor header scanning, 20-byte modified-peptide index scanning, deisotoping lookup, lazy score-table memoization, and cross-process atomic work-stealing) strictly preserve MaxQuant and Andromeda's original mathematical definitions and IEEE-754 floating-point invariants without modifying any scientific scoring, FDR, or quantification algorithm.

本项目（**MaxQuant-Rust-Turbo**）是一个**独立开发的开源运行时加速插件**（基于 `.NET 8` 原生 `DOTNET_STARTUP_HOOKS` 与零依赖 **Rust FFI** 原生动态库）：
- **非官方附属声明**：本项目与德国马普生物化学研究所（Max Planck Institute of Biochemistry）及 Jürgen Cox 课题组无官方隶属或背书关系。
- **不包含任何闭源文件或反编译源码**：本仓库**不包含**任何 MaxQuant 官方二进制文件（`.dll` / `.exe`）、反编译源码或仪器厂商闭源读谱组件；原始 MaxQuant 安装目录在磁盘上保持 **100% 原封不动**。使用者请自行前往 **[https://www.maxquant.org/](https://www.maxquant.org/)** 下载官方 MaxQuant v2.7.x 并遵守其许可协议。
- **零核心算法改动**：所有加速均严格保持 Andromeda 打分方程、二项分布对数伽马函数（Lanczos `Gammln`）、偶数舍入（Banker's Rounding）、硫同位素 `float32` 截断容差、位点定位与 FDR 统计模型 **100% 逐位/科学等价**。

---

## 2. Required Academic Citations for MaxQuant & Andromeda (学术引用要求)

If you use MaxQuant together with **MaxQuant-Rust-Turbo** in scientific publications, please cite the original MaxQuant and Andromeda papers:

1. **MaxQuant:** Cox, J. & Mann, M. MaxQuant enables high peptide identification rates, individualized p.p.b.-range mass accuracies and proteome-wide protein quantification. *Nature Biotechnology* **26**, 1367–1372 (2008). https://doi.org/10.1038/nbt.1511
2. **Andromeda Search Engine:** Cox, J., Neuhauser, N., Michalski, A., Scheltema, R. A., Olsen, J. V. & Mann, M. Andromeda: A Peptide Search Engine Integrated into the MaxQuant Environment. *Journal of Proteome Research* **10**(4), 1794–1805 (2011). https://doi.org/10.1021/pr101065j
3. **MaxQuant Linux / .NET Platform:** Tyanova, S., Temu, T. & Cox, J. The MaxQuant computational platform for mass spectrometry-based shotgun proteomics. *Nature Protocols* **11**, 2301–2319 (2016). https://doi.org/10.1038/nprot.2016.136

---

## 3. Open-Source Dependencies (开源依赖声明)

- **Lib.Harmony (`0Harmony`)** — Version `2.3.3`, Copyright (c) Andreas Pardeike, licensed under the **MIT License** (https://github.com/pardeike/Harmony), resolved via NuGet (`<PackageReference Include="Lib.Harmony" Version="2.3.3" />`).
- **Rust Standard Library (`std`)** — `rust_core` uses **zero external crates** (`[dependencies]` is empty) to guarantee deterministic compilation, minimal attack surface, and long-term reproducibility.
