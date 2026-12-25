#nullable disable
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Linq.Expressions;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;
using HarmonyLib;

/// <summary>
/// P/Invoke & Harmony bridge binding MaxQuant v2.7.x (`MsLib.dll`) hot loops to the
/// native Rust shared library (`libmaxquant_rust_core.so` / `libmaxquant_rust_core.dylib`).
/// Falls back transparently to pure-C# TurboV3 patches if `MQ_RUST=0` or the native binary is absent.
/// </summary>
internal static unsafe class RustNative
{
    private static bool _loaded;
    private static IntPtr _libHandle;

    // Zero-overhead unmanaged function pointers resolved via NativeLibrary.GetExport
    private static delegate* unmanaged[Cdecl]<uint> _fnVersion;
    private static delegate* unmanaged[Cdecl]<int, int, int, double, byte, double, double, double> _fnScoreFunc;
    private static delegate* unmanaged[Cdecl]<
        double, byte, int,
        int, double*, short*, short*,
        int, double*, int*,
        int, double,
        byte*, int, int*,
        double, byte, double, double,
        int*, int,
        int*, double> _fnScoreQSearchEngineM;
    private static delegate* unmanaged[Cdecl]<
        double, byte, int,
        int, double*, short*, short*,
        int, double*, int*,
        double, byte,
        double, byte, double, double,
        int*, int,
        int*, int*, double> _fnScoreQSafeFast;
    private static delegate* unmanaged[Cdecl]<double*, long, long, double, long> _fnLowerBoundMass;
    private static delegate* unmanaged[Cdecl]<
        byte*, int, int,
        double*, double*, int, double,
        double*, int,
        long*, long*, long*, int, long,
        long*, int> _fnCollectPeptideIndices;
    private static delegate* unmanaged[Cdecl]<byte*, int, long, long, double*, long, long> _fnSampleShardMasses;
    private static delegate* unmanaged[Cdecl]<int, double, double*, double*, int, int, int> _fnFindFirstFittingMass;
    private static delegate* unmanaged[Cdecl]<byte*, int, double*, int*, int, int> _fnScanAplPrecursors;

    // Compiled zero-boxing field/property readers for ScoreArgs, CachedAndromedaScore, AndromedaParams
    private static Type _tCachedScore;
    private static Type _tPeakAnnot;
    private static Func<object, double> _saTol;
    private static Func<object, bool> _saIsPpm;
    private static Func<object, int> _saTopx;
    private static Func<object, double> _casWin;
    private static Func<object, bool> _casFixedP;
    private static Func<object, double> _casLnp;
    private static Func<object, double> _casLnq;
    private static Func<object, double, int, double> _spGetDeltaM;

    public static bool IsLoaded => _loaded;

    private static bool EnvOn(string name, string def = "1")
    {
        string v = Environment.GetEnvironmentVariable(name);
        return string.IsNullOrEmpty(v) ? def == "1" : v.Trim() == "1";
    }

    public static bool TryInitialize(string hookDir, bool verbose)
    {
        if (!EnvOn("MQ_RUST", "1"))
            return false;
        if (_loaded)
            return true;

        var candidates = new List<string>();
        string envPath = Environment.GetEnvironmentVariable("MQ_RUST_LIB");
        if (!string.IsNullOrEmpty(envPath))
            candidates.Add(envPath);

        string ext = RuntimeInformation.IsOSPlatform(OSPlatform.OSX) ? ".dylib"
                   : RuntimeInformation.IsOSPlatform(OSPlatform.Windows) ? ".dll"
                   : ".so";
        string prefix = RuntimeInformation.IsOSPlatform(OSPlatform.Windows) ? "" : "lib";
        string libFile = $"{prefix}maxquant_rust_core{ext}";

        if (!string.IsNullOrEmpty(hookDir))
        {
            candidates.Add(Path.Combine(hookDir, libFile));
            candidates.Add(Path.GetFullPath(Path.Combine(hookDir, "..", "..", "..", "..", "rust_core", "target", "release", libFile)));
            candidates.Add(Path.GetFullPath(Path.Combine(hookDir, "..", "..", "..", "..", "lib", libFile)));
        }

        foreach (string cand in candidates)
        {
            if (!File.Exists(cand))
                continue;
            if (NativeLibrary.TryLoad(cand, out _libHandle))
            {
                BindExports();
                uint ver = _fnVersion != null ? _fnVersion() : 0u;
                _loaded = ver >= 400;
                if (_loaded && verbose)
                    Console.Error.WriteLine($"[MQ-Rust] Loaded native Rust kernel v{ver} ({cand})");
                return _loaded;
            }
        }
        return false;
    }

    private static IntPtr Sym(string name) =>
        NativeLibrary.TryGetExport(_libHandle, name, out IntPtr addr) ? addr : IntPtr.Zero;

    private static void BindExports()
    {
        _fnVersion = (delegate* unmanaged[Cdecl]<uint>)Sym("mq_rust_version");
        _fnScoreFunc = (delegate* unmanaged[Cdecl]<int, int, int, double, byte, double, double, double>)Sym("mq_rust_score_func");
        _fnScoreQSearchEngineM = (delegate* unmanaged[Cdecl]<
            double, byte, int, int, double*, short*, short*, int, double*, int*, int, double,
            byte*, int, int*, double, byte, double, double, int*, int, int*, double>)Sym("mq_rust_score_q_search_engine_m");
        _fnScoreQSafeFast = (delegate* unmanaged[Cdecl]<
            double, byte, int, int, double*, short*, short*, int, double*, int*, double, byte,
            double, byte, double, double, int*, int, int*, int*, double>)Sym("mq_rust_score_q_safe_fast");
        _fnLowerBoundMass = (delegate* unmanaged[Cdecl]<double*, long, long, double, long>)Sym("mq_rust_lower_bound_mass");
        _fnCollectPeptideIndices = (delegate* unmanaged[Cdecl]<
            byte*, int, int, double*, double*, int, double, double*, int,
            long*, long*, long*, int, long, long*, int>)Sym("mq_rust_collect_peptide_indices");
        _fnSampleShardMasses = (delegate* unmanaged[Cdecl]<byte*, int, long, long, double*, long, long>)Sym("mq_rust_sample_shard_masses");
        _fnFindFirstFittingMass = (delegate* unmanaged[Cdecl]<int, double, double*, double*, int, int, int>)Sym("mq_rust_find_first_fitting_mass");
        _fnScanAplPrecursors = (delegate* unmanaged[Cdecl]<byte*, int, double*, int*, int, int>)Sym("mq_rust_scan_apl_precursors");
    }

    private static Func<object, T> CompileFieldGetter<T>(Type targetType, string fieldName)
    {
        var fi = AccessTools.Field(targetType, fieldName);
        if (fi == null) return null;
        var p = Expression.Parameter(typeof(object), "o");
        var body = Expression.Field(Expression.Convert(p, targetType), fi);
        return Expression.Lambda<Func<object, T>>(body, p).Compile();
    }

    private static Func<object, T> CompilePropGetter<T>(Type targetType, string propName)
    {
        var pi = AccessTools.Property(targetType, propName);
        if (pi == null) return null;
        var p = Expression.Parameter(typeof(object), "o");
        var body = Expression.Property(Expression.Convert(p, targetType), pi);
        return Expression.Lambda<Func<object, T>>(body, p).Compile();
    }

    public static double EvalScoreFunc(int n, int k, int topx, double w, bool fixedP, double lnp, double lnq) =>
        _fnScoreFunc(n, k, topx, w, fixedP ? (byte)1 : (byte)0, lnp, lnq);

    public static void InstallPatches(Harmony h, Assembly msLib, bool verbose)
    {
        if (!_loaded)
            return;

        Type T(string n) => msLib.GetType("MsLib." + n, throwOnError: false);
        var active = new List<string>();

        _tCachedScore = T("Search.CachedAndromedaScore");
        if (_tCachedScore != null)
        {
            _casWin = CompilePropGetter<double>(_tCachedScore, "TopxWindow");
            _casFixedP = CompilePropGetter<bool>(_tCachedScore, "FixedP");
            _casLnp = CompilePropGetter<double>(_tCachedScore, "Lnp");
            _casLnq = CompilePropGetter<double>(_tCachedScore, "Lnq");
        }

        // 1. AndromedaScore.ScoreQSearchEngineM -> Rust
        Type tScore = T("Search.AndromedaScore");
        if (tScore != null && EnvOn("MQ_RUST_SCORE", "1") && _fnScoreQSearchEngineM != null)
        {
            var mScoreQ = AccessTools.Method(tScore, "ScoreQSearchEngineM");
            if (mScoreQ != null)
            {
                Type tScoreArgs = mScoreQ.GetParameters()[0].ParameterType;
                _saTol = CompileFieldGetter<double>(tScoreArgs, "tolerance");
                _saIsPpm = CompileFieldGetter<bool>(tScoreArgs, "isPpm");
                _saTopx = CompileFieldGetter<int>(tScoreArgs, "topx");
                if (_saTol != null && _saIsPpm != null && _saTopx != null && _casWin != null)
                {
                    h.Patch(mScoreQ, prefix: new HarmonyMethod(typeof(RustNative), nameof(ScoreQSearchEngineMPrefix)));
                    active.Add("RustScoreQ");
                }
            }
        }

        // 2. AndromedaScorePositioning.ScoreQSafeFast -> Rust
        Type tPos = T("Search.AndromedaScorePositioning");
        if (tPos != null && EnvOn("MQ_RUST_POS", "1") && _fnScoreQSafeFast != null && _casWin != null)
        {
            var mSafeFast = AccessTools.Method(tPos, "ScoreQSafeFast");
            if (mSafeFast != null)
            {
                _tPeakAnnot = mSafeFast.GetParameters()[1].ParameterType.GetElementType();
                if (_tPeakAnnot != null)
                {
                    h.Patch(mSafeFast, prefix: new HarmonyMethod(typeof(RustNative), nameof(ScoreQSafeFastPrefix)));
                    active.Add("RustPositioning");
                }
            }
        }

        // 3. ModifiedPeptideSet (Finish, MoveToMass, GetPeptideIndices) -> Rust
        Type tModSet = T("Data.ModPep.ModifiedPeptideSet");
        if (tModSet != null && EnvOn("MQ_RUST_MODPEP", "1"))
        {
            var mGetIdx = AccessTools.Method(tModSet, "GetPeptideIndices");
            if (mGetIdx != null && _fnCollectPeptideIndices != null)
            {
                h.Patch(mGetIdx, prefix: new HarmonyMethod(typeof(RustNative), nameof(GetPeptideIndicesPrefix)));
                active.Add("RustModPepScan");
            }
        }

        // 4. SpectrumDeIsotoping.CollectFittingMasses -> Rust
        Type tDeiso = T("Search.SpectrumDeIsotoping");
        if (tDeiso != null && EnvOn("MQ_RUST_DEISO", "1") && _fnFindFirstFittingMass != null)
        {
            var mFit = AccessTools.Method(tDeiso, "CollectFittingMasses");
            if (mFit != null)
            {
                h.Patch(mFit, prefix: new HarmonyMethod(typeof(RustNative), nameof(CollectFittingMassesPrefix)));
                active.Add("RustDeisotope");
            }
        }

        // 5. AndromedaAnalysis.GetMassRanges -> Rust .apl header scanner
        Type tAa = T("Search.AndromedaAnalysis");
        if (tAa != null && EnvOn("MQ_RUST_APL", "1") && _fnScanAplPrecursors != null)
        {
            var mGetRanges = AccessTools.Method(tAa, "GetMassRanges");
            if (mGetRanges != null)
            {
                Type tAp = mGetRanges.GetParameters()[0].ParameterType;
                var mDelta = AccessTools.Method(tAp, "GetPeptideDeltaM", new[] { typeof(double), typeof(int) });
                if (mDelta != null)
                {
                    var pObj = Expression.Parameter(typeof(object), "sp");
                    var pMass = Expression.Parameter(typeof(double), "m");
                    var pCh = Expression.Parameter(typeof(int), "z");
                    _spGetDeltaM = Expression.Lambda<Func<object, double, int, double>>(
                        Expression.Call(Expression.Convert(pObj, tAp), mDelta, pMass, pCh),
                        pObj, pMass, pCh).Compile();
                    h.Patch(mGetRanges, prefix: new HarmonyMethod(typeof(RustNative), nameof(GetMassRangesPrefix)));
                    active.Add("RustAplScan");
                }
            }
        }

        if (verbose && active.Count > 0)
            Console.Error.WriteLine($"[MQ-Rust] Active native Rust FFI kernels: {string.Join(",", active)}");
    }

    public static long LowerBoundMass(double[] masses, long startBin, double targetMass)
    {
        if (!_loaded || _fnLowerBoundMass == null || masses == null || masses.Length == 0)
            return -1;
        fixed (double* mp = masses)
        {
            return _fnLowerBoundMass(mp, masses.LongLength, startBin, targetMass);
        }
    }

    public static bool SampleShardMasses(string path, long recordCount, long binSize, double[] dstMasses, long dstOffset, long expectedBins)
    {
        if (!_loaded || _fnSampleShardMasses == null)
            return false;
        byte[] utf8 = Encoding.UTF8.GetBytes(path);
        fixed (byte* pp = utf8)
        fixed (double* mp = &dstMasses[dstOffset])
        {
            long got = _fnSampleShardMasses(pp, utf8.Length, recordCount, binSize, mp, expectedBins);
            return got == expectedBins;
        }
    }

    // -------------------------------------------------------------------------
    // Prefix 1: AndromedaScore.ScoreQSearchEngineM -> Rust
    // -------------------------------------------------------------------------
    public static bool ScoreQSearchEngineMPrefix(
        object __0,          // ScoreArgs args
        int __1,             // int nmasses
        double[] __2,        // double[] masses
        short[] __3,         // short[] dependent
        short[] __4,         // short[] ranks
        int __5,             // int nspec
        double* __6,         // double* specMasses
        int* __7,            // int* specTopx
        int __10,            // int nlen
        double __13,         // double mass
        bool[] __14,         // bool[] bins
        int __15,            // int nbins
        int[] __16,          // int[] binInds
        object __17,         // ICachedAndromedaScore cachedAndromedaScore
        int[] __18,          // int[] topIntens
        ref int __19,        // out int nmatches
        ref double __result)
    {
        if (__17 == null || __17.GetType() != _tCachedScore || __2 == null || __16 == null)
            return true;

        double tol = _saTol(__0);
        byte isPpm = _saIsPpm(__0) ? (byte)1 : (byte)0;
        int topx = _saTopx(__0);
        double win = _casWin(__17);
        byte fixedP = _casFixedP(__17) ? (byte)1 : (byte)0;
        double lnp = _casLnp(__17);
        double lnq = _casLnq(__17);
        int ntop = __18 != null ? __18.Length : 0;

        int nmatches = 0;
        fixed (double* pMasses = __2)
        fixed (short* pDep = __3)
        fixed (short* pRanks = __4)
        fixed (bool* pBins = __14)
        fixed (int* pBinInds = __16)
        fixed (int* pTopInt = __18)
        {
            __result = _fnScoreQSearchEngineM(
                tol, isPpm, topx,
                __1, pMasses, pDep, pRanks,
                __5, __6, __7,
                __10, __13,
                (byte*)pBins, __15, pBinInds,
                win, fixedP, lnp, lnq,
                pTopInt, ntop,
                &nmatches);
        }
        __19 = nmatches;
        return false;
    }

    // -------------------------------------------------------------------------
    // Prefix 2: AndromedaScorePositioning.ScoreQSafeFast -> Rust
    // -------------------------------------------------------------------------
    [ThreadStatic] private static int[] _posMatchIdxBuf;

    public static bool ScoreQSafeFastPrefix(
        double[] __0,        // double[] masses
        Array __1,           // PeakAnnotation[] annotations
        short[] __2,         // short[] dependent
        short[] __3,         // short[] ranks
        double[] __4,        // double[] specMasses
        float[] __5,         // float[] specIntensities
        int[] __6,           // int[] specTopx
        double __7,          // double tolerance
        bool __8,            // bool isPpm
        int __9,             // int topx
        ref Array __10,      // out PeakAnnotation[] annotOut
        double __11,         // double mass
        object __12,         // ICachedAndromedaScore cachedAndromedaScore
        int[] __13,          // int[] topIntens
        bool __14,           // bool positioning
        ref double __result)
    {
        if (__12 == null || __12.GetType() != _tCachedScore || __0 == null || __1 == null || __2 == null || __4 == null || __5 == null || __6 == null)
            return true;

        int nmasses = __0.Length;
        int nspec = __4.Length;
        if (__1.Length != nmasses || __2.Length != nmasses || __5.Length != nspec || __6.Length != nspec)
        {
            __10 = Array.CreateInstance(_tPeakAnnot, 0);
            __result = 0.0;
            return false;
        }
        if (nspec == 0)
        {
            __10 = Array.CreateInstance(_tPeakAnnot, 0);
            // Still evaluate ScoreFuncM with k=0, n counted on non-dependent fragments!
        }

        if (_posMatchIdxBuf == null || _posMatchIdxBuf.Length < nmasses)
            _posMatchIdxBuf = new int[Math.Max(nmasses, 256)];

        double win = _casWin(__12);
        byte fixedP = _casFixedP(__12) ? (byte)1 : (byte)0;
        double lnp = _casLnp(__12);
        double lnq = _casLnq(__12);
        int ntop = __13 != null ? __13.Length : 0;
        int matchedLen = 0;

        fixed (double* pMasses = __0)
        fixed (short* pDep = __2)
        fixed (short* pRanks = __3)
        fixed (double* pSpecM = __4)
        fixed (int* pSpecTopx = __6)
        fixed (int* pTopInt = __13)
        fixed (int* pOutIdx = _posMatchIdxBuf)
        {
            __result = _fnScoreQSafeFast(
                __7, __8 ? (byte)1 : (byte)0, __9,
                nmasses, pMasses, pDep, pRanks,
                nspec, pSpecM, pSpecTopx,
                __11, __14 ? (byte)1 : (byte)0,
                win, fixedP, lnp, lnq,
                pTopInt, ntop,
                pOutIdx, &matchedLen);
        }

        Array outArr = Array.CreateInstance(_tPeakAnnot, matchedLen);
        for (int i = 0; i < matchedLen; i++)
            outArr.SetValue(__1.GetValue(_posMatchIdxBuf[i]), i);
        __10 = outArr;
        return false;
    }

    // -------------------------------------------------------------------------
    // Prefix 3: ModifiedPeptideSet.GetPeptideIndices -> Rust 20-byte shard scan
    // -------------------------------------------------------------------------
    public static bool GetPeptideIndicesPrefix(
        int __0,                 // int maxEntries
        double[] __1,            // double[] minMasses
        IList<double> __2,       // IList<double> maxMasses
        double __3,              // double mass
        string ___folderName,
        double[] ___masses,
        long[] ___counts,
        long[] ___indexLengths,
        long[] ___indexLengthFloors,
        long ___binSize,
        ref long[] __result)
    {
        if (__0 <= 0 || __1 == null || __1.Length == 0 || __2 == null || __2.Count != __1.Length ||
            string.IsNullOrEmpty(___folderName) || ___masses == null || ___counts == null ||
            ___indexLengths == null || ___indexLengthFloors == null)
        {
            return true;
        }

        double[] maxArr = (__2 as double[]) ?? __2.ToArray();
        byte[] folderUtf8 = Encoding.UTF8.GetBytes(___folderName);
        long[] tempOut = new long[__0];

        int got;
        fixed (byte* pFolder = folderUtf8)
        fixed (double* pMin = __1)
        fixed (double* pMax = maxArr)
        fixed (double* pBinM = ___masses)
        fixed (long* pCounts = ___counts)
        fixed (long* pLens = ___indexLengths)
        fixed (long* pFloors = ___indexLengthFloors)
        fixed (long* pOut = tempOut)
        {
            got = _fnCollectPeptideIndices(
                pFolder, folderUtf8.Length, __0,
                pMin, pMax, __1.Length, __3,
                pBinM, ___masses.Length,
                pCounts, pLens, pFloors, ___counts.Length, ___binSize,
                pOut);
        }

        if (got < 0)
            return true; // Fall back safely on any error or out-of-range query

        if (got != tempOut.Length)
            Array.Resize(ref tempOut, got);
        __result = tempOut;
        return false;
    }

    // -------------------------------------------------------------------------
    // Prefix 4: SpectrumDeIsotoping.CollectFittingMasses -> Rust first-hit kernel
    // -------------------------------------------------------------------------
    public static bool CollectFittingMassesPrefix(
        int __0,                 // int index
        double __1,              // double m
        IList<double> __2,       // IList<double> masses
        IList<double> __3,       // IList<double> massErrors
        int __4,                 // int charge
        ref int[] __result)
    {
        if (__2 is not double[] ma || __3 is not double[] ea || ma.Length != ea.Length)
            return true;
        if (ma.Length == 0)
        {
            __result = Array.Empty<int>();
            return false;
        }

        int hit;
        fixed (double* pM = ma)
        fixed (double* pE = ea)
        {
            hit = _fnFindFirstFittingMass(__0, __1, pM, pE, ma.Length, __4);
        }

        __result = hit < 0 ? Array.Empty<int>() : new int[1] { hit };
        return false;
    }

    // -------------------------------------------------------------------------
    // Prefix 5: AndromedaAnalysis.GetMassRanges -> Rust .apl precursor scanner
    // -------------------------------------------------------------------------
    private const double MQ_PROTON_MASS = 1.0072764666; // Exact 0x3FF01DCDEDA13D2E

    public static bool GetMassRangesPrefix(
        object __0,              // AndromedaParams sp
        string __1,              // string name (.apl path)
        ref double[] __2,        // out double[] min
        ref double[] __3)        // out double[] max
    {
        if (__0 == null || string.IsNullOrEmpty(__1) || !File.Exists(__1))
            return true;

        byte[] pathUtf8 = Encoding.UTF8.GetBytes(__1);
        int cap = 16384;
        double[] mzBuf = new double[cap];
        int[] chBuf = new int[cap];
        int total;

        fixed (byte* pPath = pathUtf8)
        fixed (double* pMz = mzBuf)
        fixed (int* pCh = chBuf)
        {
            total = _fnScanAplPrecursors(pPath, pathUtf8.Length, pMz, pCh, cap);
        }

        if (total < 0)
            return true;

        if (total > cap)
        {
            mzBuf = new double[total];
            chBuf = new int[total];
            fixed (byte* pPath = pathUtf8)
            fixed (double* pMz = mzBuf)
            fixed (int* pCh = chBuf)
            {
                total = _fnScanAplPrecursors(pPath, pathUtf8.Length, pMz, pCh, total);
            }
            if (total < 0)
                return true;
        }

        if (total == 0)
        {
            __2 = Array.Empty<double>();
            __3 = Array.Empty<double>();
            return false;
        }

        // Exact match for stock GetMassRanges sorting & ReduceMinMax interval merging!
        double[] min1 = new double[total];
        double[] max1 = new double[total];
        int[] order = new int[total];
        for (int i = 0; i < total; i++)
        {
            double precMass = (mzBuf[i] - MQ_PROTON_MASS) * chBuf[i];
            double dm = _spGetDeltaM(__0, precMass, chBuf[i]);
            min1[i] = precMass - dm;
            max1[i] = precMass + dm;
            order[i] = i;
        }

        Array.Sort(order, (a, b) =>
        {
            int c = min1[a].CompareTo(min1[b]);
            return c != 0 ? c : a.CompareTo(b);
        });
        double[] sMin = new double[total];
        double[] sMax = new double[total];
        double runningMax = double.NegativeInfinity;
        for (int i = 0; i < total; i++)
        {
            int idx = order[i];
            sMin[i] = min1[idx];
            double mx = max1[idx];
            if (i == 0)
                runningMax = mx;
            else if (mx < runningMax)
                mx = runningMax;
            else
                runningMax = mx;
            sMax[i] = mx;
        }

        var rMin = new List<double>();
        var rMax = new List<double>();
        rMin.Add(sMin[0]);
        rMax.Add(sMax[0]);
        for (int i = 1; i < total; i++)
        {
            double lo = sMin[i];
            double hi = sMax[i];
            if (lo <= rMax[rMax.Count - 1])
                rMax[rMax.Count - 1] = hi;
            else
            {
                rMin.Add(lo);
                rMax.Add(hi);
            }
        }

        __2 = rMin.ToArray();
        __3 = rMax.ToArray();
        return false;
    }
}
