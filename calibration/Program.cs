using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Text;
using System.Threading.Tasks;
using MqUtil.Ms.Annot;
using MqUtil.Ms.Data;
using MqUtil.Ms.Enums;
using MqUtil.Ms.Search;
using MqUtil.Ms.Utils;
using MsLib.Data.ModPep;
using MsLib.Search;

/// <summary>
/// Standalone Multi-Round Differential Calibration Suite for MaxQuant-Rust-Turbo.
/// Compares official Stock MaxQuant v2.7.x (`MsLib.dll`) bit-for-bit against
/// MaxQuant-Rust-Turbo (`DOTNET_STARTUP_HOOKS` + `libmaxquant_rust_core`) across 75,000+
/// randomized, boundary, multi-threaded, and adversarial test vectors.
/// </summary>
unsafe class Program
{
    const ulong FNV_OFFSET = 14695981039346656037UL;
    const ulong FNV_PRIME  = 1099511628211UL;

    static ulong HashU64(ulong h, ulong v)
    {
        for (int b = 0; b < 8; b++)
        {
            h ^= (v >> (b * 8)) & 0xFFUL;
            h *= FNV_PRIME;
        }
        return h;
    }

    static ulong HashF64(ulong h, double d)
    {
        long bits = BitConverter.DoubleToInt64Bits(d == 0.0 ? 0.0 : d);
        return HashU64(h, (ulong)bits);
    }

    static ulong HashI64(ulong h, long v) => HashU64(h, (ulong)v);

    static double NextDouble(ref ulong state)
    {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        ulong x = state * 2685821657736338717UL;
        return (x >> 11) * (1.0 / (1UL << 53));
    }

    static int NextInt(ref ulong state, int maxExcl) =>
        (int)(NextDouble(ref state) * maxExcl);

    static void Main(string[] args)
    {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        string mode = args.Length > 0 ? args[0] : "RUN";
        const BindingFlags BF = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static;

        // -----------------------------------------------------------------
        // 1. ScoreFunc + Arbitrary cacheSize + Parallel.For Multi-Threaded Stress (12,000 vectors)
        // -----------------------------------------------------------------
        var sw1 = Stopwatch.StartNew();
        ulong hScoreFunc = FNV_OFFSET;
        var cas1 = new CachedAndromedaScore(16, 100.0, false, 0.0, 0.0, 120, false);
        var cas2 = new CachedAndromedaScore(12, 100.0, true, Math.Log(0.08), Math.Log(0.92), 80, false);
        var casPar = new CachedAndromedaScore(14, 100.0, false, 0.0, 0.0, 90, true);
        var rawScoreImpl = typeof(CachedAndromedaScore).Assembly
            .GetType("MsLib.Search.AndromedaScoreFunction")
            .GetMethod("ScoreFuncImpl", BF)
            .CreateDelegate<Func<int, int, int, double, bool, double, double, double>>();

        ulong rng = 0xCAFEBABE12345678UL;
        long maxUlp = 0;
        int nonzeroUlp = 0;
        for (int i = 0; i < 10000; i++)
        {
            bool fp = (i & 1) == 1;
            var cas = fp ? cas2 : cas1;
            int maxT = fp ? 12 : 16;
            int n = (i < 50) ? i * 11 : NextInt(ref rng, 520);
            int k = n == 0 ? 0 : NextInt(ref rng, n + 1);
            int topx = 1 + NextInt(ref rng, maxT);
            double v = cas.ScoreFunc(n, k, topx);
            double refV = rawScoreImpl(n, k, topx, 100.0, fp, fp ? Math.Log(0.08) : 0.0, fp ? Math.Log(0.92) : 0.0);
            long b1 = BitConverter.DoubleToInt64Bits(v == 0.0 ? 0.0 : v);
            long b2 = BitConverter.DoubleToInt64Bits(refV == 0.0 ? 0.0 : refV);
            long ulp = Math.Abs(b1 - b2);
            if (ulp > 0)
            {
                nonzeroUlp++;
                if (ulp > maxUlp) maxUlp = ulp;
            }
            hScoreFunc = HashF64(hScoreFunc, v);
        }

        // Multi-threaded concurrent evaluation across 8 parallel worker threads on shared `casPar`
        double[] parOut = new double[2048];
        Parallel.For(0, parOut.Length, new ParallelOptions { MaxDegreeOfParallelism = 8 }, idx =>
        {
            int n = (idx * 17) % 480;
            int k = n == 0 ? 0 : ((idx * 7) % (n + 1));
            int topx = 1 + (idx % 14);
            parOut[idx] = casPar.ScoreFunc(n, k, topx);
        });
        for (int i = 0; i < parOut.Length; i++)
            hScoreFunc = HashF64(hScoreFunc, parOut[i]);
        sw1.Stop();

        // -----------------------------------------------------------------
        // 2. ScoreQSearchEngineM (26,000 vectors including adversarial nlen < topIntens.Length + 1!)
        // -----------------------------------------------------------------
        var sw2 = Stopwatch.StartNew();
        ulong hScoreQ = FNV_OFFSET;
        Type tScoreArgs = typeof(AndromedaScore).GetMethod("ScoreQSearchEngineM", BF).GetParameters()[0].ParameterType;
        var fTol = tScoreArgs.GetField("tolerance", BF);
        var fPpm = tScoreArgs.GetField("isPpm", BF);
        var fTopx = tScoreArgs.GetField("topx", BF);

        rng = 0x9E3779B97F4A7C15UL;
        double[] specialPrecursors = { 799.9, 800.0, 933.3333333333334, 1000.0, 1200.0, 1466.6666666666667, 1600.0, 1850.5 };
        for (int iter = 0; iter < 26000; iter++)
        {
            object sa = RuntimeHelpers.GetUninitializedObject(tScoreArgs);
            bool isPpm = (iter % 2) == 0;
            double tol = isPpm ? (4.5 + NextDouble(ref rng) * 20.0) : (0.01 + NextDouble(ref rng) * 0.4);
            int topx = 4 + NextInt(ref rng, 11);
            fTol.SetValue(sa, tol);
            fPpm.SetValue(sa, isPpm);
            fTopx.SetValue(sa, topx);

            int nmasses = NextInt(ref rng, 65);
            int arrLen = nmasses + NextInt(ref rng, 6);
            double[] masses = new double[arrLen];
            short[] dep = (iter % 5 == 0) ? null : new short[arrLen];
            short[] ranks = (iter % 3 == 0) ? null : new short[arrLen];
            int nbins = 24;
            bool[] bins = new bool[nbins];
            for (int b = 0; b < nbins; b++) bins[b] = NextDouble(ref rng) > 0.15;
            int[] binInds = new int[arrLen];

            double curM = 120.0;
            for (int j = 0; j < nmasses; j++)
            {
                curM += 5.0 + NextDouble(ref rng) * 35.0;
                masses[j] = curM;
                if (dep != null)
                    dep[j] = (j > 0 && NextDouble(ref rng) < 0.25) ? (short)NextInt(ref rng, j) : (short)-1;
                if (ranks != null)
                    ranks[j] = (short)NextInt(ref rng, 60);
                binInds[j] = NextInt(ref rng, nbins + 2) - 1;
            }

            int nspec = (iter % 25 == 0) ? 0 : NextInt(ref rng, 90);
            double[] specM = new double[Math.Max(nspec, 1)];
            int[] specT = new int[Math.Max(nspec, 1)];
            double sCur = 115.0;
            for (int s = 0; s < nspec; s++)
            {
                if (nmasses > 0 && NextDouble(ref rng) < 0.35)
                {
                    double target = masses[NextInt(ref rng, nmasses)];
                    double candidate = target + (NextDouble(ref rng) - 0.5) * 0.02;
                    sCur = Math.Max(sCur + 0.0001, candidate);
                }
                else
                {
                    sCur += 3.0 + NextDouble(ref rng) * 28.0;
                }
                specM[s] = sCur;
                specT[s] = NextInt(ref rng, topx + 2);
            }
            if (iter % 17 == 0 && nspec >= 2 && nmasses >= 1)
                masses[0] = 0.5 * (specM[0] + specM[1]);

            int[] topIntens = (iter % 4 == 0) ? null : new int[] { 15, 30, 45 };
            int fullNlen = (topIntens != null ? topIntens.Length : 0) + 1;
            // Round 2 adversarial test: explicit nlen smaller than topIntens.Length + 1!
            int evalNlen = (iter >= 25000 && topIntens != null) ? (1 + (iter % fullNlen)) : fullNlen;
            int klen = fullNlen * topx;
            bool[] usedArr = new bool[Math.Max(nspec, 1)];
            float[] nArr = new float[fullNlen];
            float[] kArr = new float[Math.Max(klen, 1)];
            double precMass = (iter < specialPrecursors.Length * 100)
                ? specialPrecursors[iter % specialPrecursors.Length]
                : (600.0 + NextDouble(ref rng) * 2200.0);

            int nmatches;
            double score = CallScoreQ(sa, nmasses, masses, dep, ranks, nspec, specM, specT, usedArr, nArr, evalNlen, kArr, klen, precMass, bins, nbins, binInds, cas1, topIntens, out nmatches);
            hScoreQ = HashF64(hScoreQ, score);
            hScoreQ = HashI64(hScoreQ, nmatches);
        }
        sw2.Stop();

        // -----------------------------------------------------------------
        // 3. ScoreQSafeFast (10,000 PTM site localization vectors)
        // -----------------------------------------------------------------
        var sw3 = Stopwatch.StartNew();
        ulong hPos = FNV_OFFSET;
        rng = 0xD1B54A32D192ED03UL;
        var mSafeFast = typeof(AndromedaScorePositioning).GetMethod("ScoreQSafeFast", BF);
        Type tConcreteAnnot = typeof(PeakAnnotation).Assembly.GetTypes()
            .First(t => !t.IsAbstract && typeof(PeakAnnotation).IsAssignableFrom(t));
        for (int iter = 0; iter < 10000; iter++)
        {
            int nm = NextInt(ref rng, 48);
            double[] masses = new double[nm];
            PeakAnnotation[] annots = new PeakAnnotation[nm];
            short[] dep = new short[nm];
            Array.Fill(dep, (short)-1);
            bool useDep = (iter % 4 != 0);
            short[] ranks = (iter % 3 == 0) ? null : new short[nm];
            double cur = 110.0;
            for (int j = 0; j < nm; j++)
            {
                cur += 4.0 + NextDouble(ref rng) * 32.0;
                masses[j] = cur;
                annots[j] = (PeakAnnotation)RuntimeHelpers.GetUninitializedObject(tConcreteAnnot);
                if (useDep) dep[j] = (j > 0 && NextDouble(ref rng) < 0.25) ? (short)NextInt(ref rng, j) : (short)-1;
                if (ranks != null) ranks[j] = (short)NextInt(ref rng, 50);
            }
            int ns = (iter % 20 == 0) ? 0 : NextInt(ref rng, 70);
            double[] specM = new double[ns];
            float[] specI = new float[ns];
            int[] specT = new int[ns];
            double sc = 105.0;
            for (int s = 0; s < ns; s++)
            {
                if (nm > 0 && NextDouble(ref rng) < 0.4)
                    sc = Math.Max(sc + 0.0001, masses[NextInt(ref rng, nm)] + (NextDouble(ref rng) - 0.5) * 0.015);
                else
                    sc += 3.0 + NextDouble(ref rng) * 25.0;
                specM[s] = sc;
                specI[s] = (float)(100.0 + NextDouble(ref rng) * 10000.0);
                specT[s] = NextInt(ref rng, 10);
            }
            bool isPpm = (iter & 1) == 0;
            double tol = isPpm ? 20.0 : 0.05;
            int topx = 8;
            double prec = 750.0 + NextDouble(ref rng) * 1500.0;
            int[] topIntens = (iter % 3 == 0) ? null : new int[] { 12, 28 };
            bool posFlag = (iter % 2) == 1;
            object[] callArgs = { masses, annots, dep, ranks, specM, specI, specT, tol, isPpm, topx, null, prec, cas1, topIntens, posFlag };
            double sVal = (double)mSafeFast.Invoke(null, callArgs);
            PeakAnnotation[] outAnn = (PeakAnnotation[])callArgs[10];
            hPos = HashF64(hPos, sVal);
            hPos = HashI64(hPos, outAnn != null ? outAnn.Length : -1);
            if (outAnn != null)
            {
                for (int a = 0; a < outAnn.Length; a++)
                    hPos = HashI64(hPos, Array.IndexOf(annots, outAnn[a]));
            }
        }
        sw3.Stop();

        // -----------------------------------------------------------------
        // 4. SpectrumDeIsotoping.CollectFittingMasses (25,000 float32 sulfur-shift vectors)
        // -----------------------------------------------------------------
        var sw4 = Stopwatch.StartNew();
        ulong hDeiso = FNV_OFFSET;
        rng = 0xA5A5F0F013579BDFUL;
        var mFit = typeof(SpectrumDeIsotoping).GetMethod("CollectFittingMasses", BF);
        const double SULPHUR = 0.010913535600000301;
        for (int iter = 0; iter < 25000; iter++)
        {
            int len = 2 + NextInt(ref rng, 40);
            double[] ms = new double[len];
            double[] es = new double[len];
            double baseM = 250.0 + NextDouble(ref rng) * 1400.0;
            int charge = 1 + NextInt(ref rng, 6);
            double sShift = SULPHUR / charge;
            for (int j = 0; j < len; j++)
            {
                baseM += 0.3 + NextDouble(ref rng) * 2.5;
                ms[j] = baseM;
                es[j] = (iter % 3 == 0) ? (sShift * 0.25) : (NextDouble(ref rng) * 0.02);
            }
            int idx = NextInt(ref rng, len);
            double target = ms[NextInt(ref rng, len)];
            if (iter % 5 == 0)
            {
                int other = (idx + 1) % len;
                double f32Tol = (double)(float)sShift;
                es[idx] = 0.0001;
                es[other] = 0.0001;
                target = ms[other] + ((iter % 10 == 0) ? (f32Tol * 0.9999999) : ((f32Tol + sShift) * 0.5));
            }
            int[] res = (int[])mFit.Invoke(null, new object[] { idx, target, ms, es, charge });
            int first = (res != null && res.Length > 0) ? res[0] : -1;
            hDeiso = HashI64(hDeiso, first);
        }
        sw4.Stop();

        // -----------------------------------------------------------------
        // 5. ModifiedPeptideSet (Multi-shard + Duplicate boundary masses + Exact maxEntries saturation)
        // -----------------------------------------------------------------
        var sw5 = Stopwatch.StartNew();
        ulong hModPep = FNV_OFFSET;
        string tmpModDir = Path.Combine(Path.GetTempPath(), $"mq_cal_modpep_{Process.GetCurrentProcess().Id}_{mode}");
        Directory.CreateDirectory(tmpModDir);
        var mReset0 = typeof(ModifiedPeptideSet).GetMethod("Reset", BF, null, Type.EmptyTypes, null);
        var mGetInds = typeof(ModifiedPeptideSet).GetMethod("GetPeptideIndices", BF);
        var mMoveTo = typeof(ModifiedPeptideSet).GetMethod("MoveToMass", BF);
        var mHasNext = typeof(ModifiedPeptideSet).GetMethod("HasNext", BF);
        var mNext = typeof(ModifiedPeptideSet).GetMethod("Next", BF);
        try
        {
            rng = 0x1122334455667788UL;
            string[] shardFiles = new string[3];
            double curMass = 500.0;
            for (int sh = 0; sh < 3; sh++)
            {
                shardFiles[sh] = Path.Combine(tmpModDir, $"tmp_shard_{sh}.bin");
                using var bw = new BinaryWriter(File.Create(shardFiles[sh]));
                int nRec = 9000 + sh * 2500;
                for (int r = 0; r < nRec; r++)
                {
                    // Inject exact duplicate mass runs across shard/bin boundaries every 31 records!
                    if (r % 31 != 0)
                        curMass += NextDouble(ref rng) * 0.08;
                    long pepIdx = NextInt(ref rng, 4500);
                    int modHash = NextInt(ref rng, 100000);
                    bw.Write(pepIdx);
                    bw.Write(curMass);
                    bw.Write(modHash);
                }
            }
            var mps = new ModifiedPeptideSet(tmpModDir);
            mps.Finish(shardFiles);
            mps.Write();
            mps.Dispose();

            var mpsRead = new ModifiedPeptideSet(tmpModDir);
            mpsRead.Init();
            mReset0.Invoke(mpsRead, null);
            for (int q = 0; q < 250; q++)
            {
                double lo1 = 515.0 + q * 6.5;
                double[] mins = { lo1, lo1 + 25.0, lo1 + 60.0 };
                double[] maxs = { lo1 + 12.0, lo1 + 38.0, lo1 + 75.0 };
                double qMass = (q % 7 == 0) ? lo1 : (lo1 + (q % 3) * 25.0 + 1.5);
                int maxEntries = 1 + (q % 7) * 85; // includes tight maxEntries=1 saturation!
                long[] pInds = (long[])mGetInds.Invoke(mpsRead, new object[] { maxEntries, mins, (IList<double>)maxs, qMass });
                hModPep = HashI64(hModPep, pInds.Length);
                for (int k = 0; k < pInds.Length; k++)
                    hModPep = HashI64(hModPep, pInds[k]);
            }
            mpsRead.Dispose();

            string tmpSingle = Path.Combine(tmpModDir, "single");
            Directory.CreateDirectory(tmpSingle);
            string sf0 = Path.Combine(tmpSingle, "s0.bin");
            curMass = 600.0;
            using (var bw = new BinaryWriter(File.Create(sf0)))
            {
                for (int r = 0; r < 20000; r++)
                {
                    if (r % 19 != 0)
                        curMass += NextDouble(ref rng) * 0.05;
                    bw.Write((long)(r % 3000));
                    bw.Write(curMass);
                    bw.Write(r);
                }
            }
            var mps1 = new ModifiedPeptideSet(tmpSingle);
            mps1.Finish(new[] { sf0 });
            mps1.Write();
            mps1.Dispose();

            var mps1Read = new ModifiedPeptideSet(tmpSingle);
            mps1Read.Init();
            mReset0.Invoke(mps1Read, null);
            Type tRec = mNext.ReturnType;
            var fPepIdx = tRec.GetField("peptideIndex", BF);
            var fMass = tRec.GetField("mass", BF);
            for (int step = 0; step < 60; step++)
            {
                double targetM = 605.0 + step * 14.0;
                mMoveTo.Invoke(mps1Read, new object[] { targetM });
                for (int rd = 0; rd < 8 && (bool)mHasNext.Invoke(mps1Read, null); rd++)
                {
                    object rec = mNext.Invoke(mps1Read, null);
                    hModPep = HashI64(hModPep, (long)fPepIdx.GetValue(rec));
                    hModPep = HashF64(hModPep, (double)fMass.GetValue(rec));
                }
            }
            mps1Read.Dispose();
        }
        finally
        {
            try { Directory.Delete(tmpModDir, true); } catch { }
        }
        sw5.Stop();

        // -----------------------------------------------------------------
        // 6. AndromedaAnalysis.GetMassRanges (UTF-8 BOM + charge=2/2+/3+/0 + duplicate min1 ties + empty blocks)
        // -----------------------------------------------------------------
        var sw6 = Stopwatch.StartNew();
        ulong hApl = FNV_OFFSET;
        string tmpApl = Path.Combine(Path.GetTempPath(), $"mq_cal_apl_{Process.GetCurrentProcess().Id}_{mode}.apl");
        try
        {
            rng = 0x778899AABBCCDDEEUL;
            using (var sw = new StreamWriter(tmpApl, false, new UTF8Encoding(encoderShouldEmitUTF8Identifier: true)))
            {
                double prevMz = 500.0;
                for (int e = 0; e < 2500; e++)
                {
                    // Every 23rd entry repeats exact prevMz to exercise identical min1[a] == min1[b] tie sorting!
                    double mz = (e % 23 == 0) ? prevMz : (350.0 + NextDouble(ref rng) * 1100.0);
                    prevMz = mz;
                    int ch = 2 + NextInt(ref rng, 4);
                    string chFmt = (e % 4 == 0) ? $"{ch}" : $"{ch}+";
                    sw.WriteLine("peaklist start");
                    sw.WriteLine($"mz={mz.ToString("R", CultureInfo.InvariantCulture)}");
                    sw.WriteLine("fragmentation=HCD");
                    sw.WriteLine($"charge={chFmt}");
                    sw.WriteLine($"header=RawFile: Test Index: {e} Precursor: {mz:F4}");
                    int nPeaks = (e % 41 == 0) ? 0 : (40 + NextInt(ref rng, 80));
                    double pm = 100.0;
                    for (int p = 0; p < nPeaks; p++)
                    {
                        pm += 2.5 + NextDouble(ref rng) * 15.0;
                        sw.WriteLine($"{pm:F5}\t{(100.0 + NextDouble(ref rng) * 50000.0):F2}");
                    }
                    sw.WriteLine("peaklist end");
                    sw.WriteLine();
                }
            }
            var mGetRanges = typeof(AndromedaAnalysis).GetMethod("GetMassRanges", BF);
            Type tAp = mGetRanges.GetParameters()[0].ParameterType;
            object sp = RuntimeHelpers.GetUninitializedObject(tAp);
            foreach (var f in tAp.GetFields(BF))
            {
                if (f.FieldType == typeof(double) && f.Name.ToLower().Contains("tol"))
                    f.SetValue(sp, 20.0);
                else if (f.FieldType == typeof(bool) && f.Name.ToLower().Contains("ppm"))
                    f.SetValue(sp, true);
            }
            for (int rep = 0; rep < 20; rep++)
            {
                object[] rArgs = { sp, tmpApl, null, null };
                mGetRanges.Invoke(null, rArgs);
                double[] rMin = (double[])rArgs[2];
                double[] rMax = (double[])rArgs[3];
                if (rep == 0)
                {
                    hApl = HashI64(hApl, rMin.Length);
                    for (int i = 0; i < rMin.Length; i++)
                    {
                        hApl = HashF64(hApl, rMin[i]);
                        hApl = HashF64(hApl, rMax[i]);
                    }
                }
            }
        }
        finally
        {
            try { File.Delete(tmpApl); } catch { }
        }
        sw6.Stop();

        Console.WriteLine($"MODE={mode}");
        Console.WriteLine($"HASH_ScoreFunc=0x{hScoreFunc:X16} TIME_MS={sw1.Elapsed.TotalMilliseconds:F2} MAX_ULP={maxUlp} NONZERO_ULP={nonzeroUlp}");
        Console.WriteLine($"HASH_ScoreQ=0x{hScoreQ:X16} TIME_MS={sw2.Elapsed.TotalMilliseconds:F2}");
        Console.WriteLine($"HASH_PosFast=0x{hPos:X16} TIME_MS={sw3.Elapsed.TotalMilliseconds:F2}");
        Console.WriteLine($"HASH_Deisotope=0x{hDeiso:X16} TIME_MS={sw4.Elapsed.TotalMilliseconds:F2}");
        Console.WriteLine($"HASH_ModPep=0x{hModPep:X16} TIME_MS={sw5.Elapsed.TotalMilliseconds:F2}");
        Console.WriteLine($"HASH_AplScan=0x{hApl:X16} TIME_MS={sw6.Elapsed.TotalMilliseconds:F2}");
    }

    static MethodInfo _mScoreQ = typeof(AndromedaScore).GetMethod("ScoreQSearchEngineM", BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Static);
    delegate double ScoreQDel(
        ScoreArgs args, int nmasses, double[] masses, short[] dependent, short[] ranks,
        int nspec, double* specMasses, int* specTopx, bool* used, float* n, int nlen, float* k, int klen,
        double mass, bool[] bins, int nbins, int[] binInds, ICachedAndromedaScore cas, int[] topIntens, out int nmatches);
    static ScoreQDel _dScoreQ = _mScoreQ.CreateDelegate<ScoreQDel>();

    static double CallScoreQ(
        object sa, int nmasses, double[] masses, short[] dep, short[] ranks,
        int nspec, double[] specM, int[] specT, bool[] usedArr, float[] nArr, int nlen, float[] kArr, int klen,
        double mass, bool[] bins, int nbins, int[] binInds, ICachedAndromedaScore cas, int[] topIntens, out int nmatches)
    {
        fixed (double* pSM = specM)
        fixed (int* pST = specT)
        fixed (bool* pUsed = usedArr)
        fixed (float* pN = nArr)
        fixed (float* pK = kArr)
        {
            return _dScoreQ((ScoreArgs)sa, nmasses, masses, dep, ranks, nspec, pSM, pST, pUsed, pN, nlen, pK, klen, mass, bins, nbins, binInds, cas, topIntens, out nmatches);
        }
    }
}
