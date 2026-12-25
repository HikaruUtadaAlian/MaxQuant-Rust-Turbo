using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Runtime.Loader;
using System.Security.Cryptography;
using System.Text;
using System.Threading;
using HarmonyLib;

/// <summary>
/// MaxQuant v2.7.x Zero-Algorithm-Change Concurrency & Throughput Hook.
/// Loaded via DOTNET_STARTUP_HOOKS=/path/to/MaxQuantTurboHook.dll without modifying any
/// original MaxQuant DLLs or altering a single Andromeda scoring/FDR/localization equation.
///
/// Optimizations applied (all independently toggleable via MQ_TURBO_* env vars):
///   1. Eliminates double Thread.Sleep(delay) per .apl chunk in AndromedaAnalysis.SearchFile / SecpepSearchFile.
///   2. Reuses ProteinSet / PeptideSet / ModifiedPeptideSet across .apl chunks sharing identical
///      AndromedaParams within a worker (calling ModifiedPeptideSet.Reset(0) & PeptideSet.Reset()
///      before every .apl search to preserve exact ascending-mass cursor invariants).
///   3. Replaces static round-robin (i = jobIndex; i += jobCount) with cross-process atomic
///      work-stealing (FileMode.CreateNew claim files) to eliminate straggler idle cores.
///   4. Lock-free read-only fast path in PeptideListController.Get{Protein,Peptide,ModPep}Set
///      eliminating global LockFile contention across 32-256 parallel processes & enabling safe
///      multi-dataset concurrent sharing of a pre-built fixedSearchFolder.
///   5. Fixes WorkDispatcher.ProcessSingleRunExternalProcess stdout/stderr pipe deadlock
///      (calls BeginOutputReadLine/BeginErrorReadLine before WaitForExit), trims 1000ms stage
///      polling sleep to 50ms, and propagates .NET 8 ServerGC + Dynamic PGO to child tasks.
///   6. Optional native multi-node Slurm fan-out (MQ_TURBO_SLURM=1) dispatching multi-task
///      MaxQuantTask.dll stages across multiple Slurm compute nodes via srun.
/// </summary>
internal class StartupHook
{
    private static int _initialized;
    private static int _patchedMqUtil;
    private static int _patchedMsLib;
    private static object _harmonyObj;
    private static bool _verbose;
    private static bool _enableWorkSteal;
    private static bool _enableLockFreeRead;
    private static bool _enableSlurm;
    private static int _pollMs;
    private static string _slurmPart;
    private static string _slurmCpus;
    private static string _slurmTime;
    private static int _slurmMinTasks;
    private static string _realDotnet;

    public static void Initialize()
    {
        if (Interlocked.Exchange(ref _initialized, 1) != 0)
            return;

        if (EnvStr("MQ_TURBO", "1") == "0")
            return;

        // Fast bypass for 1-ms leaf file-concatenation micro-tasks (spawned 1,000x per index on TMT runs)
        // that never invoke WorkDispatcher, Andromeda, ModifiedPeptideSet, or SpectrumDeIsotoping.
        if (EnvStr("MQ_TURBO_SKIP_LEAF_HOOK", "1") != "0" &&
            Environment.CommandLine.Contains("Joining_temporary_mass_lists", StringComparison.Ordinal))
            return;

        _verbose = EnvStr("MQ_TURBO_LOG", "1") != "0";
        _enableWorkSteal = EnvStr("MQ_TURBO_WORKSTEAL", "1") != "0";
        _enableLockFreeRead = EnvStr("MQ_TURBO_LOCKFREE_READ", "1") != "0";
        _enableSlurm = EnvStr("MQ_TURBO_SLURM", "0") == "1";
        _pollMs = Math.Clamp(EnvInt("MQ_TURBO_POLL_MS", 50), 10, 1000);
        _slurmPart = EnvStr("MQ_TURBO_SLURM_PART", "cdhcnormal");
        _slurmCpus = EnvStr("MQ_TURBO_SLURM_CPUS", "1");
        _slurmTime = EnvStr("MQ_TURBO_SLURM_TIME", "06:00:00");
        _slurmMinTasks = Math.Max(2, EnvInt("MQ_TURBO_SLURM_MIN_TASKS", 2));
        _realDotnet = EnvStr("MQ_TURBO_DOTNET", Environment.ProcessPath ?? "dotnet");

        // Register resolver BEFORE JIT touches any Harmony types!
        string hookDir = Path.GetDirectoryName(typeof(StartupHook).Assembly.Location) ?? "";
        AssemblyLoadContext.Default.Resolving += (ctx, name) =>
        {
            string cand = Path.Combine(hookDir, name.Name + ".dll");
            return File.Exists(cand) ? ctx.LoadFromAssemblyPath(cand) : null;
        };
        string harmPath = Path.Combine(hookDir, "0Harmony.dll");
        if (File.Exists(harmPath))
            AssemblyLoadContext.Default.LoadFromAssemblyPath(harmPath);

        RustNative.TryInitialize(hookDir, _verbose);

        try
        {
            InitHarmony();
        }
        catch (Exception ex)
        {
            Console.Error.WriteLine($"[MQ-Turbo] WARN hook init error (falling back to stock): {ex.Message}");
        }
    }

    [MethodImpl(MethodImplOptions.NoInlining)]
    private static void InitHarmony()
    {
        _harmonyObj = new Harmony("kptm.maxquant.turbo.v1");
        AppDomain.CurrentDomain.AssemblyLoad += (_, args) => TryPatchAssembly(args.LoadedAssembly);
        foreach (var asm in AppDomain.CurrentDomain.GetAssemblies())
            TryPatchAssembly(asm);

        if (_verbose)
            Console.Error.WriteLine($"[MQ-Turbo] Hook active (pid={Environment.ProcessId}, worksteal={_enableWorkSteal}, lockfree={_enableLockFreeRead}, poll={_pollMs}ms, slurm={_enableSlurm})");
    }

    private static Harmony _harmony => (Harmony)_harmonyObj;

    private static string EnvStr(string key, string def)
    {
        string v = Environment.GetEnvironmentVariable(key);
        return string.IsNullOrEmpty(v) ? def : v.Trim();
    }

    private static int EnvInt(string key, int def)
    {
        return int.TryParse(Environment.GetEnvironmentVariable(key), out int v) ? v : def;
    }

    private static void TryPatchAssembly(Assembly asm)
    {
        string n = asm.GetName().Name;
        if (n == "MqUtil" && Interlocked.Exchange(ref _patchedMqUtil, 1) == 0)
            PatchMqUtil(asm);
        else if (n == "MsLib" && Interlocked.Exchange(ref _patchedMsLib, 1) == 0)
            PatchMsLib(asm);
    }

    // -------------------------------------------------------------------------
    // Patch Group A: MqUtil.Util.WorkDispatcher (Process dispatch, ServerGC, Slurm, Pipe Deadlock)
    // -------------------------------------------------------------------------
    private static void PatchMqUtil(Assembly mqUtil)
    {
        try
        {
            Type wd = mqUtil.GetType("MqUtil.Util.WorkDispatcher");
            if (wd == null) return;

            var mStart = AccessTools.Method(wd, "Start", new[] { typeof(CancellationToken) });
            if (mStart != null)
            {
                _harmony.Patch(mStart, prefix: new HarmonyMethod(typeof(WorkDispatcherPatches), nameof(WorkDispatcherPatches.StartPrefix)));
            }

            var mGetProc = AccessTools.Method(wd, "GetProcess", new[] { typeof(IList<string>) });
            if (mGetProc != null)
            {
                _harmony.Patch(mGetProc, postfix: new HarmonyMethod(typeof(WorkDispatcherPatches), nameof(WorkDispatcherPatches.GetProcessPostfix)));
            }

            var mExec = AccessTools.Method(wd, "ProcessSingleRunExternalProcess", new[] { typeof(int), typeof(int) });
            if (mExec != null)
            {
                _harmony.Patch(mExec, prefix: new HarmonyMethod(typeof(WorkDispatcherPatches), nameof(WorkDispatcherPatches.ExecExternalPrefix)));
            }

            if (_verbose)
                Console.Error.WriteLine("[MQ-Turbo] Patched MqUtil.Util.WorkDispatcher (Start/GetProcess/ProcessSingleRunExternalProcess)");
        }
        catch (Exception ex)
        {
            Console.Error.WriteLine($"[MQ-Turbo] WARN PatchMqUtil failed: {ex.Message}");
        }
    }

    // -------------------------------------------------------------------------
    // Patch Group B: MsLib.Search.AndromedaAnalysis & MsLib.Data.Peptide.PeptideListController
    // -------------------------------------------------------------------------
    private static void PatchMsLib(Assembly msLib)
    {
        try
        {
            // Install native Rust FFI kernels first (if libmaxquant_rust_core.so/.dylib is loaded),
            // plus TurboV3 inner-loop & index patches (MQ3_SCORE, MQ3_FINISH, MQ3_CURSOR, MQ3_SCRATCH, ScoreGuard)
            RustNative.InstallPatches(_harmony, msLib, _verbose);
            TurboV3.Install(_harmony, msLib, _verbose);

            int nS9 = 0, nS8 = 0, nSp = 0, nPlc = 0;
            if (_enableWorkSteal)
            {
                Type aa = msLib.GetType("MsLib.Search.AndromedaAnalysis");
                if (aa != null)
                {
                    AndromedaPatches.Bind(msLib, aa);
                    var mSearch9 = aa.GetMethods(BindingFlags.Public | BindingFlags.Static)
                        .FirstOrDefault(m => m.Name == "SearchFile" && m.GetParameters().Length == 9 &&
                                             m.GetParameters()[2].ParameterType == typeof(int));
                    if (mSearch9 != null)
                    {
                        _harmony.Patch(mSearch9, prefix: new HarmonyMethod(typeof(AndromedaPatches), nameof(AndromedaPatches.SearchFile9Prefix)));
                        nS9 = 1;
                    }

                    var mSearch8Direct = aa.GetMethods(BindingFlags.Public | BindingFlags.Static)
                        .FirstOrDefault(m => m.Name == "SearchFile" && m.GetParameters().Length == 8 &&
                                             m.GetParameters()[3].ParameterType == typeof(int));
                    if (mSearch8Direct != null)
                    {
                        _harmony.Patch(mSearch8Direct, prefix: new HarmonyMethod(typeof(AndromedaPatches), nameof(AndromedaPatches.ZeroDelayPrefix)));
                        nS8 = 1;
                    }

                    var mSecpep = aa.GetMethods(BindingFlags.Public | BindingFlags.Static)
                        .FirstOrDefault(m => m.Name == "SecpepSearchFile" && m.GetParameters().Length == 8);
                    if (mSecpep != null)
                    {
                        _harmony.Patch(mSecpep, prefix: new HarmonyMethod(typeof(AndromedaPatches), nameof(AndromedaPatches.SecpepSearchFilePrefix)));
                        nSp = 1;
                    }
                }
            }

            if (_enableLockFreeRead)
            {
                Type plc = msLib.GetType("MsLib.Data.Peptide.PeptideListController");
                if (plc != null)
                {
                    PeptideCachePatches.Bind(msLib, plc);
                    var mProt = plc.GetMethods(BindingFlags.Public | BindingFlags.Instance)
                        .FirstOrDefault(m => m.Name == "GetProteinSet" && m.GetParameters().Length == 5);
                    if (mProt != null)
                    {
                        _harmony.Patch(mProt, prefix: new HarmonyMethod(typeof(PeptideCachePatches), nameof(PeptideCachePatches.GetProteinSetPrefix)));
                        nPlc++;
                    }

                    var mPep = plc.GetMethods(BindingFlags.Public | BindingFlags.Instance)
                        .FirstOrDefault(m => m.Name == "GetPeptideSet" && m.GetParameters().Length == 19);
                    if (mPep != null)
                    {
                        _harmony.Patch(mPep, prefix: new HarmonyMethod(typeof(PeptideCachePatches), nameof(PeptideCachePatches.GetPeptideSetPrefix)));
                        nPlc++;
                    }

                    var mMod = plc.GetMethods(BindingFlags.Public | BindingFlags.Instance)
                        .FirstOrDefault(m => m.Name == "GetModPeptideSet" && m.GetParameters().Length == 27);
                    if (mMod != null)
                    {
                        _harmony.Patch(mMod, prefix: new HarmonyMethod(typeof(PeptideCachePatches), nameof(PeptideCachePatches.GetModPeptideSetPrefix)));
                        nPlc++;
                    }
                }
            }

            if (_verbose)
                Console.Error.WriteLine($"[MQ-Turbo] Patched MsLib (s9={nS9}, s8={nS8}, sp={nSp}, plc={nPlc})");
        }
        catch (Exception ex)
        {
            Console.Error.WriteLine($"[MQ-Turbo] WARN PatchMsLib failed: {ex}");
        }
    }

    // -------------------------------------------------------------------------
    // WorkDispatcher Patch Implementations
    // -------------------------------------------------------------------------
    internal static class WorkDispatcherPatches
    {
        private static readonly FieldInfo FToken = AccessTools.Field("MqUtil.Util.WorkDispatcher:token");
        private static readonly FieldInfo FWorkThreads = AccessTools.Field("MqUtil.Util.WorkDispatcher:workThreads");
        private static readonly FieldInfo FExtProcs = AccessTools.Field("MqUtil.Util.WorkDispatcher:externalProcesses");
        private static readonly FieldInfo FToBe = AccessTools.Field("MqUtil.Util.WorkDispatcher:toBeProcessed");
        private static readonly PropertyInfo PNTasksCached = AccessTools.Property("MqUtil.Util.WorkDispatcher:NTasksCached");
        private static readonly PropertyInfo PNThreads = AccessTools.Property("MqUtil.Util.WorkDispatcher:Nthreads");
        private static readonly PropertyInfo PPermute = AccessTools.Property("MqUtil.Util.WorkDispatcher:Permute");
        private static readonly MethodInfo MWork = AccessTools.Method("MqUtil.Util.WorkDispatcher:Work", new[] { typeof(object) });
        private static readonly MethodInfo MGetCmdArgs = AccessTools.Method("MqUtil.Util.WorkDispatcher:GetCommandLineArgs", new[] { typeof(int) });
        private static readonly MethodInfo MGetProcess = AccessTools.Method("MqUtil.Util.WorkDispatcher:GetProcess", new[] { typeof(IList<string>) });

        public static bool StartPrefix(object __instance, CancellationToken token)
        {
            if (FToken == null || FWorkThreads == null || FExtProcs == null || FToBe == null || PNTasksCached == null || MWork == null)
                return true;

            int nTasks = (int)PNTasksCached.GetValue(__instance);
            int nThreads = Math.Min((int)PNThreads.GetValue(__instance), Math.Max(1, nTasks));
            bool permute = PPermute != null && (bool)PPermute.GetValue(__instance);

            FToken.SetValue(__instance, token);
            var stack = new Stack<int>(nTasks);
            if (permute && nTasks > 1)
            {
                var rng = new Random(7);
                int[] arr = Enumerable.Range(0, nTasks).ToArray();
                for (int i = nTasks - 1; i > 0; i--)
                {
                    int j = rng.Next(i + 1);
                    (arr[i], arr[j]) = (arr[j], arr[i]);
                }
                for (int i = nTasks - 1; i >= 0; i--) stack.Push(arr[i]);
            }
            else
            {
                for (int i = nTasks - 1; i >= 0; i--) stack.Push(i);
            }
            FToBe.SetValue(__instance, stack);

            var threads = new Thread[nThreads];
            var procs = new Process[nThreads];
            FWorkThreads.SetValue(__instance, threads);
            FExtProcs.SetValue(__instance, procs);

            for (int i = 0; i < nThreads; i++)
            {
                int idx = i;
                threads[i] = new Thread(obj => MWork.Invoke(__instance, new[] { obj }))
                {
                    Name = $"MQTurbo-Worker-{i}-{__instance.GetType().Name}"
                };
                threads[i].Start(idx);
            }

            // Join cleanly instead of Thread.Sleep(1000) busy poll!
            for (int i = 0; i < nThreads; i++)
            {
                while (threads[i].IsAlive)
                    threads[i].Join(_pollMs);
            }

            string sleepEnv = Environment.GetEnvironmentVariable("MQ_WORK_SLEEP");
            if (!string.IsNullOrEmpty(sleepEnv) && int.TryParse(sleepEnv, out int ms) && ms > 0)
                Thread.Sleep(ms);

            return false;
        }

        public static void GetProcessPostfix(object __instance, Process __result)
        {
            if (__result == null) return;
            var psi = __result.StartInfo;

            // Multi-process safety: MaxQuant spawns N separate MaxQuantTask processes.
            // Unbounded DOTNET_gcServer=1 on high-core hosts (32-112 cores) spawns N_cores GC heaps
            // per worker process, causing massive thread explosion & NUMA stalls.
            // Default to Workstation GC (0); if Server GC is explicitly requested, cap heap count.
            string gcServer = Environment.GetEnvironmentVariable("DOTNET_gcServer") ?? "0";
            psi.EnvironmentVariables["DOTNET_gcServer"] = gcServer;
            if (gcServer == "1")
            {
                string heaps = Environment.GetEnvironmentVariable("DOTNET_GCHeapCount") ?? "2";
                psi.EnvironmentVariables["DOTNET_GCHeapCount"] = heaps;
            }
            psi.EnvironmentVariables["DOTNET_TieredPGO"] = Environment.GetEnvironmentVariable("DOTNET_TieredPGO") ?? "1";
            psi.EnvironmentVariables["DOTNET_TC_QuickJitForLoops"] = Environment.GetEnvironmentVariable("DOTNET_TC_QuickJitForLoops") ?? "1";
            psi.EnvironmentVariables["DOTNET_ThreadPool_UnfairSemaphoreSpinLimit"] = Environment.GetEnvironmentVariable("DOTNET_ThreadPool_UnfairSemaphoreSpinLimit") ?? "0";
            string hook = Environment.GetEnvironmentVariable("DOTNET_STARTUP_HOOKS");
            if (!string.IsNullOrEmpty(hook))
                psi.EnvironmentVariables["DOTNET_STARTUP_HOOKS"] = hook;

            // Prefer exact dotnet binary instead of relying solely on PATH
            if (psi.FileName == "dotnet" && !string.IsNullOrEmpty(_realDotnet) && File.Exists(_realDotnet))
                psi.FileName = _realDotnet;

            // Optional multi-node Slurm dispatch for multi-task parallel stages!
            if (_enableSlurm && PNTasksCached != null)
            {
                int nTasks = (int)PNTasksCached.GetValue(__instance);
                if (nTasks >= _slurmMinTasks)
                {
                    string origFile = psi.FileName;
                    string origArgs = psi.Arguments;
                    string jname = "mqt_" + __instance.GetType().Name;
                    psi.FileName = "srun";
                    psi.Arguments = $"--partition={_slurmPart} --nodes=1 --ntasks=1 --cpus-per-task={_slurmCpus} --time={_slurmTime} --job-name={jname} --export=ALL \"{origFile}\" {origArgs}";
                }
            }
        }

        public static bool ExecExternalPrefix(object __instance, int taskIndex, int threadIndex)
        {
            if (MGetCmdArgs == null || MGetProcess == null || FExtProcs == null)
                return true;

            var cmdArgs = (IList<string>)MGetCmdArgs.Invoke(__instance, new object[] { taskIndex });
            var proc = (Process)MGetProcess.Invoke(__instance, new object[] { cmdArgs });
            var procs = (Process[])FExtProcs.GetValue(__instance);
            CancellationToken tok = FToken != null ? (CancellationToken)FToken.GetValue(__instance) : CancellationToken.None;
            procs[threadIndex] = proc;

            try
            {
                proc.Start();
                using var reg = tok.Register(() =>
                {
                    try { if (!proc.HasExited) proc.Kill(entireProcessTree: true); }
                    catch { }
                });
                // Drain stdout & stderr asynchronously BEFORE WaitForExit() to prevent 64KB pipe deadlock!
                proc.BeginOutputReadLine();
                proc.BeginErrorReadLine();
                proc.WaitForExit();
                int rc = proc.ExitCode;
                proc.Close();
                if (rc != 0 && _verbose)
                    Console.Error.WriteLine($"[MQ-Turbo] WARN task {__instance.GetType().Name}[{taskIndex}] exited rc={rc}");
            }
            finally
            {
                procs[threadIndex] = null;
            }
            return false;
        }
    }

    // -------------------------------------------------------------------------
    // AndromedaAnalysis Patch Implementations (Zero sleep + Index reuse + Atomic work-stealing)
    // -------------------------------------------------------------------------
    internal static class AndromedaPatches
    {
        private static MethodInfo MCheckFixed;
        private static MethodInfo MEnsureFolder;
        private static MethodInfo MGetAparApl;
        private static MethodInfo MReadSecpep;
        private static MethodInfo MSearchApl;
        private static Type TAndromedaParams;
        private static Type TPlc;
        private static Type TCrossType;
        private static MethodInfo MModPepReset;
        private static MethodInfo MPepReset;

        public static void Bind(Assembly msLib, Type aa)
        {
            const BindingFlags pubStat = BindingFlags.Public | BindingFlags.Static;
            const BindingFlags anyInst = BindingFlags.Instance | BindingFlags.Public | BindingFlags.NonPublic;
            MCheckFixed = aa.GetMethod("CheckFixedModifications", pubStat);
            MEnsureFolder = aa.GetMethod("EnsureFolder", pubStat);
            MGetAparApl = aa.GetMethod("GetAparAplFiles", pubStat);
            MReadSecpep = aa.GetMethod("ReadSecpepAplFiles", pubStat);
            MSearchApl = aa.GetMethod("SearchAplFile", pubStat);
            TPlc = msLib.GetType("MsLib.Data.Peptide.PeptideListController");
            if (MSearchApl != null)
            {
                var ps = MSearchApl.GetParameters();
                // (string name, PeptideSet, ModifiedPeptideSet, string, AndromedaParams, ProteinSet, bool, int, CrossLinkingType)
                if (ps.Length >= 9)
                {
                    MPepReset = ps[1].ParameterType.GetMethod("Reset", anyInst, null, Type.EmptyTypes, null);
                    MModPepReset = ps[2].ParameterType.GetMethod("Reset", anyInst, null, Type.EmptyTypes, null);
                    TAndromedaParams = ps[4].ParameterType;
                    TCrossType = ps[8].ParameterType;
                }
            }
        }

        public static void ZeroDelayPrefix(ref int delay)
        {
            delay = 0;
        }

        public static bool SearchFile9Prefix(object[] __args)
        {
            if (MEnsureFolder == null || MGetAparApl == null || MSearchApl == null || TAndromedaParams == null || TPlc == null || TCrossType == null)
            {
                if (_verbose)
                    Console.Error.WriteLine($"[MQ-Turbo] WARN SearchFile9Prefix missing handle: ef={MEnsureFolder!=null} ga={MGetAparApl!=null} sa={MSearchApl!=null} ap={TAndromedaParams!=null} plc={TPlc!=null} ct={TCrossType!=null}");
                return true;
            }

            string searchFolder = (string)__args[0];
            string combinedFolder = (string)__args[1];
            int jobIndex = (int)__args[2];
            int jobCount = (int)__args[3];
            bool firstSearch = (bool)__args[5];
            object calculationType = __args[6];
            bool profilePerformance = (bool)__args[7];
            object responder = __args[8];

            MEnsureFolder.Invoke(null, new object[] { searchFolder });
            string aplDir = Path.Combine(combinedFolder, "andromeda");
            string aplIndexFile = Path.Combine(aplDir, "aplfiles");
            object[] ioArgs = new object[] { aplIndexFile, null, null };
            MGetAparApl.Invoke(null, ioArgs);
            string[] par = (string[])ioArgs[1];
            string[] apl = (string[])ioArgs[2];
            if (par == null || par.Length == 0)
                return false;

            string claimTag = firstSearch ? "first" : "main";
            RunWorkStealingSearch(searchFolder, aplDir, claimTag, par, apl, jobIndex, jobCount, firstSearch, calculationType, profilePerformance, responder);
            return false;
        }

        public static bool SecpepSearchFilePrefix(object[] __args)
        {
            if (MReadSecpep == null || MSearchApl == null || TAndromedaParams == null || TPlc == null || TCrossType == null)
            {
                if (_verbose)
                    Console.Error.WriteLine($"[MQ-Turbo] WARN SecpepSearchFilePrefix missing handle: rs={MReadSecpep!=null} sa={MSearchApl!=null} ap={TAndromedaParams!=null} plc={TPlc!=null} ct={TCrossType!=null}");
                return true;
            }

            string searchFolder = (string)__args[0];
            string combinedFolder = (string)__args[1];
            int jobIndex = (int)__args[2];
            int jobCount = (int)__args[3];
            object calculationType = __args[5];
            bool profilePerformance = (bool)__args[6];
            object responder = __args[7];

            object[] ioArgs = new object[] { combinedFolder, null, null, false };
            MReadSecpep.Invoke(null, ioArgs);
            var aplList = (List<string>)ioArgs[1];
            var parList = (List<string>)ioArgs[2];
            if (parList == null || parList.Count == 0)
                return false;

            string aplDir = Path.Combine(combinedFolder, "andromeda");
            RunWorkStealingSearch(searchFolder, aplDir, "secpep", parList.ToArray(), aplList.ToArray(), jobIndex, jobCount, false, calculationType, profilePerformance, responder);
            return false;
        }

        private static bool TryClaimIndex(string claimDir, string tag, int idx)
        {
            string f = Path.Combine(claimDir, $".mqturbo_claim_{tag}_{idx}");
            try
            {
                using var fs = new FileStream(f, FileMode.CreateNew, FileAccess.Write, FileShare.None);
                return true;
            }
            catch (IOException)
            {
                return false;
            }
        }

        private static string HashFileContent(string path)
        {
            try
            {
                byte[] bytes = File.ReadAllBytes(path);
                return Convert.ToHexString(SHA256.HashData(bytes));
            }
            catch
            {
                return path;
            }
        }

        private static void RunWorkStealingSearch(
            string searchFolder, string claimBaseDir, string claimTag,
            string[] par, string[] apl, int jobIndex, int jobCount,
            bool firstSearch, object calculationType, bool profilePerformance, object responder)
        {
            // Scope claim directory to parent MaxQuantCmd PID (PPID) so repeated runs never collide!
            string runTag = EnvStr("PPID", "0");
            string claimDir = Path.Combine(claimBaseDir, $".mqturbo_claims_{runTag}");
            Directory.CreateDirectory(claimDir);

            object plc = Activator.CreateInstance(TPlc, new object[] { searchFolder });
            MethodInfo mGetData = TPlc.GetMethod("GetData");
            object crossNone = Enum.ToObject(TCrossType, 0);

            // Cache ProteinSet / PeptideSet / ModifiedPeptideSet per identical AndromedaParams hash!
            string cachedKey = null;
            object cProt = null, cPep = null, cModPep = null;
            string cModPepPath = null;
            int processed = 0;
            int reused = 0;

            try
            {
                int n = par.Length;
                // Start scanning from jobIndex so workers naturally spread out before stealing!
                for (int step = 0; step < n; step++)
                {
                    int i = (jobIndex + step) % n;
                    if (!TryClaimIndex(claimDir, claimTag, i))
                        continue;

                    object sp = Activator.CreateInstance(TAndromedaParams, new object[] { par[i] });
                    if (MCheckFixed != null)
                    {
                        var fixedMods = TAndromedaParams.GetProperty("FixedModifications")?.GetValue(sp);
                        MCheckFixed.Invoke(null, new[] { fixedMods });
                    }

                    string key = HashFileContent(par[i]);
                    if (key != cachedKey || MPepReset == null || MModPepReset == null)
                    {
                        (cProt as IDisposable)?.Dispose();
                        (cPep as IDisposable)?.Dispose();
                        (cModPep as IDisposable)?.Dispose();
                        cProt = cPep = cModPep = null;
                        cModPepPath = null;

                        object[] gdArgs = new object[] { null, null, null, null, sp, 1, searchFolder, calculationType, profilePerformance };
                        mGetData.Invoke(plc, gdArgs);
                        cProt = gdArgs[0];
                        cPep = gdArgs[1];
                        cModPep = gdArgs[2];
                        cModPepPath = (string)gdArgs[3];
                        cachedKey = key;
                    }
                    else
                    {
                        // Reset binary stream cursors (position=0, fileIndex=0) before next ascending-mass .apl file!
                        MPepReset.Invoke(cPep, null);
                        MModPepReset.Invoke(cModPep, null);
                        reused++;
                    }

                    MSearchApl.Invoke(null, new object[]
                    {
                        apl[i], cPep, cModPep, cModPepPath, sp, cProt, firstSearch, 1, crossNone
                    });
                    processed++;
                }
            }
            finally
            {
                (cProt as IDisposable)?.Dispose();
                (cPep as IDisposable)?.Dispose();
                (cModPep as IDisposable)?.Dispose();
            }

            if (_verbose)
                Console.Error.WriteLine($"[MQ-Turbo] Worker {jobIndex}/{jobCount} ({claimTag}) searched {processed}/{par.Length} .apl chunks (zero-sleep, index-reused={reused}, lockfree-hits={PeptideCachePatches.LockFreeHits})");
        }
    }

    // -------------------------------------------------------------------------
    // PeptideListController Lock-Free Read-Only Fast Path
    // -------------------------------------------------------------------------
    internal static class PeptideCachePatches
    {
        private static Type TProteinSet;
        private static Type TPeptideSet;
        private static Type TModPepSet;
        private static MethodInfo MGetProtPath;
        private static MethodInfo MGetPepPath;
        private static MethodInfo MGetModPath;
        private static int _lockFreeHits;
        public static int LockFreeHits => Volatile.Read(ref _lockFreeHits);

        public static void Bind(Assembly msLib, Type plc)
        {
            TProteinSet = msLib.GetType("MsLib.Data.Protein.ProteinSet");
            TPeptideSet = msLib.GetType("MsLib.Data.Peptide.PeptideSet");
            TModPepSet = msLib.GetType("MsLib.Data.ModPep.ModifiedPeptideSet");
            MGetProtPath = plc.GetMethod("GetProteinPath", BindingFlags.Public | BindingFlags.Instance);
            MGetPepPath = plc.GetMethod("GetPeptidePath", BindingFlags.Public | BindingFlags.Instance);
            MGetModPath = plc.GetMethod("GetModPeptidePath", BindingFlags.Public | BindingFlags.Instance);
        }

        private static bool HasCompleteFile(string dir, string fileName)
        {
            string p = Path.Combine(dir, fileName);
            return File.Exists(p) && new FileInfo(p).Length > 0;
        }

        public static bool GetProteinSetPrefix(object __instance, object[] __args, ref object __result)
        {
            if (MGetProtPath == null || TProteinSet == null) return true;
            try
            {
                string path = (string)MGetProtPath.Invoke(__instance, __args);
                // Require final completion artifacts before bypassing LockFile!
                if (!string.IsNullOrEmpty(path) && Directory.Exists(path) && HasCompleteFile(path, "proteins.stat"))
                {
                    object ps = Activator.CreateInstance(TProteinSet, new object[] { path });
                    if (ps != null)
                    {
                        Interlocked.Increment(ref _lockFreeHits);
                        __result = ps;
                        return false;
                    }
                }
            }
            catch
            {
            }
            return true;
        }

        public static bool GetPeptideSetPrefix(object __instance, object[] __args, ref object __result)
        {
            if (MGetPepPath == null || TPeptideSet == null) return true;
            try
            {
                object[] pathArgs = new object[]
                {
                    __args[1], __args[2], __args[3], __args[4], __args[5], __args[6], __args[7],
                    __args[8], __args[9], __args[10], __args[11], __args[12], __args[17], __args[18]
                };
                string path = (string)MGetPepPath.Invoke(__instance, pathArgs);
                if (!string.IsNullOrEmpty(path) && Directory.Exists(path) && HasCompleteFile(path, "peptides.stat") && HasCompleteFile(path, "peptides.ind"))
                {
                    object ps = Activator.CreateInstance(TPeptideSet, new object[] { path });
                    TPeptideSet.GetMethod("Init")?.Invoke(ps, null);
                    Interlocked.Increment(ref _lockFreeHits);
                    __result = ps;
                    return false;
                }
            }
            catch
            {
            }
            return true;
        }

        public static bool GetModPeptideSetPrefix(object __instance, object[] __args, ref object __result)
        {
            if (MGetModPath == null || TModPepSet == null) return true;
            // Preserve stock Array.Sort normalization when additional variable mods are enabled
            if (__args.Length > 13 && __args[13] is bool hasAddtl && hasAddtl)
                return true;
            try
            {
                object[] pathArgs = new object[]
                {
                    __args[1], __args[2], __args[3], __args[4], __args[5], __args[6], __args[7],
                    __args[8], __args[9], __args[10], __args[11], __args[12], __args[13], __args[14],
                    __args[15], __args[16], __args[18], __args[19], __args[20], __args[25], __args[26]
                };
                string path = (string)MGetModPath.Invoke(__instance, pathArgs);
                if (!string.IsNullOrEmpty(path) && Directory.Exists(path) &&
                    HasCompleteFile(path, "modPeptides.stat") && HasCompleteFile(path, "modPeptides.ind"))
                {
                    object mps = Activator.CreateInstance(TModPepSet, new object[] { path });
                    TModPepSet.GetMethod("Init")?.Invoke(mps, null);
                    Type vt = typeof(ValueTuple<,>).MakeGenericType(TModPepSet, typeof(string));
                    Interlocked.Increment(ref _lockFreeHits);
                    __result = Activator.CreateInstance(vt, new object[] { mps, path });
                    return false;
                }
            }
            catch
            {
            }
            return true;
        }
    }
}
