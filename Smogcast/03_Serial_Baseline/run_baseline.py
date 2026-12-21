"""Builds, tests, generates data, times the serial baseline and writes results.txt.
Usage:  python run_baseline.py          (takes several minutes; needs about 1 GB free disk)"""
import os, platform, shutil, subprocess, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
FLAGS = ["-O2", "-std=c++17"]
exe = "serial.exe" if os.name == "nt" else "./serial"
log = open("results.txt", "w")
def say(s=""):
    print(s, flush=True); log.write(s + "\n"); log.flush()
def sh(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode: say(r.stdout + r.stderr); sys.exit("FAILED: " + " ".join(cmd))
    return r.stdout.strip()
def hw():
    try:
        if os.name == "nt":
            return sh(["powershell", "-NoProfile", "-Command",
                "$c=Get-CimInstance Win32_Processor; $s=Get-CimInstance Win32_ComputerSystem; "
                "$g=(Get-CimInstance Win32_VideoController).Name -join ', '; "
                "\"CPU: $($c.Name); cores: $($c.NumberOfCores); threads: $($c.NumberOfLogicalProcessors); "
                "RAM GB: $([math]::Round($s.TotalPhysicalMemory/1GB,1)); GPU: $g\""])
        if sys.platform == "darwin":
            return sh(["sysctl", "-n", "machdep.cpu.brand_string", "hw.physicalcpu", "hw.memsize"])
        return sh(["sh", "-c", "lscpu | grep -E 'Model name|^CPU\\(s\\)|Core|cache'; free -h | head -2"])
    except BaseException as e:
        return f"(could not detect: {e}; write it by hand)"
if not shutil.which("g++"): sys.exit("g++ not found - install MinGW-w64 (Windows) or build-essential (Linux)")
say("OS: " + platform.platform()); say(hw())
say("Compiler: " + sh(["g++", "--version"]).splitlines()[0])
build = ["g++", *FLAGS, "serial.cpp", "-o", "serial"]
sh(build); say("Build: " + " ".join(build))
say("\n== SELF TESTS =="); say(sh([exe, "--test"]))
res = {}
for name, n, folder, reps in [("dev64", 64, "SmogCast_Dataset", 5), ("S", 120, "data_S", 5), ("M", 480, "data_M", 3)]:
    say(f"\n== TIER {name} ({n}x{n}) ==")
    if not os.path.exists(folder + "/metadata.json"):
        sh([sys.executable, "generate_smogcast_dataset.py", str(n), folder])
    runs = []
    for k in range(reps):
        o = sh([exe, "--data", folder, "--out", "output_" + name])
        t = dict(x.split("=") for x in o.splitlines()[-1].split()[1:])
        runs.append({a: float(b) for a, b in t.items()})
        if k == 0: say("\n".join(o.splitlines()[:2]))
        say(f"run {k+1}: " + " ".join(f"{a}={b:.4f}" for a, b in runs[-1].items()))
    mn = min(runs, key=lambda r: r["total"])
    avg = {a: sum(r[a] for r in runs) / reps for a in mn}
    say("MIN : " + " ".join(f"{a}={b:.4f}" for a, b in mn.items()))
    say("AVG : " + " ".join(f"{a}={b:.4f}" for a, b in avg.items()))
    fs = 1 - mn["stencil"] / mn["total"]
    say(f"share of total: " + " ".join(f"{a}={100*mn[a]/mn['total']:.1f}%" for a in ["input", "stencil", "reduce", "output"]))
    say("Amdahl, only stencil parallel:  f=%.4f  " % fs + "  ".join(f"S({p})={1/(fs+(1-fs)/p):.2f}" for p in (2, 4, 8, 16)) + f"  max={1/fs:.1f}")
    fs2 = 1 - (mn["stencil"] + mn["reduce"]) / mn["total"]
    say("Amdahl, stencil+reduce parallel: f=%.4f  " % fs2 + "  ".join(f"S({p})={1/(fs2+(1-fs2)/p):.2f}" for p in (2, 4, 8, 16)) + f"  max={1/fs2:.1f}")
    steps = {64: 672, 120: 1200, 480: 5232}[n]
    cost = mn["stencil"] / (n * n * steps) * 1e9
    say(f"cost per cell update = {cost:.3f} ns  ({18/cost:.2f} GFLOP/s at about 18 flops per update, {48/cost:.1f} GB/s at about 48 bytes per update)")
    res[name] = (mn, n, steps)
    if name == "dev64":
        say("\n== INDEPENDENT CROSS-CHECK (Python) =="); say(sh([sys.executable, "verify.py", folder, "output_dev64"]))
(a, na, sa), (b, nb, sb) = res["S"], res["M"]
say("\n== MODEL: calibrate on tier S, predict tier M ==")
for part, wa, wb in [("stencil", na*na*sa, nb*nb*sb), ("input", 48*na*na, 48*nb*nb)]:
    pred = a[part] / wa * wb
    say(f"{part}: predicted {pred:.3f} s, measured {b[part]:.3f} s, error {100*(pred-b[part])/b[part]:+.1f}%")
c = b["stencil"] / (nb*nb*sb)
say("\n== PROJECTED serial stencil time from tier M cost per update ==")
for tier, updates in [("M", 1.2e9), ("L", 2.2e10), ("XL", 2.2e11)]:
    say(f"{tier}: 1 member {c*updates:.0f} s, 16 members {16*c*updates/60:.1f} min, 32 members {32*c*updates/60:.1f} min")
say("\nDONE. results.txt written.")
