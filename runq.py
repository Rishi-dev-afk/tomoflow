"""Run the kinetic cases listed in queue2.txt (lines: a ke nx ny nth) one fresh process each (run2.py), skipping rows already in
lowke.csv / lowke2.csv. Stops itself before the 300 s shell limit; rerun until it prints DONE."""
import subprocess, sys, time
import extrap

start = time.time()
R = extrap.load()
for line in open("queue2.txt"):
    if not line.strip() or line.startswith("#"):
        continue
    a, ke, nx, ny, nth = line.split()
    if (float(a), float(ke), 2.0, 2.0, int(nx), int(ny), int(nth)) in R:
        continue
    left = 280 - (time.time() - start) - 140      # one restart cycle (200 matvecs) can take 100 s at nx = 160, plus factorisation
    if left < 20:
        print("partial; rerun"); sys.exit()
    p = subprocess.run([sys.executable, "run2.py", a, ke, nx, ny, nth, "2", "2", str(int(left))], capture_output=True, text=True, timeout=285 - (time.time() - start))
    out = [l for l in p.stdout.splitlines() if l.startswith("a=")]
    print(out[-1] if out else f"exit {p.returncode} {p.stderr[-200:]}", flush=True)
    if p.returncode != 0:
        print("FAILED (137 = memory kill, 124 = timeout):", line.strip()); sys.exit(1)
    if "partial" in p.stdout:
        print("partial; rerun"); sys.exit()
    R = extrap.load()
print("DONE")
