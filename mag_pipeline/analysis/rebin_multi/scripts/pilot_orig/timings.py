"""Wall time and peak RSS per pilot job, from the lane logs (queue2.sh TIME lines). usage: timings.py"""
import glob, re, os
rows = []
for f in sorted(glob.glob("/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/logs_*.txt")):
    lane = os.path.basename(f)[5:-4]
    job = None
    for line in open(f, errors="replace"):
        m = re.match(r"(\S+ \S+) start (\S+): (.*)", line)
        if m:
            job = (m.group(1), m.group(3)); continue
        m = re.match(r"TIME maxrss_kb=(\d+) wall_s=([\d.]+) user_s=([\d.]+) sys_s=([\d.]+)", line)
        if m and job:
            j = job[1].replace("/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/pilot/", "")
            j = j.replace("/home/freiburger/Documents/py_venv/bin/python", "py").replace("/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/R2_C_D2", "P")
            if "while systemctl" in j or j.startswith("CMD until"):
                job = None; continue
            rows.append((lane, job[0], float(m.group(2)), int(m.group(1)) / 1048576, (float(m.group(3)) + float(m.group(4))) / 3600, j[:110]))
            job = None
for r in rows:
    print(f"{r[0]:4s} {r[1]}  wall {r[2]:7.0f} s  maxrss {r[3]:5.2f} GB  cpu {r[4]:5.2f} h  {r[5]}")
