import sys, os, time, subprocess, fcntl, pathlib, datetime
from pathlib import Path

Path(".cache").mkdir(exist_ok=True)
lock = open(".cache/serial.lock", "w")
fcntl.flock(lock, fcntl.LOCK_EX)
p = subprocess.Popen(sys.argv[1:])
peak = 0
while p.poll() is None:
    try:
        rss = (
            int(subprocess.check_output(["ps", "-o", "rss=", "-p", str(p.pid)]).strip())
            * 1024
        )
        peak = max(peak, rss)
        if rss > 7.6e9:
            p.terminate()
            print("RSS safety threshold", rss)
    except (ValueError, subprocess.CalledProcessError):
        pass
    time.sleep(0.4)
with open("00_docs/runs.tsv", "a") as f:
    print(
        datetime.datetime.now().isoformat(),
        p.returncode,
        peak,
        " ".join(sys.argv[1:]),
        file=f,
        sep="\t",
    )
sys.exit(p.returncode)
