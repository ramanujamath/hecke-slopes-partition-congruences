"""Run every verification script, store logs in logs/ and a summary in
logs/SUMMARY.txt.  Exit status is nonzero if any script fails.
(check_level10_deep.py takes about a minute; the others a few seconds each.)"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "check_frobenius.py",
    "check_local_dynamics.py",
    "check_eta_powers.py",
    "check_delta.py",
    "check_level10.py",
    "check_level10_deep.py",
]


def main():
    logdir = os.path.join(HERE, "logs")
    os.makedirs(logdir, exist_ok=True)
    summary = []
    bad = 0
    for s in SCRIPTS:
        t0 = time.time()
        r = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
        dt = time.time() - t0
        name = s[:-3]
        with open(os.path.join(logdir, name + ".log"), "w") as fh:
            fh.write(r.stdout)
            if r.stderr:
                fh.write("\n--- stderr ---\n" + r.stderr)
        last = [ln for ln in r.stdout.splitlines() if ln.startswith("--")]
        line = (last[-1] if last else f"-- {name}: no summary (crashed)") + f"   [{dt:.1f}s]"
        if r.returncode != 0:
            bad += 1
            line += "   <-- FAILED"
        print(line, flush=True)
        summary.append(line)
    summary.append("ALL PASSED" if bad == 0 else f"{bad} SCRIPT(S) FAILED")
    with open(os.path.join(logdir, "SUMMARY.txt"), "w") as fh:
        fh.write("\n".join(summary) + "\n")
    print(summary[-1])
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
