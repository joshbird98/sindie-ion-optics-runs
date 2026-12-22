#!/usr/bin/env python3
"""Two dynamic TRIDYN2022 runs of the high-fluence implant at its measured local fluence, for Chapters 5 and 6 of
the thesis, run on ibc-compute02 and reported back through this branch of sindie-ion-optics-runs.

  A  TRIDYN's default physics (4.70 eV surface binding energy, normal incidence): the run that Chapter 5
     compares with the flow model
  B  the calibrated binding energy of Chapter 6 (5.05 eV) at the layer's effective angle of incidence (14.1 deg),
     to compare with the measured profile and with the flow model at the same physics

Each is run_dynamic_validation.py --schedule local: 59 keV to 7.64e18, a ramp from 59 to 30 keV of 3.03e17 and
30 keV to 3.01e17 ions/cm2, chained, with 5.66e7 pseudo-ions in the main stage (the same areal density per
pseudo-ion as the run of 29 October 2026, so the same noise). Started with

    nohup python3 reruns.py > reruns.log 2>&1 &

it runs A and B side by side on 64 threads each (--sequential runs them one after the other), and every ten
minutes commits status/ (progress, the tails of the logs, the load on the machine) and pushes it to this branch.
When a run finishes, its folder is packed into results/ and pushed. Stop it with  kill $(cat reruns.pid) , which
stops TRIDYN too; started again, it skips the stages already finished (a stage cut short starts again).

    python3 reruns.py --dry-run      writes the inputs of both runs and shows them, without TRIDYN or a push

Standard library only; Python 3.6 or later.
"""
import argparse
import datetime
import glob
import json
import os
import re
import signal
import socket
import subprocess
import sys
import tarfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
STATUS = os.path.join(HERE, "status")
RESULTS = os.path.join(HERE, "results")
RUNS = {
    "A": {"root": "~/TRIDYN/dyn_local_A", "args": [],
          "label": "default physics: 4.70 eV, normal incidence (Chapter 5)"},
    "B": {"root": "~/TRIDYN/dyn_local_B", "args": ["--sbe", "5.05", "--angle", "14.1"],
          "label": "calibrated physics: 5.05 eV at 14.1 deg (Chapter 6)"},
}
COMMON = ["--schedule", "local", "--ions1", "5.66e7"]
PROGRESS_RE = re.compile(r"(\d+)\s+pseudoprojectile histories accomplished: elapsed real time=\s*(\d+)\s*s")
THREADS_RE = re.compile(r"pseudoprojectile parallelization with\s+(\d+)\s+threads")
DONE_MARK = "total backward sputtering yield"

stop_requested = []


def now():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(msg):
    line = "[%s] %s" % (now(), msg)
    print(line, flush=True)
    try:
        os.makedirs(STATUS, exist_ok=True)
        with open(os.path.join(STATUS, "driver.log"), "a") as fh:
            fh.write(line + "\n")
    except OSError:
        pass


def git(*args):
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0")
    env.pop("SSH_ASKPASS", None)
    ident = ["-c", "user.name=SINDIE TRIDYN reruns", "-c", "user.email=runner@" + socket.gethostname()]
    return subprocess.run(["git", "-C", HERE] + ident + list(args), stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, universal_newlines=True, env=env)


def push(message, enabled):
    """Commit status/ and results/ and push them to this branch, retrying with a rebase if the branch moved."""
    if not enabled:
        return
    paths = [p for p in ("status", "results") if os.path.exists(os.path.join(HERE, p))]
    if not paths:                    # git add stages nothing at all if one of its paths is missing
        return
    git("add", "-A", *paths)
    if git("diff", "--cached", "--quiet").returncode == 0:
        return
    git("commit", "-q", "-m", message)
    branch = git("rev-parse", "--abbrev-ref", "HEAD").stdout.strip()
    for _ in range(5):
        if git("push", "-q", "origin", "HEAD:" + branch).returncode == 0:
            return
        git("pull", "-q", "--rebase", "--autostash", "origin", branch)
        time.sleep(5)
    log("warning: the push failed; the status stays committed here and goes with the next push")


def tail(path, n=40):
    try:
        with open(path, errors="replace") as fh:
            lines = fh.read().splitlines()
    except OSError:
        return []
    return [ln[:300] for ln in lines[-n:]]


def stage_status(root):
    """One entry per stage folder written so far: pseudo-ions asked, progress from TRIDYN's log, finished or not."""
    out, current_log = [], None
    for st in ("stage1", "stage2", "stage3"):
        ins = sorted(glob.glob(os.path.join(root, st, "*.in")))
        if not ins:
            continue
        rid = os.path.basename(ins[0])[:-3]
        d = os.path.dirname(ins[0])
        ions = None
        for line in open(ins[0], errors="replace"):
            if line.startswith("pspr"):
                ions = int(line.split()[1])
        try:
            outtext = open(os.path.join(d, rid + "_out.dat"), errors="replace").read()
        except OSError:
            outtext = ""
        entry = {"stage": st, "pseudo_ions": ions, "finished": DONE_MARK in outtext}
        logpath = os.path.join(d, rid + ".log")
        if os.path.exists(logpath):
            text = open(logpath, errors="replace").read()
            m = THREADS_RE.search(text)
            if m:
                entry["threads"] = int(m.group(1))
            hits = PROGRESS_RE.findall(text)
            if hits:
                n, secs = (int(v) for v in hits[-1])
                entry.update(histories=n, elapsed_min=round(secs / 60.0, 1))
                if ions and n:
                    entry["fraction"] = round(n / float(ions), 4)
                    if not entry["finished"]:
                        entry["remaining_h"] = round(secs * (ions - n) / float(n) / 3600.0, 2)
            if not entry["finished"]:
                current_log = logpath
        if entry["finished"]:
            entry["yields"] = [ln.strip() for ln in outtext.splitlines() if "yield" in ln.lower()][:8]
        out.append(entry)
    return out, current_log


def machine():
    info = {"cpus": os.cpu_count()}
    try:
        info["load_1_5_15"] = [round(v, 1) for v in os.getloadavg()]
    except OSError:
        pass
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable"):
                info["mem_available_GB"] = round(int(line.split()[1]) / 1048576.0, 1)
    except OSError:
        pass
    return info


def write_status(state, extra=None):
    os.makedirs(STATUS, exist_ok=True)
    doc = {"host": socket.gethostname(), "updated": now(), "machine": machine(), "runs": {}}
    doc.update(extra or {})
    for name, s in state.items():
        root = os.path.expanduser(RUNS[name]["root"])
        stages, current_log = stage_status(root)
        doc["runs"][name] = dict(label=RUNS[name]["label"], root=root, state=s["state"], exit_code=s.get("code"),
                                 started=s.get("started"), ended=s.get("ended"), command=s.get("command"),
                                 stages=stages)
        with open(os.path.join(STATUS, name + "_run.log"), "w") as fh:
            fh.write("\n".join(tail(os.path.join(root, "run.log"), 80)) + "\n")
        with open(os.path.join(STATUS, name + "_tridyn.log"), "w") as fh:
            fh.write("\n".join(tail(current_log, 40) if current_log else ["(no stage running)"]) + "\n")
    with open(os.path.join(STATUS, "status.json"), "w") as fh:
        json.dump(doc, fh, indent=2)
        fh.write("\n")


def pack(name):
    """The run's folder (inputs, logs, outputs; not the probe folders) into results/dyn_local_<name>.tar.gz."""
    root = os.path.expanduser(RUNS[name]["root"])
    os.makedirs(RESULTS, exist_ok=True)
    dest = os.path.join(RESULTS, "dyn_local_%s.tar.gz" % name)
    with tarfile.open(dest, "w:gz") as tf:
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if d != "probe"]
            for f in sorted(filenames):
                full = os.path.join(dirpath, f)
                tf.add(full, arcname=os.path.join("dyn_local_" + name, os.path.relpath(full, root)))
    return dest


def command(name, exe, threads, dry):
    root = os.path.expanduser(RUNS[name]["root"])
    cmd = [sys.executable, os.path.join(HERE, "run_dynamic_validation.py"), "--tridyn", exe, "--root", root,
           "--threads", str(threads)] + COMMON + RUNS[name]["args"]
    return cmd + (["--dry-run"] if dry else [])


def start(name, cmd):
    root = os.path.expanduser(RUNS[name]["root"])
    os.makedirs(root, exist_ok=True)
    fh = open(os.path.join(root, "run.log"), "a")
    fh.write("\n[%s] %s\n" % (now(), " ".join(cmd)))
    fh.flush()
    # its own session, so that a hang-up does not reach it and a stop reaches TRIDYN too (os.killpg)
    return subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=root, start_new_session=True)


def already_running(pidfile):
    try:
        pid = int(open(pidfile).read().strip())
        cmdline = open("/proc/%d/cmdline" % pid, "rb").read().decode(errors="replace")
    except (OSError, ValueError):
        return None
    return pid if (pid != os.getpid() and "reruns.py" in cmdline) else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tridyn", default=os.environ.get("TRIDYN", "~/TRIDYN/tridyn2022ll"),
                    help="TRIDYN2022 executable (default: $TRIDYN or %(default)s)")
    ap.add_argument("--runs", default="A,B", help="which runs (default %(default)s)")
    ap.add_argument("--threads", type=int, default=64, help="threads per run (default %(default)s)")
    ap.add_argument("--sequential", action="store_true", help="one run after the other, not side by side")
    ap.add_argument("--every", type=float, default=600, help="seconds between pushes of the status (default 600)")
    ap.add_argument("--no-push", action="store_true", help="write the status here but push nothing")
    ap.add_argument("--dry-run", action="store_true", help="write the inputs and show them; no TRIDYN, no push")
    a = ap.parse_args(argv)
    names = [n.strip().upper() for n in a.runs.split(",") if n.strip()]
    if not names or any(n not in RUNS for n in names):
        sys.exit("--runs takes A, B or A,B")
    exe = os.path.abspath(os.path.expanduser(a.tridyn))
    do_push = not (a.no_push or a.dry_run)

    if a.dry_run:
        for n in names:
            cmd = command(n, exe, a.threads, True)
            print("run %s (%s):\n  %s" % (n, RUNS[n]["label"], " ".join(cmd)), flush=True)
            subprocess.run(cmd, cwd=HERE)
            for st in ("stage1", "stage2", "stage3"):
                for f in sorted(glob.glob(os.path.join(os.path.expanduser(RUNS[n]["root"]), st, "*.in"))):
                    keep = [ln.rstrip() for ln in open(f) if ln.split()[:1] and ln.split()[0] in
                            ("cdat", "irra", "irrd", "pspr", "relx", "thrd", "sbes", "efin")]
                    print("  %s: %s" % (os.path.relpath(f, os.path.expanduser("~")), "; ".join(keep)))
        return

    pidfile = os.path.join(HERE, "reruns.pid")
    other = already_running(pidfile)
    if other:
        sys.exit("reruns.py is already running (pid %d); stop it first with  kill %d" % (other, other))
    open(pidfile, "w").write(str(os.getpid()))
    signal.signal(signal.SIGHUP, signal.SIG_IGN)

    def on_stop(signum, frame):
        stop_requested.append(signum)
    signal.signal(signal.SIGTERM, on_stop)
    signal.signal(signal.SIGINT, on_stop)

    state = {n: {"state": "pending"} for n in names}
    procs = {}
    if not (os.path.isfile(exe) and os.access(exe, os.X_OK)):
        log("no TRIDYN executable at %s (give --tridyn or set TRIDYN)" % exe)
        for n in names:
            state[n]["state"] = "not started"
        write_status(state, {"error": "no TRIDYN executable at " + exe})
        push("TRIDYN reruns: no executable at %s" % exe, do_push)
        sys.exit(1)

    git("pull", "-q", "--rebase", "--autostash")
    log("starting runs %s (%s), %d threads each, TRIDYN %s" % (", ".join(names),
        "one after the other" if a.sequential else "side by side", a.threads, exe))
    queue = list(names)

    def launch(n):
        cmd = command(n, exe, a.threads, False)
        procs[n] = start(n, cmd)
        state[n].update(state="running", started=now(), command=" ".join(cmd))
        log("run %s started (pid %d): %s" % (n, procs[n].pid, RUNS[n]["label"]))

    if a.sequential:
        launch(queue.pop(0))
    else:
        while queue:
            launch(queue.pop(0))
    write_status(state, {"mode": "sequential" if a.sequential else "side by side"})
    push("TRIDYN reruns: started %s" % ", ".join(names), do_push)
    next_push = time.time() + a.every

    while procs and not stop_requested:
        time.sleep(15)
        for n, p in list(procs.items()):
            code = p.poll()
            if code is None:
                continue
            del procs[n]
            state[n].update(state="finished" if code == 0 else "failed", code=code, ended=now())
            log("run %s %s (exit code %d)" % (n, state[n]["state"], code))
            try:
                dest = pack(n)
                log("run %s packed into %s" % (n, os.path.relpath(dest, HERE)))
            except (OSError, tarfile.TarError) as e:
                log("run %s could not be packed: %s" % (n, e))
            write_status(state)
            push("TRIDYN reruns: run %s %s" % (n, state[n]["state"]), do_push)
            next_push = time.time() + a.every
            if a.sequential and queue and not stop_requested:
                launch(queue.pop(0))
        if time.time() >= next_push:
            write_status(state)
            running = [n for n in state if state[n]["state"] == "running"]
            push("TRIDYN reruns: status (%s running)" % (", ".join(running) or "none"), do_push)
            next_push = time.time() + a.every

    if stop_requested:
        log("stop requested (signal %d): stopping TRIDYN" % stop_requested[0])
        for n, p in procs.items():
            try:
                os.killpg(p.pid, signal.SIGTERM)
            except OSError:
                pass
        t0 = time.time()
        while any(p.poll() is None for p in procs.values()) and time.time() - t0 < 30:
            time.sleep(1)
        for n, p in procs.items():
            if p.poll() is None:
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except OSError:
                    pass
            state[n].update(state="stopped", ended=now())
        for n in queue:
            state[n]["state"] = "not started (stopped)"
    log("done: " + ", ".join("%s %s" % (n, state[n]["state"]) for n in names))
    write_status(state)
    push("TRIDYN reruns: " + ", ".join("%s %s" % (n, state[n]["state"]) for n in names), do_push)
    try:
        os.remove(pidfile)
    except OSError:
        pass


if __name__ == "__main__":
    main()
