#!/usr/bin/env python3
"""Full dynamic TRIDYN2022 run of the implant, to validate the fast model.

Three chained runs, each starting from the last profile of the one before (cdat -1, .prv file).
--schedule actual (Josh, 28 October 2026: the implant as delivered, in nominal fluence, the
charge over the 19.99 mm^2 of a Gaussian of 4.2 mm FWHM, as model.ACTUAL):

  1  59 keV, 5.40e18 ions/cm2 (172.968 mC over 27450 s)
  2  energy ramped linearly from 59 to 30 keV (irrd), 2.58e17 ions/cm2 (8.256 mC over 1200 s)
  3  30 keV, 3.19e17 ions/cm2 (10.22265 mC over 1530 s)

--schedule local (22 December 2026): the implant as delivered at its measured local fluence, the
fluence at the centre of the disc in Table 6.1 of the thesis (charge times the current density at the
centre of the beam per unit current, times the gain of the bias's lens):

  1  59 keV, 7.64e18 ions/cm2
  2  energy ramped linearly from 59 to 30 keV (irrd), 3.03e17 ions/cm2
  3  30 keV, 3.01e17 ions/cm2

--sbe sets the surface binding energy of every component (TRIDYN's default for silicon is 4.70 eV) the
way the static grid does (run_static_grid.py: 'sbes' scaled from 4.70 eV and 'efin' at the same energy),
and --angle the angle of incidence in the 'irra' line (as run_tilt_sbe_check.py does). With neither the
inputs are exactly those of the earlier runs.

--schedule first-recorded (the default, and the run of 23 October 2026):

  1  58 keV, 8e18 ions/cm2
  2  energy ramped linearly from 58 to 28 keV (irrd), 8e17 ions/cm2
  3  28 keV, 2e17 ions/cm2

The target is natural silicon, but the beam is a separate component (a label) with the mass of
28Si, so TRIDYN tracks four components: 1 beam, 2 substrate 28Si, 3 29Si, 4 30Si. The substrate
fraction (2+3+4) can then be followed down to about 1e-3, which 29Si alone (twenty times rarer)
could not be at any affordable precision; 29Si itself is kept as a check. The settings are those
of run_static_grid.py (15 eV threshold, 4.70 eV surface binding energy), so the packed kernels
from that grid apply directly.

Precision: with --ions1 4e7 (default) one pseudo-atom is 2e-5 atoms/A^2, about 1/25000 of a
10 A depth interval, so a substrate fraction of 1.5e-3 (about 70 ppm of 29Si) is resolved to
about 15% per interval. Stage 1 then takes roughly 2 h on 64 threads; 1.6e8 ions halve the
noise and take four times as long. The density is relaxed every 1000 pseudo-ions at most (relx;
0.02 A^-2 in the first-recorded schedule, 0.0135 A^-2 in the actual one): TRIDYN's default
(1/1000 of the run) would be 0.8 A^-2, during which more than the top 10 A interval is sputtered
away. (In test runs at 28 keV, 0.1 and 0.01 A^-2 between relaxations gave the same yield and
profiles, so this is a precaution.)

Threads. As far as its logs show, TRIDYN takes no more threads than there are pseudo-ions between
two relaxations, and it shortens the interval set by relx until its outputs fall on relaxations.
The first run (4e7, 4e6 and 1e6 pseudo-ions, outputs at whole fractions of each) relaxed every 125
to 1250 pseudo-ions on 64 threads. The actual schedule as first set up (4e7 pseudo-ions with
outputs every 1/54 and 1/27 of the run, not whole numbers of pseudo-ions) relaxed every 2, on 2
threads, at a twentieth of the pace (28 October 2026). So each stage now has a whole number of
1e5 pseudo-ions (within 3% of the same areal density per pseudo-atom; the profiles passed from
stage to stage are densities and fractions, so this does not matter), its log every 1/100 of the
run and its profiles every 1/n and integral outputs every 1/2n of it, n dividing 50: every output
then falls on a multiple of 1000 pseudo-ions. Before each stage the script checks: it starts
TRIDYN for a moment in a scratch folder, reads the relaxation interval it settled on (from
_indat.dat) and its threads (from its log, if shown in time), and stops if TRIDYN would use fewer
than half the threads asked for (--allow-slow runs it anyway). While a stage runs it prints the
threads TRIDYN took and, after its first progress report, how long the stage will take.
--probe-only makes the checks and stops (stages 2 and 3 need a profile to start from:
--probe-prv, any _prNNN.dat).

    python3 run_dynamic_validation.py --tridyn ~/TRIDYN/tridyn2022ll --root ~/TRIDYN/dyn_actual --schedule actual
    python3 run_dynamic_validation.py --tridyn ~/TRIDYN/tridyn2022ll --root ~/TRIDYN/dyn_validation

Outputs: <root>/stage1, stage2, stage3, each with _prNNN.dat profiles (in the actual schedule 25
in stage 1, every 21.6 A^-2, and 10 in stages 2 and 3), _srfe.dat (surface height), _spyl.dat,
_ardn.dat, _srfc.dat. Copy the three folders back (about 30 MB) for validate_actual.py.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import time

MASS = (27.9769265, 27.9769265, 28.9764947, 29.9737702)
COMP = (0.0, 0.92223, 0.04685, 0.03092)
STAGES = "800:58,80:58-28,20:28"        # fluence (A^-2) : energy (keV) or ramp, per stage
# the implant as delivered: charge / e / 0.199905 cm^2 (2 pi (4.2 mm / 2.35482)^2), in ions/A^2
_E = 1.602176634e-19
_AREA_CM2 = 2 * 3.141592653589793 * (0.42 / (2 * (2 * 0.6931471805599453) ** 0.5)) ** 2
_ACTUAL_A2 = [q / _E / _AREA_CM2 / 1e16 for q in (172.968e-3, 8.256e-3, 10.22265e-3)]
SCHEDULES = {
    "first-recorded": STAGES,
    "actual": f"{_ACTUAL_A2[0]:.3f}:59,{_ACTUAL_A2[1]:.3f}:59-30,{_ACTUAL_A2[2]:.3f}:30",
    # the measured local fluences of the thesis's Table 6.1 (7.64e18, 3.03e17, 3.01e17 ions/cm2), in ions/A^2
    "local": "764.0:59,30.3:59-30,30.1:30",
}
SBE_DEFAULT = 4.70                         # TRIDYN's surface binding energy for silicon, eV


def parse_stages(text):
    out = []
    for i, part in enumerate(text.split(",")):
        fl, en = part.split(":")
        e = en.split("-")
        out.append((f"stage{i + 1}", float(fl), float(e[0]) * 1000.0, float(e[1]) * 1000.0 if len(e) > 1 else None))
    return out


UNIT = 100000                              # each stage has a whole number of these pseudo-ions
RELX = 1000                                # pseudo-ions between relaxations at most; divides UNIT / 100
PROFILE_COUNTS = (1, 2, 5, 10, 25, 50)     # divisors of 50: profiles every 1/n, integral outputs every 1/2n


def stage_plan(fl, psi):
    """(pseudo-ions, profiles) for a stage of fl A^-2 at about psi A^-2 per pseudo-ion, such that every
    output of TRIDYN (log every 1/100 of the run, profiles every 1/n, integral outputs every 1/2n) is a
    whole multiple of RELX pseudo-ions; about one profile per 20 A^-2 in long stages, 10 in short ones."""
    ions = max(1, int(round(fl / psi / UNIT))) * UNIT
    target = fl / 20.0 if fl >= 200 else 10
    nprof = min(PROFILE_COUNTS, key=lambda n: (abs(n - target), -n))
    return ions, nprof


def make_input(rid, idx, fluence, e0, e1, ions, threads, nprof, ninteg, relx, sbe=None, angle=0.0):
    iq0 = 0 if idx == 0 else -1
    lines = [f"{rid} dynamic validation, stage {idx + 1}",
             f"cdat {iq0} {fluence} 1", "geom 6000. 600 0.", "atda Si Si Si Si"]
    if iq0 == 0:
        lines.append("comp " + " ".join(f"{q}" for q in COMP))
    lines.append(f"irra 1 {e0:.1f} {angle:.1f} 1.0")
    if e1 is not None:
        lines.append(f"irrd 1 1 {e1:.1f}")
    lines += [f"thrd {threads}", f"pspr {int(round(ions))}", f"relx {int(relx)}", f"rand {13579 + idx}"]
    for k, m in enumerate(MASS):
        lines += [f"mass {k + 1} {m}", f"dens {k + 1} 0.04977", f"eblk {k + 1} 0.0", f"edsp {k + 1} 15.0"]
    if sbe is not None:
        lines.append(f"sbes {sbe / SBE_DEFAULT:.4f}")
        lines += [f"efin {k + 1} {sbe:.3f}" for k in range(len(MASS))]
    lines += [f"fout 100 {ninteg} {nprof}", "outp", "outi ardn spyl srfe srfc"]
    return "\n".join(lines) + "\n\n\n"


THREADS_RE = re.compile(r"pseudoprojectile parallelization with\s+(\d+)\s+threads")
RELAX_RE = re.compile(r"dynamic relaxation after\s+(\d+)\s+pseudoprojectiles")
PROGRESS_RE = re.compile(r"(\d+)\s+pseudoprojectile histories accomplished: elapsed real time=\s*(\d+)\s*s")


def watch(p, log, asked, ions, poll_s=15):
    """Wait for TRIDYN, reporting from its log the threads it took and its pace."""
    threads = pace = None
    while p.poll() is None:
        time.sleep(poll_s)
        try:
            text = open(log, errors="replace").read()
        except OSError:
            continue
        m = THREADS_RE.search(text) if threads is None else None
        if m:
            threads = int(m.group(1))
            r = RELAX_RE.search(text)
            print(f"   TRIDYN took {threads} of {asked} threads" + (f", relaxing every {r.group(1)} pseudo-ions" if r else "")
                  + ("   WARNING: fewer than half; the stage will be slow (see the docstring)" if threads < asked / 2
                     else ""), flush=True)
        hits = PROGRESS_RE.findall(text) if pace is None else []
        if hits:
            done, secs = (int(v) for v in hits[0])
            if done and secs:
                pace = done / secs
                print(f"   {done:.3g} pseudo-ions in {secs / 60:.1f} min: about {ions / pace / 3600:.1f} h for the stage "
                      f"at this pace", flush=True)
    return p.returncode


def read_setup(indat, log):
    """What TRIDYN set up, from its _indat.dat (line 2: fluence, psi, precision, pseudo-ions in all, ...,
    pseudo-ions between relaxations, ...) and its log: {'total', 'relax', 'threads'}, as found."""
    info = {}
    try:
        f2 = open(indat).read().splitlines()[1].split()
        info.update(total=int(f2[3]), relax=int(f2[7]))
    except (OSError, IndexError, ValueError):
        pass
    try:
        text = open(log, errors="replace").read()
    except OSError:
        text = ""
    for key, rx in (("threads", THREADS_RE), ("relax", RELAX_RE)):
        m = rx.search(text)
        if m:
            info[key] = int(m.group(1))
    return info


def probe(exe, folder, rid, wait_s=90):
    """Start TRIDYN on a stage's input (and .prv) in a scratch folder just long enough to see how it set
    the run up, then stop it and remove the folder. Returns read_setup's dict (empty if nothing showed)."""
    d = os.path.join(folder, "probe")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    for ext in (".in", ".prv"):
        if os.path.exists(os.path.join(folder, rid + ext)):
            shutil.copy(os.path.join(folder, rid + ext), d)
    indat, log = os.path.join(d, rid + "_indat.dat"), os.path.join(d, "probe.log")
    env = dict(os.environ, GFORTRAN_UNBUFFERED_PRECONNECTED="y")
    info = {}
    with open(os.path.join(d, rid + ".in")) as fin, open(log, "w") as fout:
        p = subprocess.Popen([exe], stdin=fin, stdout=fout, stderr=subprocess.STDOUT, cwd=d, env=env)
        t0 = time.time()
        try:
            while time.time() - t0 < wait_s and p.poll() is None:
                time.sleep(1)
                info = read_setup(indat, log)
                if "threads" in info or ("relax" in info and time.time() - t0 > 15):
                    break
        finally:
            if p.poll() is None:
                p.kill()
                p.wait()
    info = read_setup(indat, log) or info
    shutil.rmtree(d, ignore_errors=True)
    return info


def check(name, info, asked):
    """Print what the probe saw; return the threads TRIDYN would use (None if unknown)."""
    if not info:
        print(f"   {name}: TRIDYN showed nothing of its set-up within the wait", flush=True)
        return None
    can = info.get("threads") or (min(asked, info["relax"]) if "relax" in info else None)
    print(f"   {name}: TRIDYN relaxes every {info.get('relax', '?')} pseudo-ions ({info.get('total', '?')} in all), "
          + (f"takes {info['threads']} threads" if "threads" in info else f"so at most {can} threads"), flush=True)
    return can


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tridyn", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--schedule", choices=sorted(SCHEDULES), default="first-recorded",
                    help="named schedule (default: %(default)s); 'actual' is the implant as delivered")
    ap.add_argument("--stages", default=None, help="fluence (A^-2):energy (keV) or ramp, per stage, overriding "
                                                   "--schedule (first-recorded: %s)" % STAGES)
    ap.add_argument("--ions1", type=float, default=4e7, help="pseudo-ions for stage 1 (the others scale with fluence)")
    ap.add_argument("--threads", type=int, default=64)
    ap.add_argument("--sbe", type=float, default=None,
                    help="surface binding energy of every component, eV (default: TRIDYN's own, 4.70 eV)")
    ap.add_argument("--angle", type=float, default=0.0, help="angle of incidence from the normal, degrees")
    ap.add_argument("--relx", type=int, default=RELX,
                    help="pseudo-ions between dynamic relaxations, at most (default %(default)s; keep it a divisor "
                         "of 1000 so that the outputs fall on relaxations)")
    ap.add_argument("--allow-slow", action="store_true", help="run a stage even if TRIDYN would take few threads")
    ap.add_argument("--probe-only", action="store_true", help="check how TRIDYN sets up each stage, and stop")
    ap.add_argument("--probe-prv", default=None, help="with --probe-only: a profile to start stages 2 and 3 from")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)
    exe = os.path.abspath(os.path.expanduser(a.tridyn))
    root = os.path.abspath(os.path.expanduser(a.root))
    stages = parse_stages(a.stages or SCHEDULES[a.schedule])
    print("stages:", ", ".join(f"{n} {fl:.2f} A^-2 at {e0 / 1e3:g}" + (f" to {e1 / 1e3:g}" if e1 else "") + " keV"
                               for n, fl, e0, e1 in stages), flush=True)
    print(f"surface binding energy {a.sbe if a.sbe is not None else SBE_DEFAULT:g} eV"
          + ("" if a.sbe is not None else " (TRIDYN's default)") + f", angle of incidence {a.angle:g} deg", flush=True)
    if 1000 % a.relx:
        print(f"warning: --relx {a.relx} does not divide 1000, so TRIDYN may shorten it (and take fewer threads)")
    psi = stages[0][1] / a.ions1                      # areal density per pseudo-atom (nearly the same in all stages)
    prev = None
    for idx, (name, fl, e0, e1) in enumerate(stages):
        folder = os.path.join(root, name)
        os.makedirs(folder, exist_ok=True)
        rid = f"DV{idx + 1}_SiSi_"[:10].ljust(10, "_")
        ions, nprof = stage_plan(fl, psi)
        relx = max(a.threads, a.relx)
        print(f"{name}: {ions:.4g} pseudo-ions ({fl / ions:.4g} A^-2 each), {nprof} profiles, relx {relx}", flush=True)
        text = make_input(rid, idx, fl, e0, e1, ions, a.threads, nprof, nprof * 2, relx, a.sbe, a.angle)
        open(os.path.join(folder, rid + ".in"), "w").write(text)
        if prev is not None:
            last = sorted(glob.glob(os.path.join(prev, "*_pr[0-9][0-9][0-9].dat")))
            if a.probe_only and a.probe_prv:
                last = [os.path.abspath(os.path.expanduser(a.probe_prv))]
            if not last and not (a.dry_run or a.probe_only):
                raise RuntimeError(f"no profile from {prev} to start {name} from")
            if last:
                shutil.copy(last[-1], os.path.join(folder, rid + ".prv"))
        prev = folder
        if a.dry_run:
            continue
        if a.probe_only:
            if idx and not os.path.exists(os.path.join(folder, rid + ".prv")):
                print(f"   {name}: no profile to start from (give --probe-prv)")
            else:
                check(name, probe(exe, folder, rid), a.threads)
            continue
        out = os.path.join(folder, rid + "_out.dat")
        if os.path.exists(out) and "total backward sputtering yield" in open(out, errors="replace").read():
            print(f"{name}: already done")
            continue
        can = check(name, probe(exe, folder, rid), a.threads)
        if can is not None and can < a.threads / 2 and not a.allow_slow:
            raise SystemExit(f"{name}: TRIDYN would run on about {can} of {a.threads} threads, so it was not started "
                             "(see the docstring; --allow-slow runs it anyway)")
        print(f"{name}: {fl} A^-2 with {ions:.3g} pseudo-ions ...", flush=True)
        t = time.time()
        log = os.path.join(folder, rid + ".log")
        env = dict(os.environ, GFORTRAN_UNBUFFERED_PRECONNECTED="y")      # so that the log is current
        with open(os.path.join(folder, rid + ".in")) as fin, open(log, "w") as fout:
            p = subprocess.Popen([exe], stdin=fin, stdout=fout, stderr=subprocess.STDOUT, cwd=folder, env=env)
            watch(p, log, a.threads, ions)
        print(f"   done in {(time.time() - t) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
