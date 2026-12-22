# TRIDYN reruns (branch `tridyn-reruns`)

Two dynamic TRIDYN2022 runs of the high-fluence implant at its measured local fluence, for Chapters 5 and 6 of
the thesis. This branch holds only these runs; `main`, where the IBSimu runner works, is not touched.

| Run | Physics | For |
| --- | --- | --- |
| A | 4.70 eV surface binding energy (TRIDYN's default), normal incidence | Chapter 5: dynamic TRIDYN against the flow model, at the fluence measured in Chapter 6 |
| B | 5.05 eV (the calibrated binding energy), 14.1° from the normal (the layer's effective angle) | Chapter 6: against the measured profile, and against the calibrated model at the same physics |

Both runs: 59 keV to 7.64e18, a ramp from 59 to 30 keV of 3.03e17, then 30 keV to 3.01e17 ions/cm², chained;
600 layers of 1 nm; 5.66e7 pseudo-ions in the main stage (the areal density per pseudo-ion of the run of
29 October 2026, so the same noise), the density relaxed every 1000 pseudo-ions.

## Start (on ibc-compute02)

```bash
cd ~/sindie
git clone --branch tridyn-reruns --single-branch https://github.com/joshbird98/sindie-ion-optics-runs tridyn-reruns
cd tridyn-reruns
python3 reruns.py --dry-run                     # optional: writes and shows the inputs, runs nothing
nohup python3 reruns.py > reruns.log 2>&1 &
```

The clone and the pushes use the token already set up for the runner (`~/.config/sindie/token`), so there is
nothing to type. TRIDYN is taken from `~/TRIDYN/tridyn2022ll` (`--tridyn PATH` or `TRIDYN=PATH` to change it), and
the runs are written to `~/TRIDYN/dyn_local_A` and `~/TRIDYN/dyn_local_B`.

They run side by side on 64 threads each and should take about 3 hours (the main stage of the run of 29 October,
4e7 pseudo-ions, took 2 hours on 64 threads). If the machine is busy, `--sequential` runs one after the other, or
`--threads 48` takes fewer.

## Watching and stopping

* `tail -f reruns.log` on the cluster, or `status/` on this branch, pushed every ten minutes.
* `kill $(cat reruns.pid)` stops the runs, TRIDYN included, within about 15 s. Started again, it skips the stages
  already finished (a stage cut short starts again).

## What comes back

* `status/status.json`: for each run, its state and, for each stage, the pseudo-ions asked, the progress, the
  hours left, the threads TRIDYN took and, once finished, its yields; also the load on the machine.
* `status/A_run.log`, `status/B_run.log`: the run script's output. `status/A_tridyn.log`, `status/B_tridyn.log`: the
  end of the running stage's TRIDYN log. `status/driver.log`: what `reruns.py` did.
* `results/dyn_local_A.tar.gz`, `results/dyn_local_B.tar.gz`: each run's folder (inputs, logs, profiles and
  outputs), pushed when the run ends.

`run_dynamic_validation.py` is a copy of `analysis/enrichment/dynamic_model/cluster/run_dynamic_validation.py` in
PhD-Thesis, where `--schedule local`, `--sbe` and `--angle` were added on 22 December 2026.
