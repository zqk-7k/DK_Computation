# Instructions for the agent that runs this package

You are on the login node of a computing cluster. This directory is a self-contained calculation package. Your job is to run all of it with the quantum-chemistry program ORCA, look after it until it is finished, and hand back the `results/` directory. The chemistry has been decided and checked by the authors; you never write ORCA inputs yourself.

Read this file to the end before doing anything. `README_CN.md` says the same for the human owner, in Chinese; `METHODS.md` explains why each calculation is done.

Work inside this directory. If its path contains spaces or characters other than plain ASCII (the folder is called `氢自由基` in the repository it is distributed from), copy the whole directory to a plain path first, for example `cp -r 氢自由基 ~/hat_scale`, and work there: some MPI installations and schedulers do not cope with such paths.

The run takes days and your session will not last that long. Keep the state on disk, not in your memory: after every action append one line to `work/AGENT_LOG.md` (date, what you did, job numbers). When you start or resume, read that file and run `bash bin/status.sh` first.

## What is computed

292 reactions of the type X + H -> products ("which molecule can take a single hydrogen atom, and at what electrode potential"), for a manuscript on hydrogen-atom transfer from cathodes. This needs 489 main species (up to 20 non-hydrogen atoms) and 431 derived species (the same molecules with one electron more or one electron less). For every species a fixed sequence of ORCA jobs is run by `bin/run_species.sh`.

## Rules

1. Edit only `config.sh` and, if the scheduler demands other header lines, the header part of `bin/submit_all.sh`. Do not edit `species.tsv`, `reactions.tsv`, `epr_groups.tsv`, `epr_reference.tsv`, the files in `xyz/`, or the ORCA keywords in `bin/run_species.sh`. The results have to be comparable with calculations already done elsewhere with exactly these settings.
2. Never delete `work/`. Finished steps are skipped on a restart, so nothing has to be repeated.
3. Do not skip a species silently. If something cannot be computed, leave it marked as failed and describe it in `results/DEVIATIONS.md` (species, step, the error message, what you tried).
4. If you had to depart from these instructions in any way (another ORCA version than expected, changed header lines, a job with other resources for some species), write that into `results/DEVIATIONS.md` too. An empty file is fine; a missing record is not.
5. Ask the human only when you are blocked by something you cannot find out yourself: no ORCA installation and no permission to install one, an account or partition name that the scheduler demands and that is not discoverable, a quota that stops the run, or the decision before pass 3 (see step 4).
6. Do not run heavy calculations on the login node. `bin/check_env.sh` runs ORCA for a few seconds only; everything else goes through the scheduler.
7. Run `bash bin/status.sh retry` without a species name only when no job of this package is running or queued.

## Step by step

### 1. Look at the machine

```
bash bin/check_env.sh
```

It prints the scheduler it found, the partitions with their time limits, cores and memory per node, ORCA modules, and it runs two tiny ORCA jobs. Both must say `OK`.

If ORCA is not found: look for it (`module avail`, `module spider orca`, `ls /opt /apps /share/apps 2>/dev/null | grep -i orca`, `find / -maxdepth 4 -name orca -type f 2>/dev/null`). The package was written and tested with ORCA 6.1.1; use ORCA 6 if there is one. ORCA 5.0.3 or 5.0.4 should work but is untested and computes the frequencies numerically, which costs much more; record it in `results/DEVIATIONS.md` if you have to use it. ORCA must be called with its full path and needs the OpenMPI version it was built with (`module load` both). If there is no ORCA, ask the human: it is free for academic use, but the download needs their account.

If the parallel test fails while the serial one works, the OpenMPI in the environment does not match ORCA. Load the matching module in `setup_env` in `config.sh`. On a cluster that does not allow MPI programs on the login node, the parallel test fails there for that reason alone; then the self-test of step 3 decides, and every job repeats this test itself before it touches a species.

### 2. Fill in `config.sh`

- `setup_env`: the `module load` lines that make ORCA and its OpenMPI available inside a batch job. If `module` is unknown inside batch jobs, put `source /etc/profile` (or the modules init file of the site) in front.
- `ORCA`: full path of the `orca` program, or leave empty if `which orca` finds it after `setup_env`.
- `NPROCS` and `MEM_GB`: cores and memory of one job; one node or part of one node, never more than one node. Memory matters more than cores. The open-shell coupled-cluster step needs 6 to 16 GB per process, and when the job has less, the script uses fewer processes than the job has cores, which wastes what you are billed for. Choose the partition with the most memory per core, and aim at 8 GB per core or more for passes 2 and 3 (for example 16 cores with 128 GB). With 4 GB per core the run still works, but costs up to twice as much.
- `WALLTIME`: the longest the partition allows, up to 72 hours.
- `PARTITION`, `ACCOUNT`: as the cluster requires. Leave empty if not needed.
- `USE_MEM_DIRECTIVE=0` if the scheduler rejects a memory request.
- `SCRATCH`: where ORCA puts its temporary files. Empty means inside `work/` on the shared file system, which always works. The largest coupled-cluster steps (pass 3) are expected to write 20 to 100 GB each while they run (an estimate, not measured: look at the first ones with `du -sh work/<species>`), and everything is deleted when the step ends. Find out the quota of the file system that holds this directory (`quota -s`, `lfs quota -h`, or the site's tool). If it is smaller than about 100 GB times the number of jobs you run at once, or the shared file system is slow, set `SCRATCH` to a disk of the compute node: `SCRATCH="$TMPDIR"` if the scheduler gives every job its own directory, otherwise `/tmp` or the site's local scratch. Make sure it is a real disk with enough room and not memory: every job writes its free space into `work/progress.log` when it starts, so the self-test shows it. If you run fewer jobs at once instead, that works too.
- Leave `ORDER=large_first` and `VALIDATE_MAX_HEAVY=3` as they are. `LEVEL` and `MAX_HEAVY` are changed between the passes of step 4.

Look at the job script before anything is submitted:

```
bash bin/submit_all.sh 1 show
```

If the cluster needs other header lines (a QOS, a different way to ask for cores or memory), change the header part of `bin/submit_all.sh` and record the change.

### 3. Self-test (one job, 40 to 80 minutes)

```
bash bin/selftest.sh start      # submits one job that computes 9 small species through every kind of step
bash bin/status.sh              # repeat until it prints ALL SPECIES FINISHED
bash bin/selftest.sh check      # compares with reference values, prints PASS or FAIL for each
bash bin/selftest.sh finish     # removes the restriction to the 9 species
```

Go on only when the check ends with `SELF-TEST PASSED`. With an ORCA version other than 6.1, a FAIL by less than 0.5 kcal/mol, 0.03 V or 0.0005 hartree is acceptable; record it. Anything larger means that the installation or the environment is wrong: read the `.out` file of the step concerned in `work/<species>/`.

### 4. The run, in three passes

Each pass is: set two values in `config.sh`, submit, look after the jobs (step 5), and when `bash bin/status.sh` prints `ALL SPECIES FINISHED` or only recorded failures are left, go to the next pass. Finished steps are never repeated, so the passes build on each other.

| Pass | `LEVEL` | `MAX_HEAVY` | What it gives | Rough cost |
|---|---|---|---|---|
| 1 | `dft` | `99` | every number at the density-functional level, all EPR data, all stepwise corners | 3,000 to 6,000 core-hours |
| 2 | `full` | `12` | coupled-cluster values for the 430 main species with up to 12 non-hydrogen atoms | 3,000 to 6,000 core-hours |
| 3 | `full` | `99` | the same for the 59 largest species | 5,000 to 15,000 core-hours (one to three times pass 2) |

```
bash bin/submit_all.sh 10
```

submits 10 identical jobs. Each job is a worker that takes species nobody has taken yet, the largest first, until none is left for it. More jobs finish sooner and cost the same in total; use as many as the queue policy allows, 10 to 30 is sensible.

After pass 1, run `bash bin/analyze.sh` and `bash bin/collect.sh`, copy `results/` to `results_dft/`, and tell the human that a complete preliminary data set exists. Then go on without waiting for an answer.

Before pass 3, find out what passes 1 and 2 were billed (`sacct`, `sreport` or the accounting tool of the site; `results/versions.txt` gives the core-hours the ORCA steps themselves used, which is the lower limit). If the remaining allocation is known and clearly enough for three times the cost of pass 2, go on. If it is not, report the numbers to the human and wait for the decision. Use the partition with the most memory per core for pass 3.

The cost figures are extrapolated from timings on a desktop computer and can be off by a factor of two. The whole run is expected to be billed 10,000 to 30,000 core-hours; the lower end needs 8 GB of memory per core or more.

### 5. Look after the jobs

```
bash bin/status.sh
```

Check a few times a day. The line it prints means: `finished` done at the current level; `running` a living job is computing them; `interrupted` their job ended while they were running; `failed` see below; `waiting` not started yet.

What the package does by itself, so that you do not have to:

- A job that reaches the wall time is simply gone. Nothing has to be cleaned up. Submit the same number of jobs again; after 20 minutes without a sign of life from the old job, a new job takes each interrupted species over and continues with the steps that are not finished. An interrupted geometry optimization continues from its last geometry.
- A step that ran out of memory is repeated with half the processes, so with twice the memory for each.
- A coupled-cluster step that had used 80 % of the wall time when its job ended is not started again. The species is then computed with the looser NormalPNO setting and flagged in the results. This is intended.
- Jobs end by themselves when nothing is left for them. A job does not wait for species that other living jobs are computing, so the number of running jobs goes down towards the end of a pass. That is normal.

What you do:

- When all jobs have ended and `status.sh` still shows species that are interrupted or waiting, submit again.
- Act on failed species according to the table. `status.sh` prints the reason; it is also in `work/<species>/FAILED`.

| What `status.sh` or the `.out` file shows | What to do |
|---|---|
| `... does not fit into the wall time of one job` | At the end of the pass, when the other jobs have ended, give that species its own job with more of what is short: `bash bin/status.sh retry <species>`, then for example `HAT_ONLY="<species>" HAT_MEM_GB=192 HAT_WALLTIME=72:00:00 HAT_PARTITION=<partition> bash bin/submit_all.sh 1`. If nothing more is available on the cluster, leave it failed and record it |
| `the job ended 4 times while the step ... was running` | Look at the scheduler's record of those jobs (`sacct -j`, job log files in `work/`). Usually the whole job was killed for exceeding its memory: raise `MEM_GB` or lower `NPROCS`, then `bash bin/status.sh retry <species>` and submit again |
| `Please increase MaxCore` or a memory error, in a step that failed for good | The job has too little memory even for one process: raise `MEM_GB`, then retry the species |
| `No space left on device`, `Disk quota exceeded`, or write errors in several species at once | The temporary files do not fit: set `SCRATCH` (step 2) or run fewer jobs at once; when no job is running, `bash bin/status.sh retry` and submit again |
| `SCF NOT CONVERGED` or an optimization that failed, in a species whose name ends in `__m` or `__p` | These are radical anions and cations that may not be stable; leave them failed and record them |
| The same in a main species | `bash bin/status.sh retry <species>` once and submit again; if it fails again, record it |
| Only the `_epr` step failed | Record it; the energies do not depend on this step |
| `ORCA DOES NOT RUN INSIDE THIS JOB` in `work/progress.log` or in a job log | The batch job does not see ORCA or its OpenMPI although `check_env.sh` was fine on the login node: fix `setup_env` (step 2) and submit again. No species was touched by that job |
| Anything else | Read the last 40 lines of the `.out` file; fix the environment if that is the cause; otherwise record it |

`bash bin/status.sh retry <species> ...` removes the failure mark of the named species and is safe at any time. `bash bin/status.sh retry` without a name clears all failure marks, the records of interrupted steps and all locks; use it only when no job of this package is running or queued (rule 7).

### 6. Collect and hand back

After pass 3, or when only recorded failures are left:

```
bash bin/analyze.sh          # tables and EPR patterns in results/
bash bin/collect.sh full     # adds raw_outputs.tar.gz and spin_density_cubes.tar.gz
```

Check `results/summary.txt`: the number of reactions with a coupled-cluster value should be 292 minus those that contain a failed species, and the mean deviation of the potentials from measured values should be about 0.1 V or less for neutral species. Larger deviations for reactions with ions and for the stepwise corners are expected. Look at the lines of `results/scale.tsv` and `results/square.tsv` that carry the flag `bonds_changed`: list them in `results/DEVIATIONS.md` so that the authors look at these structures.

Hand back the whole `results/` directory (about 0.5 to 1 GB) and keep `work/` on the cluster until the human says it can go.

Your final report to the human: how many species finished, the content of `results/DEVIATIONS.md` and of `results/summary.txt`, the ORCA version, and the core-hours billed.

## Files

| File | Content |
|---|---|
| `config.sh` | settings; the file to edit |
| `species.tsv` | every species: charge, multiplicity, size, class, starting conformers |
| `reactions.tsv` | every reaction with its literature reference values |
| `epr_groups.tsv`, `epr_reference.tsv` | which nuclei make up the EPR pattern of the radicals with an N-O group; measured couplings |
| `xyz/` | starting geometries, `<id>.c<k>.xyz` |
| `structures.pdf` | structural formulas of all reactions, for humans |
| `bin/run_species.sh` | all steps of one species |
| `bin/worker.sh`, `bin/submit_all.sh` | distribution of the species over jobs |
| `bin/status.sh`, `bin/collect.sh`, `bin/analyze.sh`, `bin/epr_spectra.sh` | progress and results |
| `bin/check_env.sh`, `bin/selftest.sh` | checks before the run |
| `work/` | created by the run: one directory per species, `progress.log`, job scripts and job logs |
| `results/` | created by the run: what goes back |
