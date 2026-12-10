# Hybrid MPI + OpenMP Parallel Simulation of Two-Dimensional Heat Diffusion

CS 3006 Parallel and Distributed Computing, Fall 2026, semester project.

The same two-dimensional heat-diffusion stencil is solved four ways: sequential,
OpenMP, MPI, and hybrid MPI + OpenMP. All four call one shared kernel, so their
output is bit-for-bit identical, and `make verify` checks that exactly.

## Commands

Requires gcc and Open MPI (`sudo apt install -y libopenmpi-dev openmpi-bin`).
Run everything from the project root.

| command | what it does | what you get |
|---|---|---|
| `make` | builds the four solvers and the compare tool | `bin/` |
| `make verify` | runs 19 checks: each parallel run against the sequential run, byte for byte | PASS/FAIL lines on screen; exit status 0 if all pass |
| `make demo` | runs all four versions on the 2048² grid, 500 steps | times and convergence values on screen |
| `make bench` | runs the timing sweeps, then the analysis | in `results/i5-13G/`: `timings.csv` (every run), `machine.txt` (this machine's specification), `analysis.md` (tables), two figures |
| `make analyse` | rebuilds the tables and figures from the existing CSV, without measuring | the same outputs as `make bench` |
| `make report` | compiles the report with Typst | `report/PDC-Project-Report.pdf` |
| `bash scripts/machine.sh` | prints this machine's CPU, memory, OS, compiler, MPI, governor and load | text on screen; quote this block with any timing |
| `make clean` | removes `bin/` and `out/` | nothing measured is touched |

`make bench` refuses to run on a busy machine. Check first with
`bash scripts/machine.sh`, and close other applications. `FORCE=1 make bench`
overrides the check, but the numbers are then not usable for the report.

`make bench` runs two sweeps, and you can run either alone:

- `bash scripts/bench.sh grid`: every version at every thread and process count,
  on `config/default.conf`. Use `CFG=config/bench.conf` for the 4096² grid.
- `bash scripts/bench.sh size`: the problem-size sweep, 256² to 2048².

Each sweep repeats every run `REPS` times (default 3). The analysis keeps the
best time of the repeats.

Each machine has its own folder, `results/<machine>/`, so runs from different
machines are never mixed. The machine's name is set with `MACHINE` (default
`i5-13G`). Use `make bench RUN_DIR=results/somewhere` to choose another folder.
Every number in the report comes from `results/i5-13G/`.

### Running one version by hand

```bash
./bin/heat_seq   --config config/default.conf
OMP_NUM_THREADS=8 ./bin/heat_omp --config config/default.conf
mpirun -np 4 ./bin/heat_mpi --config config/default.conf
OMP_NUM_THREADS=4 mpirun -np 2 ./bin/heat_hybrid --config config/default.conf
```

Every solver takes the same flags:

| flag | meaning |
|---|---|
| `--config FILE` | read settings from FILE |
| `--dump FILE` | write the final field as raw doubles (used by `make verify`) |
| `--csv FILE` | append one timing row to FILE |
| `key=value` | override one setting, for example `nx=512 steps=100` |

### Heatmap images

```bash
./bin/heat_seq --config config/movie.conf    # writes out/frames/*.ppm
python3 tools/ppm2png.py --gif out/frames/*.ppm
```

## Settings

`config/*.conf` holds `key = value` lines, and `#` starts a comment.

| file | grid | memory for two grids | used for |
|---|---|---|---|
| `small.conf` | 256² | 1 MiB | `make verify` |
| `default.conf` | 2048² | 64 MiB | `make demo`, the main measurements |
| `bench.conf` | 4096² | 256 MiB | optional larger grid for `bench.sh` |
| `huge.conf` | 8192² | 1 GiB | the size named in the proposal |
| `movie.conf` | 512² | 4 MiB | heatmap frames |

Heat sources are rectangles: `source = x0 y0 x1 y1 temperature`.

## Layout

```
src/            the solvers and the shared kernel (heat.h)
config/         settings files
scripts/        verify.sh, bench.sh, machine.sh
tools/          compare.c, analyse.py, ppm2png.py, make_diagram.py
results/        measured data, one folder per machine: results/i5-13G/ holds
                timings.csv (every run), machine.txt, analysis.md and the figures
figures/plots/  the figures the report uses
report/         report.typ (source) and PDC-Project-Report.pdf
docs/           design.md (why the code is written this way), proposal.pdf
out/            scratch output from runs (git-ignored)
bin/            compiled programs (git-ignored)
```

`make clean` never deletes measured data. Only `make distclean` does.
