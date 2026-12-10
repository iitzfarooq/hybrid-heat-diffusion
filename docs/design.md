# Design notes

Companion to `docs/proposal.pdf`. Records what was built, where each proposed
feature lives, and why the non-obvious decisions were made that way.

## Feature map

The proposal lists eight functional features. This is where each one lives.

| # | Feature | File | Status |
|---|---------|------|--------|
| 1 | Sequential solver | `src/heat_seq.c` | done |
| 2 | Configurable simulation | `src/config.c`, `config/*.conf` | done |
| 3 | OpenMP solver | `src/heat_omp.c` | done |
| 4 | MPI solver | `src/heat_mpi.c`, `src/decomp.h` | done |
| 5 | Hybrid solver | `src/heat_hybrid.c` | done |
| 6 | Global operations | `Bcast`/`Allreduce`/`Gatherv` in `heat_mpi.c` | done |
| 7 | Heatmap output | `src/output.c`, `tools/ppm2png.py` | done |
| 8 | Performance instrumentation | `src/timing.c`, `scripts/bench.sh`, `tools/analyse.py` | done |

Verification and the experiments are shared: `scripts/verify.sh` and
`tools/analyse.py`.

## One stencil, four versions

The single most useful decision in the project. `update_row()` is an inline
function in `src/heat.h`, and all four solvers call it for every interior row:

```c
static inline void update_row(const double *up, const double *cur,
                              const double *dn, double *out, int nx, double r);
```

Because every version performs the same additions in the same order within a
row, their outputs are bit-for-bit identical, not merely close. `scripts/verify.sh`
can therefore test with `memcmp` instead of a tolerance. A tolerance test has to
pick a threshold, and a threshold loose enough to pass rounding noise is also
loose enough to pass a real off-by-one in the halo exchange. Demanding exactness
removes that judgement call entirely.

What the versions differ in is only *who* walks which rows:

* sequential — one thread walks all of them
* OpenMP — `#pragma omp parallel for` divides them among threads
* MPI — each process owns a block and walks only its own
* hybrid — each process owns a block, and its threads divide that block

## Why the convergence measure is a maximum

The global measure is `max |T^(n+1) - T^n|`, not a sum or a norm.

Maximum is **exactly reproducible in floating point**: `max(max(a,b),c)` equals
`max(a,max(b,c))` bit for bit, whatever order the partial maxima arrive in. So
`reduction(max:d)` with 8 threads and `MPI_Allreduce(..., MPI_MAX, ...)` with 8
processes give the identical number as the sequential loop.

A sum would not. Floating-point addition is not associative, so a parallel sum
over the same values in a different order gives a slightly different answer, and
the versions would appear to disagree when nothing is actually wrong. That makes
the one number a reader checks first untrustworthy. The maximum avoids the whole
problem, and for a diffusion problem it is the more useful measure anyway — it
answers "has anything anywhere stopped changing".

## Why the measure is a separate pass

An earlier version computed the per-row maximum inside `update_row`, which
looked efficient — the values were already in registers. It was wrong.

Heat sources are held at a fixed temperature, so after the stencil sweep they are
overwritten by `grid_apply_sources()`. The stencil had already recorded the
change it *tried* to make to those cells, which is then discarded. That change
never shrinks, because the source is permanently hotter than its surroundings, so
the reported "max change" sat at a large constant instead of decaying:

```
before:  step 100  2.27e-01 ... step 500  5.39e+00    (never settles)
after:   step 100  2.27e-01 ... step 500  3.66e-02    (decays, correct)
```

The fix was to measure in a separate pass, after the sources are re-imposed.
Two incidental benefits: the branch leaves the hot stencil loop, and since the
pass only runs on reporting steps it is nearly free. On i5-13G the kernel
went from 558 to 1003 MLUP/s.

## Decomposition

Rows, not tiles. Rank *r* owns a block of consecutive rows; leftover rows go one
each to the first `ny % p` ranks, so no rank is more than one row behind another
(`src/decomp.h`).

Rows beat a 2-D tiling here for two reasons. A row is contiguous in memory, so a
halo is one `MPI_Send` of `nx` doubles with no derived datatype and no packing;
a column halo would be strided. And the project's grids are square and large, so
the surface-to-volume ratio is already good — 8192 columns exchanged against
1024 rows owned at 8 processes is 0.1% of the data per step. A 2-D decomposition
wins only once the process count is high enough for the row blocks to get thin,
which is past what an 8-core machine can show.

## Why the halo exchange cannot deadlock

The proposal requires that "processes cannot wait on each other indefinitely".
Each process posts **both receives and both sends before it waits on any of
them**:

```c
MPI_Irecv(... up ...);  MPI_Irecv(... down ...);
MPI_Isend(... up ...);  MPI_Isend(... down ...);
MPI_Waitall(4, req, MPI_STATUSES_IGNORE);
```

A matching receive is therefore already posted everywhere before any send needs
to make progress, so no send can block on an unprepared partner. The naive
alternative — every rank sends up, then receives from below — deadlocks for
large messages, because every rank is sitting in a blocking send that the
runtime cannot buffer and nobody has posted a receive.

`MPI_PROC_NULL` handles the two ends of the grid. Rank 0 has no neighbour above,
so its upward send and receive become no-ops and the code needs no special case.
Rank 0's upper ghost row is never read either, because rank 0 never updates
global row 0 — that is a fixed boundary row.

Tags matter: the upward send uses tag 1 and the upward receive tag 0, mirrored
on the other side, so a rank cannot match its own neighbour's wrong message when
two exchanges are in flight.

## Collective operations (Feature 6)

| operation | purpose |
|---|---|
| `MPI_Bcast` | rank 0 reads the config file; every rank gets a copy |
| `MPI_Allreduce(MPI_MAX)` | combine per-rank maximum change into the global one |
| `MPI_Gatherv` | collect the blocks onto rank 0 for images and the final dump |
| `MPI_Reduce(MPI_MAX)` | report the slowest rank's time — the run is only over when all are |

`Gatherv` rather than `Gather` because the blocks are not all the same size when
`ny` does not divide evenly. The counts and displacements are built once at
start-up from the same `decomp()` every rank uses, so they cannot drift out of
step with the actual ownership.

The config broadcast is a byte-wise `MPI_Bcast` of the struct. That is valid
because `Config` is a plain struct of `int`, `double` and `char` arrays with no
pointers, and every rank runs the same binary on the same architecture. On a
heterogeneous cluster it would need a proper derived datatype.

## Timing

`MPI_Wtime` for the MPI versions, `clock_gettime(CLOCK_MONOTONIC)` elsewhere.
Computation and communication are timed separately, and the reported figure is
the **maximum across ranks**, not rank 0's — the run finishes when the slowest
rank finishes.

A `MPI_Barrier` before the timer start keeps process start-up skew out of the
measurement.

Each configuration is run several times and `analyse.py` takes the **best**
time. A slow run is measuring the operating system, the page cache or another
process; the fastest run is the closest estimate of what the solver actually
costs. The variation between repeats is itself worth reporting as the noise
floor.

## Memory

Two grids of `nx * ny` doubles, allocated 64-byte aligned (one cache line) so a
row start never shares a line with the previous row's tail.

| grid | one grid | two grids | plus rank 0's gather |
|---|---|---|---|
| 2048² | 32 MiB | 64 MiB | +32 MiB |
| 4096² | 128 MiB | 256 MiB | +128 MiB |
| 8192² | 512 MiB | **1 GiB** | +512 MiB |

The proposal's 8192² is in `config/huge.conf`, kept separate from `bench.conf`
deliberately: on a machine with 8 GiB of memory and other applications open it is
the run that swaps.

## What limits the speedup

Each cell update does 7 floating-point operations: three additions to sum the
four neighbours, one subtraction of 4·T, one multiplication by 4, one by r, and
one addition of T. It reads and writes doubles of 8 bytes. With two grids far
larger than the caches, a write allocates a cache line, so each update moves
about 24 bytes: 8 read for the new value, 8 written, and 8 read to allocate the
line. Without write-allocate traffic the figure is 16 bytes. The arithmetic
intensity is therefore 7/24 ≈ 0.29 to 7/16 ≈ 0.44 flops per byte. That is far
below the machine balance, so the kernel is **memory-bandwidth bound**, not
compute bound. Speedup saturates once the threads together saturate the memory
controller, typically well before the core count, and hyper-threaded logical
cores add little because they share the same load/store path.

At 2 threads on the 2048² grid the run does 2.097·10⁹ updates in 2.58 s, which is
812 MLUP/s. At 24 bytes per update that is about 19.5 GB/s of traffic, and at 8
threads the rate falls to 407 MLUP/s, about 9.8 GB/s. The bandwidth figure is an
estimate from the 24-byte model, not a measurement.

This is the expected shape of the result and the thing the analysis has to
explain, rather than an unexplained disappointment. Amdahl's law accounts for
part of it (the serial fraction is small here — set-up and the final gather) and
the bandwidth ceiling accounts for the rest. The Karp–Flatt metric in
`analyse.py` separates them: a serial fraction *e* that stays constant as *p*
grows indicates a genuinely serial section, while an *e* that grows with *p*
indicates overhead — which is what a bandwidth-limited kernel produces.
