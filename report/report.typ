#set document(title: "Hybrid MPI + OpenMP Parallel Simulation of Two-Dimensional Heat Diffusion")
#set page(paper: "a4", margin: (x: 2.2cm, y: 2.2cm), numbering: "1")
#set text(size: 10.5pt)
#set par(justify: true, leading: 0.65em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => {
  v(0.6em)
  it
  v(0.2em)
}
#show link: set text(fill: rgb("#1f4e79"))
#show raw.where(block: true): set text(size: 8.5pt)
#set figure(gap: 0.6em)
#show figure.caption: set text(size: 9pt)

// ----- title block -------------------------------------------------------

#align(center)[
  #text(size: 17pt, weight: "bold")[
    Hybrid MPI + OpenMP Parallel Simulation \ of Two-Dimensional Heat Diffusion
  ]
  #v(0.7em)
  CS 3006 Parallel and Distributed Computing · Fall 2026 · Semester project
  #v(0.7em)
  Team: Izaan Shaikh (23K-0839) · Shahnoor Ahmed (23I-0543) · Muhammad Farooq (23K-0554)
]

#v(0.6em)

#block(inset: (x: 0.2cm), stroke: (left: 2pt + rgb("#1f4e79")))[
  *Abstract.* We built a two-dimensional heat-diffusion solver in four versions
  that share one stencil kernel: sequential, OpenMP, MPI, and hybrid MPI+OpenMP.
  All four perform identical arithmetic in the same order, so their outputs agree
  bit for bit, and all 19 verification checks pass. We measured speedup, efficiency
  and communication cost on one machine, an Intel Core i5-1335U with 10 cores and
  12 threads. On a 2048×2048 grid over 500 steps, the best parallel configuration
  is only 1.15× faster than the sequential run, and throughput barely rises beyond
  one thread. The implied memory traffic stays between 19 and 21 GB/s for every
  thread count, which points to a memory-bandwidth limit. MPI communication reaches
  61% of run time at eight processes without changing the total. The measurements
  are noisy: for the 2048² runs, the median run-to-run spread is 10% and the worst is 27%, and the report
  says where that limits the conclusions.
]

// ----- 1 -----------------------------------------------------------------

= Introduction

Stencil computations update every point of a large grid from its neighbours.
They are simple to state and expensive to run, because the cost grows with both
the grid size and the number of time steps [1]. Heat diffusion is a representative
example. Its update is regular and its data dependencies are local, so it is a
good test of how parallel programming models scale.

The project had three goals, taken from the proposal:

+ Build a correct sequential solver and use it as the reference for everything
  else.
+ Parallelise the solver with OpenMP (shared memory), with MPI (distributed
  memory), and with a hybrid of the two, and show that each version gives the
  same answer.
+ Measure execution time, speedup and efficiency, and explain the results with
  Amdahl's law and the memory-bandwidth limits that constrain stencil codes
  [2, 3, 6, 7].

The scope is a software simulation written in C. Physical sensors,
three-dimensional grids, GPU acceleration and validation against a real material
are outside it.

= The numerical model

Each interior cell $T_(i,j)$ is updated from its own value and its four
neighbours, using the explicit five-point finite-difference stencil [4]:

$ T_(i,j)^(n+1) = T_(i,j)^n + r (T_(i+1,j)^n + T_(i-1,j)^n + T_(i,j+1)^n + T_(i,j-1)^n - 4 T_(i,j)^n) $

The coefficient $r$ combines the diffusivity, the time step and the cell size.
The scheme is stable only for $0 < r <= 1/4$, and the configuration checker
rejects values outside that range. Two grids are kept and swapped after every
step, so every cell at step $n+1$ depends only on step $n$. That independence is
what the parallel versions exploit.

The outer edge is held at a fixed temperature (Dirichlet boundary). Rectangular
heat sources are held at a fixed high temperature and re-imposed after every
sweep. @fig-evolution shows the field evolving from three sources.

#figure(
  image("../figures/plots/evolution.png", width: 100%),
  caption: [Snapshots of a 512×512 run with three rectangular heat sources, at
  four successive times. Heat spreads outward from each source.],
) <fig-evolution>

The convergence measure is the largest change in any interior cell over one
step:

$ D^n = max_(i,j) |T_(i,j)^(n+1) - T_(i,j)^n| $

It is computed on steps that are reported and at the end of the run. It is
measured after the sources are re-imposed (@sec-measure).

= System design

== One kernel, four solvers <sec-kernel>

All four solvers call one function, `update_row()` in `src/heat.h`, for every
interior row. Each version differs only in which rows each thread or process
walks:

- *Sequential:* one thread walks all rows.
- *OpenMP:* a `parallel for` divides the rows among threads in shared memory.
- *MPI:* each process owns a block of rows and walks only its own.
- *Hybrid:* each process owns a block, and OpenMP threads divide that block.

Because every version does the same additions in the same order within a row,
the outputs are bit-for-bit identical. The verification can therefore use an
exact byte comparison rather than a tolerance. A tolerance loose enough to pass
rounding noise would also pass a real off-by-one error in the halo exchange.

== Decomposition

The grid is split into blocks of consecutive rows, one block per MPI process.
Rows are used rather than rectangular tiles because a row is contiguous in
memory, so a halo exchange is a single message of `nx` doubles with no packing.
With $p$ processes and $n_y$ rows, process $r$ owns

```
rows(r) = floor(n_y / p) + [ r < n_y mod p ]
row0(r) = r * floor(n_y / p) + min(r, n_y mod p)
```

so the leftover rows go one each to the first processes. No process has more than
one row more than another. For example, with $n_y = 2048$ and $p = 3$:
$floor(2048/3) = 682$ and $2048 mod 3 = 2$, so the three processes own 683, 683
and 682 rows, starting at rows 0, 683 and 1366. Together they own $683 + 683 + 682 = 2048$
rows. @fig-decomp shows the layout.

#figure(
  image("../figures/plots/decomposition.png", width: 90%),
  caption: [Row-wise decomposition. Each MPI rank owns a block of rows and keeps a
  ghost row above and below, refreshed from its neighbours before every step.
  Inside a rank, OpenMP threads share the owned rows.],
) <fig-decomp>

== Halo exchange and deadlock avoidance

Each process keeps one ghost row above and below its block. Before every step it
sends its first and last owned rows to its neighbours and receives their rows
into its ghost rows. The exchange posts both receives and both sends with
non-blocking calls, then waits for all four:

```c
MPI_Irecv(cur,                    nx, MPI_DOUBLE, up,   0, comm, &req[0]);
MPI_Irecv(cur + (nrows+1) * nx,   nx, MPI_DOUBLE, down, 1, comm, &req[1]);
MPI_Isend(cur + nx,               nx, MPI_DOUBLE, up,   1, comm, &req[2]);
MPI_Isend(cur + nrows * nx,       nx, MPI_DOUBLE, down, 0, comm, &req[3]);
MPI_Waitall(4, req, MPI_STATUSES_IGNORE);
```

Every process has its receives posted before any send has to complete, so no
process can block indefinitely on a send that its partner never receives. The
naive order, where every rank sends up and then receives from below, can
deadlock for large messages. The first and last ranks use `MPI_PROC_NULL` for the
missing neighbour, which makes that half of the exchange a no-op. The tags are
mirrored (upward send uses tag 1 and upward receive tag 0), so a rank cannot
match the wrong message. The non-blocking pattern follows the standard practice
for halo exchange [5].

== Collective operations

The solver uses four collectives. `MPI_Bcast` distributes the configuration once
at start-up. `MPI_Allreduce` with `MPI_MAX` combines the local convergence
measures into the global one on reported steps. `MPI_Gatherv` collects the blocks
onto rank 0 for output. `Gatherv` is used rather than `Gather` because the blocks
differ in size when $n_y$ is not divisible by $p$. `MPI_Reduce` with `MPI_MAX`
reports the slowest rank's time, because the run is finished only when every rank
is.

== Why the convergence measure is a maximum, and why it is measured separately <sec-measure>

*Maximum, not sum.* The maximum is exactly reproducible in floating point,
whatever order the partial results are combined in. So `reduction(max:)` with
eight threads and `MPI_MAX` with eight processes give the same number as the
sequential loop. A sum would not, because floating-point addition is not
associative, and the versions would appear to disagree when they do not.

*Separate pass.* An early version computed the measure inside the stencil loop.
This was wrong. Heat sources are overwritten by `grid_apply_sources()` after the
sweep, so the stencil recorded a change that was then thrown away. That change
never shrinks, because the source stays hotter than its surroundings. The
reported value therefore stayed at a large constant instead of decaying:

```
before:  step 100  2.27e-01 ... step 500  5.39e+00   (never settles)
after:   step 100  2.27e-01 ... step 500  3.66e-02   (decays, correct)
```

Measuring in a separate pass, after the sources are re-imposed, fixed this. It
also removed a branch from the hot loop, which made the kernel about 1.7× faster.

== Configuration, output and instrumentation

Grid size, step count, the stability coefficient, boundary and initial
temperatures, heat sources, and output settings are read from `config/*.conf` and
can be overridden on the command line (`key=value`). Every solver takes the same
command line. Solvers write PPM heatmaps and optional raw dumps. Each run appends
one timing row to a CSV file, with total, computation and communication time,
the convergence measure, and the cell-update rate in million cell-updates per
second (MLUP/s).

= Verification <sec-verification>

== Method

Verification compares the raw dump of each parallel run with the sequential dump,
byte for byte. The test grid is 256×256 for 500 steps (`config/small.conf`). The
process counts include 3, 5 and 7, which do not divide 256 evenly, so they
exercise the leftover-row path. The hybrid runs use several splits of the eight
cores. The suite has 19 checks: four OpenMP thread counts, three OpenMP schedules,
seven MPI process counts, and five hybrid splits.

== Results

All 19 checks pass on i5-13G (@sec-machines). On the
2048² grid, the sequential, OpenMP, MPI and hybrid versions also report the same
final convergence measure, `4.839310e-02`, in every demonstration run.

The verification script has been corrected. In its original version, a run that
crashed could be scored against a dump left by an earlier run, and it reported
PASS. The check now deletes each dump before its run. A check passes only if the
run exits with status 0, writes a new dump, and the dump matches the reference.
To test the fix, `mpirun` was replaced by a stub that always fails. The corrected
suite then reports 12 failures (7 MPI, 5 hybrid) and exits with status 1.

== Example output

The output of `make verify` on i5-13G, run on 2026-12-01 with
the current scripts, is shown below. Each line is one check. The suite runs the
sequential solver once and then compares every other run with its output.

```
Verification against the sequential solver, grid from config/small.conf

OpenMP, thread counts
  PASS  1 thread(s)
  PASS  2 thread(s)
  PASS  4 thread(s)
  PASS  8 thread(s)
OpenMP, schedules (8 threads)
  PASS  schedule static
  PASS  schedule dynamic,8
  PASS  schedule guided
MPI, process counts
  PASS  1 process(es)
  PASS  2 process(es)
  PASS  3 process(es)
  PASS  4 process(es)
  PASS  5 process(es)
  PASS  7 process(es)
  PASS  8 process(es)
Hybrid, processes x threads
  PASS  1 process(es) x 8 thread(s)
  PASS  2 process(es) x 4 thread(s)
  PASS  4 process(es) x 2 thread(s)
  PASS  8 process(es) x 1 thread(s)
  PASS  3 process(es) x 3 thread(s)

19 passed, 0 failed, 0 skipped
```

= Experimental setup

== Machine <sec-machines>

All measurements in this report were made on one machine. Its specification was
recorded by `scripts/machine.sh` at the start of the sweep, and the same
script prints it for any machine.

#figure(
  table(
    columns: (auto, 1fr),
    align: (left, left),
    table.header([*Item*], [*Value*]),
    [Name], [i5-13G],
    [CPU], [Intel Core i5-1335U (13th generation)],
    [Cores and threads], [10 physical cores, 2 threads each, 12 logical CPUs (hybrid performance and efficiency cores)],
    [Cache], [L2 6.5 MiB (4 instances), L3 12 MiB (1 instance)],
    [Memory], [14.8 GiB total; 8.6 GiB available at the start of the sweep],
    [Operating system], [Ubuntu 26.04.1 LTS, kernel 7.0.0-44-generic],
    [Compiler], [gcc 15.2.0, `-O2 -march=native`],
    [MPI], [Open MPI 5.0.10],
    [CPU frequency governor], [`powersave`, so clock speed can change during a run],
    [Load at the start of the sweep], [2.41 (1 min) on 12 logical CPUs, below the limit of 25% of the CPUs],
  ),
  caption: [Hardware and software of i5-13G, as recorded at the
  start of the sweep (`results/i5-13G/machine.txt`).],
) <tab-machines>

== Measurement method

Each configuration is run several times, and the reported time is the best of
the repeats. A slow run mostly reflects other load on the machine, so the fastest
run is the closest estimate of what the code costs. The run-to-run spread is the
difference between the slowest and fastest repeats, divided by the fastest. It is
reported with each table. For the 2048² grid over 500 steps, the median
spread is 10%, and the worst is 27%. Differences smaller than the spread are not treated as results.

`scripts/bench.sh` runs the same load check as `scripts/machine.sh --check`
before it times anything, and it refuses to run on a busy machine. Its sweep
interleaves the configurations instead of running them back to back, so that any
drift in machine state affects all of them evenly.

== Metrics

The main metrics are:

$ S(p) = T_1 / T_p, quad E(p) = S(p) / p $

where $T_1$ is the best sequential time and $T_p$ is the time with $p$ threads or
processes. The serial fraction implied by a measured speedup is estimated with
the Karp–Flatt metric [2]:

$ e = (1/S(p) - 1/p) / (1 - 1/p) $

If $e$ stays roughly constant as $p$ grows, a fixed serial section limits the
speedup. If $e$ grows with $p$, the cost is overhead that increases with the
number of cores, such as communication or contention for memory.

== Worked calculations <sec-calc>

These calculations use the 2048² grid for 500 steps, with the sequential time
$T_1 = 2.6509$ s and the throughput figures from @tab-speedup.

- *Cell updates.* $2048 times 2048 times 500 = 2,097,152,000$ updates.
- *Update rate.* $2.097152 times 10^9 / (2.6509 "s") / 10^6 = 791.1$ MLUP/s.
- *Speedup with eight OpenMP threads.* $T_1 / T_8 = 2.6509 / 2.3596 = 1.123$,
  rounded to 1.12×.
- *Efficiency with eight threads.* $E(8) = 1.123 / 8 = 0.140$, so 14%.
- *Serial fraction.* $e = (1/1.123 - 1/8) / (1 - 1/8) = (0.890 - 0.125) / 0.875 = 0.87$.
- *Memory for two grids.* $2 times 8 "bytes" times 2048^2 = 67,108,864$ bytes,
  which is 64 MiB. For 8192², it is $2 times 8 times 8192^2 = 1,073,741,824$
  bytes, which is 1 GiB.
- *Halo size.* One row of 2048 doubles is $2048 times 8 = 16,384$ bytes, 16 KiB.
  Each process sends two rows and receives two rows per step. With eight
  processes, a block is $2048 / 8 = 256$ rows, so one halo row is $1/256$ of the
  block, about 0.4% of the data it owns.
- *Traffic and bandwidth.* Each update moves about 24 bytes (@sec-bandwidth). At one thread, $791 times 10^6 times 24 "bytes/s" = 19.0$ GB/s.
  At eight threads, $889 times 10^6 times 24 = 21.3$ GB/s.

Appendix B (@tab-calc) gives the same calculation for every configuration measured on
i5-13G.

The last two items show that the halo volume is small. The MPI communication
share, which reaches 61% at eight processes, is therefore not explained by the
bandwidth of the halo. It is more likely to come from the cost of each message and
from processes waiting for their neighbours. We did not separate these costs.

= Results

All timings in this section are from i5-13G described in
@sec-machines, on the 2048² grid for 500 steps unless stated otherwise.
Times are in seconds. Speedups are relative to the sequential run on the same
grid, and the best of three repeats is used.

== Speedup and efficiency <sec-results-speed>

The sequential baseline takes 2.65 s, which is 791 MLUP/s.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    table.header([*Version*], [*Cores*], [*Time (s)*], [*Speedup*], [*Efficiency*], [*Comm share*]),
    [Sequential], [1], [2.65], [1.00×], [100%], [–],
    [OpenMP], [1], [2.72], [0.98×], [98%], [–],
    [OpenMP], [2], [2.58], [1.03×], [51%], [–],
    [OpenMP], [4], [2.49], [1.07×], [27%], [–],
    [OpenMP], [6], [2.44], [1.09×], [18%], [–],
    [OpenMP], [8], [2.36], [1.12×], [14%], [–],
    [MPI], [2], [2.31], [1.15×], [57%], [1.4%],
    [MPI], [4], [2.43], [1.09×], [27%], [35.1%],
    [MPI], [6], [2.38], [1.11×], [19%], [53.8%],
    [MPI], [8], [2.39], [1.11×], [14%], [60.8%],
    [Hybrid, 1×8], [8], [2.39], [1.11×], [14%], [0.0%],
    [Hybrid, 2×4], [8], [2.38], [1.11×], [14%], [3.2%],
    [Hybrid, 4×2], [8], [2.40], [1.10×], [14%], [36.8%],
    [Hybrid, 8×1], [8], [2.38], [1.11×], [14%], [60.5%],
  ),
  caption: [Best times and speedups on the 2048² grid, 500 steps, on the
  i5-13G. The one-thread OpenMP run is 2% slower than the
  sequential run, which is within the noise for i5-13G.],
) <tab-speedup>

#figure(
  image("../results/i5-13G/scaling_2048x2048.png", width: 100%),
  caption: [Speedup and efficiency against the number of cores on the 2048² grid,
  i5-13G. The dashed line is ideal linear speedup.],
) <fig-scaling>

No version exceeds 1.15×. With eight cores or processes, every version gives
about the same time, between 2.36 s and 2.40 s, and the efficiency falls from
about 98% at one core to 14% at eight.

== Memory bandwidth limits the kernel <sec-bandwidth>

Each update moves about 24 bytes (@sec-calc). At one thread the sequential
run therefore moves 19.0 GB/s, and at eight OpenMP threads the traffic is 21.3 GB/s.
Going from one thread to eight adds about 12% of throughput, while the work per
thread falls eightfold. This is the pattern of a kernel that is limited by memory
bandwidth. The bandwidth figures are estimates from the 24-byte model, because
bandwidth was not measured directly with a STREAM benchmark or hardware counters.

The arithmetic intensity is what determines whether the kernel can be limited by
memory. Each cell update does seven floating-point operations: three additions for
the four neighbours, a subtraction, two multiplications (by 4 and by $r$), and an
addition. A write also allocates its cache line, so each update moves about 24
bytes: 8 read for the new value, 8 written, and 8 read to allocate the line. Without
that allocation the figure is 16 bytes. The arithmetic intensity is therefore
between $7/24 = 0.29$ and $7/16 = 0.44$ flops per byte, which is far below what
this kind of core can sustain, so the kernel is memory-bound [7].

The Karp–Flatt estimates do not separate overhead from a serial section on this
machine. For OpenMP, $e$ stays between 0.87 and 0.94 at every thread count, and it
does not grow steadily with the thread count. The reason is that
the speedup is close to one at every count, so the implied serial fraction is
close to one. The estimate says that almost none of the work speeds up, and it
does not say why.

== Communication cost of MPI

MPI and the hybrid runs spend more of their time communicating as the number of
processes rises, while the total time stays flat. The compute time falls from
2.66 s on one process to 2.17 s on eight, a 19% reduction. The communication time
rises from almost nothing to 1.45 s, and its share of run time rises from 0% to
61%.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    table.header([*Processes*], [*Total (s)*], [*Compute (s)*], [*Comm (s)*], [*Comm share*]),
    [1], [2.66], [2.66], [0.00], [0.0%],
    [2], [2.31], [2.30], [0.03], [1.4%],
    [4], [2.43], [2.40], [0.85], [35.1%],
    [6], [2.38], [2.30], [1.28], [53.8%],
    [8], [2.39], [2.17], [1.45], [60.8%],
  ),
  caption: [MPI time breakdown on the 2048² grid, i5-13G. Each
  process exchanges a fixed `nx` doubles per neighbour per step, while its share of
  the work shrinks as $1/p$.],
) <tab-mpi>

The halo volume is small (@sec-calc). The growing communication share
therefore reflects message and synchronisation costs, and processes waiting for
their neighbours, rather than the amount of data moved.

== Hybrid splits of eight cores

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    table.header([*Split*], [*Total (s)*], [*Comm (s)*], [*Comm share*], [*Speedup*]),
    [1 process × 8 threads], [2.39], [0.00], [0.0%], [1.11×],
    [2 processes × 4 threads], [2.38], [0.08], [3.2%], [1.11×],
    [4 processes × 2 threads], [2.40], [0.88], [36.8%], [1.10×],
    [8 processes × 1 thread], [2.38], [1.44], [60.5%], [1.11×],
  ),
  caption: [Hybrid splits of eight cores on the 2048² grid, i5-13G.
  The times differ by less than 1%, which is inside the run-to-run spread, so no
  split is faster than the others.],
) <tab-hybrid>

The communication share follows the number of processes, as in the MPI table,
but the total time is the same for every split. On i5-13G the choice of
split makes no measurable difference to speed. Whether it would matter on a
cluster, where processes on different nodes do not share memory, was not tested.

== OpenMP scheduling

#figure(
  table(
    columns: (auto, auto, auto),
    align: (left, right, right),
    table.header([*Schedule (8 threads)*], [*Time (s)*], [*Relative*]),
    [`dynamic,8`], [2.53], [1.00×],
    [`guided`], [2.53], [1.00×],
    [`static`], [2.70], [1.07×],
    [`static,1`], [3.65], [1.45×],
  ),
  caption: [OpenMP schedules on the 2048² grid, i5-13G. Every row costs
  the same work, so there is no load imbalance for a dynamic schedule to correct.],
) <tab-sched>

The first two schedules are indistinguishable, and `static` is within the noise.
The `static,1` result is far outside it. With a chunk size of one row, consecutive
rows go to different threads, so each thread's neighbouring rows are in another
thread's cache. The general rule is that the best schedule depends on whether the
cost per iteration is uniform. Here it is, so a dynamic schedule adds overhead
without benefit.

== Problem size

The sweep covers grids from 256² to 2048². The number of steps is scaled so that
each size does comparable total work. The sequential times were 0.13 s, 0.17 s,
0.24 s, 0.30 s and 2.65 s for 256², 512², 1024², 2048² (50 steps) and 2048² (500 steps).
Grids larger than 2048² were not measured on i5-13G.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    table.header([*Grid, steps*], [*Sequential (s)*], [*OpenMP 8 thr*], [*MPI 4 proc*], [*Hybrid 2×4*], [*Spread, median / worst*]),
    [256², 3000], [0.13], [0.78×], [1.76×], [0.65×], [20% / 107%],
    [512², 800], [0.17], [1.36×], [2.10×], [1.13×], [28% / 85%],
    [1024², 200], [0.24], [0.88×], [2.26×], [0.91×], [18% / 23%],
    [2048², 50], [0.30], [0.91×], [1.17×], [1.06×], [10% / 13%],
  ),
  caption: [Speedups at four grid sizes on i5-13G. The run-to-run
  spread is large for the small grids, so only the largest effects in this table
  should be read as results.],
) <tab-size>

#figure(
  image("../results/i5-13G/problem_size.png", width: 100%),
  caption: [Speedup and efficiency against grid size, i5-13G.],
) <fig-size>

The MPI speedups on the smaller grids, 1.76× at 256² and 2.10× at 512², are the
largest in the sweep. They are also the noisiest, with spreads of 20% and 28%.
The speedups of OpenMP and the hybrid split stay below 1.4× at every size.
OpenMP is slower than the sequential run at 256², 1024² and 2048² (50 steps), and
faster only at 512².
At 2048², the 50-step runs give 0.91× to 1.17× for these versions, while the
500-step runs in @sec-results-speed give 1.03× to 1.15×. The 50-step runs
include start-up costs that the longer runs spread out, so the two are not
directly comparable.

= Demonstration runs

The demonstration commands (`make demo`) run each version once on the 2048² grid
for 500 steps. They show the output that a reader sees, and the times are
indicative only, because each row is a single run:

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    table.header([*Version*], [*Time (s)*], [*Comm (s)*], [*MLUP/s*], [*Final max change*]),
    [Sequential], [2.84], [–], [738], [4.839310e-02],
    [OpenMP, 8 threads], [2.70], [–], [777], [4.839310e-02],
    [MPI, 4 processes], [2.72], [1.51], [771], [4.839310e-02],
    [Hybrid, 2×4], [2.37], [0.03], [887], [4.839310e-02],
  ),
  caption: [Single demonstration runs on i5-13G, 2026-12-01. The
  convergence measure agrees in all four versions.],
) <tab-demo>

A second demonstration run gave 1.45 s of communication for four MPI processes
and 0.03 s for the 2×4 hybrid. The MPI communication share is therefore
reproducible on i5-13G. Its cause is not established. Process placement and
the MPI transport are the likely candidates, but we have not tested either.

= Discussion

The four versions are correct. They produce bit-identical output for every thread
count, process count and hybrid split tested. Performance is the open question,
and on i5-13G the answer is clear: the kernel is limited by memory
bandwidth, and at 2048² every parallel configuration is within 15% of the
sequential run. The implied traffic rises by only about 12% from one thread to
eight, so extra cores cannot help much. This is the expected result for a stencil
that moves 24 bytes for every 7 flops, and it agrees with the stencil literature
[1, 7].

The communication results show the cost of distributing the grid. The row
decomposition divides the work, but compute time falls by only 19% from one to
eight processes, and each process adds a message exchange. On i5-13G the
extra communication is paid for by time that the compute phase would otherwise
spend waiting, so the total does not change. The hybrid splits confirm this: the
total time is the same for every split of the eight cores.

The sweep over grid sizes shows that the small grids, which fit in cache, are where
MPI helps most, but these are also the grids with the largest noise. The 2048² grid
is the only size at which the results are stable, and there the gains are small.

= Threats to validity

- *One machine.* Every measurement is on i5-13G. No other CPU was
  measured, so the results cannot be generalised beyond it.
- *Noise.* For the 2048² grid over 500 steps, the run-to-run spread is 10% at the
  median and 27% in the worst case. For the small grids the medians are 18–28%. Only effects
  larger than the spread are reported as results.
- *Power management.* The governor is `powersave`, so clock speed can change during a
  run. The load check passed at the start of the sweep.
- *Attribution.* The memory-bandwidth explanation is inferred, not measured. It rests
  on the 24-byte traffic model.
- *Hybrid cores.* The machine has performance and efficiency cores. We did not
  control which cores each thread or process ran on, so their effect on the results
  is unknown.
- *One node.* All measurements are on a single node. The hybrid model's main
  advantage is across nodes, and that is not tested.
- *Sizes.* The sweep stops at 2048². Larger grids, where the earlier analysis of
  bandwidth had its strongest evidence, were not measured on i5-13G.
- *Reconstructed data.* An earlier timing file, measured on a different machine, was
  removed. The git history records it. The results in this report come only from
  `results/i5-13G/`.

= Conclusion

The project delivers four solvers that produce identical results, and a test suite
that checks every version against the sequential reference. On i5-13G, the stencil is limited by memory bandwidth. Its parallel speedup is about
1.1× at 2048², and MPI communication reaches 61% of run time at eight processes
without changing the total. The results are reliable only for the larger effects
described above, and the report states where the noise makes finer comparisons
unreliable. The natural next steps are a repeat of the sweep with the governor set to
`performance` and with core placement fixed, and measurement on a multi-node cluster,
where the hybrid model's advantage can be tested.

// ----- references --------------------------------------------------------

#heading(numbering: none)[References]

#set par(justify: false)
#set text(size: 9pt)

+ K. Datta et al., "Stencil computation optimization and auto-tuning on
  state-of-the-art multicore architectures," in _Proc. ACM/IEEE Conference on
  Supercomputing (SC '08)_, 2008.
+ P. S. Pacheco and M. Malensek, _An Introduction to Parallel Programming_, 2nd
  ed. Morgan Kaufmann, 2022.
+ R. Rabenseifner, G. Hager and G. Jost, "Hybrid MPI/OpenMP parallel programming
  on clusters of multi-core SMP nodes," in _Proc. 17th Euromicro PDP_, 2009, pp.
  427–436.
+ R. J. LeVeque, _Finite Difference Methods for Ordinary and Partial Differential
  Equations_. SIAM, 2007.
+ W. Gropp, E. Lusk and A. Skjellum, _Using MPI_, 3rd ed. MIT Press, 2014.
+ G. M. Amdahl, "Validity of the single processor approach to achieving large scale
  computing capabilities," in _AFIPS Spring Joint Computer Conference_, 1967, pp.
  483–485. doi:10.1145/1465482.1465560.
+ S. Williams, A. Waterman and D. Patterson, "Roofline: an insightful visual
  performance model for multicore architectures," _Commun. ACM_, vol. 52, no. 4, pp.
  65–76, 2009. doi:10.1145/1498765.1498785.

// ----- appendix ----------------------------------------------------------

#pagebreak()
#heading(numbering: none)[Appendix A: commands and where their output goes]

Every result in this report comes from the commands below, run from the project
root on i5-13G.

#figure(
  table(
    columns: (auto, 1fr),
    align: (left, left),
    table.header([*Command*], [*Produces*]),
    [`make`], [`bin/`: the four solvers and `compare`],
    [`make verify`], [19 PASS/FAIL lines on screen (@sec-verification)],
    [`make demo`], [one run of each version on `config/default.conf`; heatmaps in `out/`],
    [`bash scripts/machine.sh`], [the machine block in @tab-machines],
    [`bash scripts/bench.sh grid`], [interleaved runs on `config/default.conf`, appended to `results/i5-13G/timings.csv`],
    [`bash scripts/bench.sh size`], [the problem-size runs, appended to the same file],
    [`make analyse`], [`results/i5-13G/analysis.md` and the two figures next to it],
    [`make report`], [`report/PDC-Project-Report.pdf`],
  ),
  caption: [Commands used for the results, and their outputs.],
)

#heading(numbering: none)[Appendix B: calculations for i5-13G]

Every value below is computed from the best of three repeats of each configuration
in `results/i5-13G/timings.csv`, on the 2048² grid for 500 steps. The sequential
time is $T_1 = 2.6509$ s, and the number of cell updates is $U = 2048 times 2048 times 500 = 2,097,152,000$.
For each row, with $T$ the best time, $C$ the communication time, and $p$ the
number of cores:

- *Communication share* $= C / T$.
- *Speedup* $S = T_1 / T$.
- *Efficiency* $E = S / p$.
- *Update rate* $= U / T$, in MLUP/s.
- *Traffic* $=$ update rate $times 24$ bytes, in GB/s (the 24-byte model of @sec-bandwidth).
- *Serial fraction* $e = (1/S - 1/p) / (1 - 1/p)$, for $p > 1$.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right, right, right, right),
    table.header([*Configuration*], [*Cores $p$*], [*$T$ (s)*], [*$C / T$*], [*$S$*], [*$E$*], [*MLUP/s*], [*GB/s*], [*$e$*]),
    [Sequential], [1], [2.6509], [0.0%], [1.000], [100.0%], [791.1], [19.0], [–],
    [OpenMP, 1 thread(s)], [1], [2.7175], [0.0%], [0.975], [97.5%], [771.7], [18.5], [–],
    [OpenMP, 2 thread(s)], [2], [2.5774], [0.0%], [1.029], [51.4%], [813.7], [19.5], [0.945],
    [OpenMP, 4 thread(s)], [4], [2.4861], [0.0%], [1.066], [26.7%], [843.6], [20.2], [0.917],
    [OpenMP, 6 thread(s)], [6], [2.4352], [0.0%], [1.089], [18.1%], [861.2], [20.7], [0.902],
    [OpenMP, 8 thread(s)], [8], [2.3596], [0.0%], [1.123], [14.0%], [888.8], [21.3], [0.874],
    [MPI, 1 process(es)], [1], [2.6639], [0.0%], [0.995], [99.5%], [787.3], [18.9], [–],
    [MPI, 2 process(es)], [2], [2.3095], [1.4%], [1.148], [57.4%], [908.0], [21.8], [0.742],
    [MPI, 4 process(es)], [4], [2.4320], [35.1%], [1.090], [27.3%], [862.3], [20.7], [0.890],
    [MPI, 6 process(es)], [6], [2.3828], [53.8%], [1.113], [18.5%], [880.1], [21.1], [0.879],
    [MPI, 8 process(es)], [8], [2.3866], [60.8%], [1.111], [13.9%], [878.7], [21.1], [0.886],
    [Hybrid, 1×8], [8], [2.3913], [0.0%], [1.109], [13.9%], [877.0], [21.0], [0.888],
    [Hybrid, 2×4], [8], [2.3849], [3.2%], [1.112], [13.9%], [879.3], [21.1], [0.885],
    [Hybrid, 4×2], [8], [2.4024], [36.8%], [1.103], [13.8%], [873.0], [21.0], [0.893],
    [Hybrid, 8×1], [8], [2.3822], [60.5%], [1.113], [13.9%], [880.4], [21.1], [0.884],
  ),
  caption: [All derived values for i5-13G on the 2048² grid, 500 steps. The
  same values are in `results/i5-13G/analysis.md`.],
) <tab-calc>
