/* heat_mpi.c - Feature 4: distributed-memory solver, and Feature 6: the
 * collective operations.
 *
 * The grid is split into blocks of consecutive rows, one block per process.
 * Each process allocates its own rows plus one ghost row above and one below,
 * and refreshes those ghost rows from its neighbours before every time step.
 *
 * Deadlock: every process posts both receives and both sends (MPI_Irecv /
 * MPI_Isend) before it waits on any of them, so no process is ever blocked
 * inside a send that its partner has not reached yet. Ranks at the top and
 * bottom of the grid use MPI_PROC_NULL for the missing neighbour, which turns
 * that half of the exchange into a no-op.
 *
 *   mpirun -np 4 ./heat_mpi --config config/small.conf --dump out/mpi.bin
 */
#include "heat.h"
#include "decomp.h"
#include <mpi.h>

/* Gather every rank's owned rows onto rank 0 as one contiguous grid. */
static void gather_grid(const double *local, int nrows, int nx, double *full,
                        const int *counts, const int *displs, MPI_Comm comm)
{
    MPI_Gatherv(local + (size_t)nx, nrows * nx, MPI_DOUBLE,
                full, counts, displs, MPI_DOUBLE, 0, comm);
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank, p;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &p);

    /* --- Set-up: rank 0 reads the parameters, everyone else gets a copy. ---
     * Config is a plain struct of ints, doubles and char arrays with no
     * pointers, and every rank runs the same binary on the same machine, so a
     * byte-wise broadcast is safe and keeps the code short. */
    Config c;
    const char *dump = NULL, *csv = NULL;
    int bad = 0;
    if (rank == 0) bad = (args_parse(&c, argc, argv, &dump, &csv) != 0);
    MPI_Bcast(&bad, 1, MPI_INT, 0, comm);
    if (bad) { MPI_Finalize(); return 1; }
    MPI_Bcast(&c, sizeof(Config), MPI_BYTE, 0, comm);
    if (rank != 0) {      /* non-root ranks still need --dump/--csv names */
        for (int i = 1; i < argc; i++) {
            if (!strcmp(argv[i], "--dump") && i + 1 < argc) dump = argv[++i];
            else if (!strcmp(argv[i], "--csv") && i + 1 < argc) csv = argv[++i];
        }
    }

    const int nx = c.nx, ny = c.ny;
    if (p > ny) {
        if (rank == 0) fprintf(stderr, "need at most one process per row (%d > %d)\n", p, ny);
        MPI_Finalize(); return 1;
    }

    int row0, nrows;
    decomp(ny, p, rank, &row0, &nrows);

    /* Local buffer: nrows owned rows framed by one ghost row on each side. */
    size_t lcells = (size_t)(nrows + 2) * nx;
    double *cur  = grid_alloc(lcells);
    double *next = grid_alloc(lcells);
    grid_init(cur, &c, row0, nrows, 1);
    memcpy(next, cur, lcells * sizeof(double));

    int up   = (rank == 0)     ? MPI_PROC_NULL : rank - 1;
    int down = (rank == p - 1) ? MPI_PROC_NULL : rank + 1;

    /* Gatherv bookkeeping, built once. */
    int *counts = NULL, *displs = NULL;
    double *full = NULL;
    if (rank == 0) {
        counts = malloc(p * sizeof(int));
        displs = malloc(p * sizeof(int));
        for (int r = 0; r < p; r++) {
            int r0, nr; decomp(ny, p, r, &r0, &nr);
            counts[r] = nr * nx;
            displs[r] = r0 * nx;
        }
        full = grid_alloc((size_t)nx * ny);
    }

    if (rank == 0) { printf("mpi (%d processes)  ", p); config_print(&c, stdout); }

    MPI_Barrier(comm);
    double t0 = MPI_Wtime(), tcomm = 0.0, tcomp = 0.0;
    double maxdiff = 0.0;

    for (int step = 0; step < c.steps; step++) {
        /* The global measure costs an Allreduce, so it is only computed on the
         * steps where it is actually reported, and once at the end. */
        int want_diff = (c.report_every && (step + 1) % c.report_every == 0)
                        || step == c.steps - 1;

        /* --- Halo exchange ------------------------------------------------ */
        double ta = MPI_Wtime();
        MPI_Request req[4];
        MPI_Irecv(cur,                                nx, MPI_DOUBLE, up,   0, comm, &req[0]);
        MPI_Irecv(cur + (size_t)(nrows + 1) * nx,     nx, MPI_DOUBLE, down, 1, comm, &req[1]);
        MPI_Isend(cur + (size_t)nx,                   nx, MPI_DOUBLE, up,   1, comm, &req[2]);
        MPI_Isend(cur + (size_t)nrows * nx,           nx, MPI_DOUBLE, down, 0, comm, &req[3]);
        MPI_Waitall(4, req, MPI_STATUSES_IGNORE);
        tcomm += MPI_Wtime() - ta;

        /* --- Update ------------------------------------------------------- */
        ta = MPI_Wtime();
        for (int li = 0; li < nrows; li++) {
            int gi = row0 + li;
            if (gi == 0 || gi == ny - 1) continue;      /* fixed boundary row */
            size_t b = (size_t)(li + 1) * nx;           /* this row in the buffer */
            update_row(cur + b - nx, cur + b, cur + b + nx, next + b, nx, c.r);
        }
        if (step == 0) {        /* boundary rows live in next[] too */
            if (row0 == 0)
                memcpy(next + (size_t)nx, cur + (size_t)nx, (size_t)nx * sizeof(double));
            if (row0 + nrows == ny)
                memcpy(next + (size_t)nrows * nx, cur + (size_t)nrows * nx,
                       (size_t)nx * sizeof(double));
        }
        grid_apply_sources(next, &c, row0, nrows, 1);

        /* Local maximum change, measured after the sources are re-imposed. */
        double d = 0.0;
        if (want_diff) {
            for (int li = 0; li < nrows; li++) {
                int gi = row0 + li;
                if (gi == 0 || gi == ny - 1) continue;
                size_t b = (size_t)(li + 1) * nx;
                double rd = row_maxdiff(cur + b, next + b, nx);
                if (rd > d) d = rd;
            }
        }

        double *tmp = cur; cur = next; next = tmp;
        tcomp += MPI_Wtime() - ta;

        /* --- Global operations -------------------------------------------- */
        if (want_diff) {
            /* Feature 6: one collective combines every rank's local maximum
             * into the global one. MPI_MAX is exact, so this matches the
             * sequential value for any number of processes. */
            ta = MPI_Wtime();
            double g;
            MPI_Allreduce(&d, &g, 1, MPI_DOUBLE, MPI_MAX, comm);
            tcomm += MPI_Wtime() - ta;
            maxdiff = g;
            if (rank == 0 && c.report_every && (step + 1) % c.report_every == 0)
                printf("  step %6d   max change %.6e\n", step + 1, g);
        }
        if (c.output_every && (step + 1) % c.output_every == 0) {
            ta = MPI_Wtime();
            gather_grid(cur, nrows, nx, full, counts, displs, comm);
            tcomm += MPI_Wtime() - ta;
            if (rank == 0) {
                char path[320]; double lo, hi;
                snprintf(path, sizeof path, "%s/mpi_%06d.ppm", c.output_dir, step + 1);
                field_range(full, (size_t)nx * ny, &lo, &hi);
                write_heatmap(path, full, nx, ny, lo, hi);
            }
        }
    }

    double total = MPI_Wtime() - t0;
    /* Report the slowest rank: the run is only finished when all of them are. */
    double gtotal, gcomp, gcomm;
    MPI_Reduce(&total, &gtotal, 1, MPI_DOUBLE, MPI_MAX, 0, comm);
    MPI_Reduce(&tcomp, &gcomp,  1, MPI_DOUBLE, MPI_MAX, 0, comm);
    MPI_Reduce(&tcomm, &gcomm,  1, MPI_DOUBLE, MPI_MAX, 0, comm);

    gather_grid(cur, nrows, nx, full, counts, displs, comm);

    if (rank == 0) {
        printf("mpi         total %.4f s   compute %.4f s   comm %.4f s   %.2f MLUP/s   (%d procs)\n",
               gtotal, gcomp, gcomm,
               (double)nx * ny * c.steps / gtotal / 1e6, p);
        if (dump) write_dump(dump, full, nx, ny);
        if (csv)  timing_csv(csv, "mpi", p, 1, &c, gtotal, gcomp, gcomm, maxdiff);
        /* HEAT_NO_FINAL_IMAGE lets a benchmark time the solver rather than
         * the PPM writer, which is a noticeable cost at 4096 x 4096. */
        if (getenv("HEAT_NO_FINAL_IMAGE") == NULL) {
            char path[320]; double lo, hi;
            snprintf(path, sizeof path, "%s/mpi_final.ppm", c.output_dir);
            field_range(full, (size_t)nx * ny, &lo, &hi);
            write_heatmap(path, full, nx, ny, lo, hi);
        }
        free(counts); free(displs); free(full);
    }

    free(cur); free(next);
    MPI_Finalize();
    return 0;
}
