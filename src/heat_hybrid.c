/* heat_hybrid.c - Feature 5: the hybrid solver.
 *
 * Same row-wise decomposition and halo exchange as heat_mpi.c, but inside each
 * process the owned rows are divided among OpenMP threads instead of being
 * walked by one thread. So the two levels are:
 *
 *   MPI    -> between processes, which do not share memory and must exchange
 *             ghost rows explicitly
 *   OpenMP -> inside one process, where the rows are already in one address
 *             space and only need to be divided up
 *
 * MPI is initialised with MPI_THREAD_FUNNELED: threads exist, but only the
 * thread that called MPI_Init_thread makes MPI calls. That holds here because
 * every MPI call is outside the parallel region.
 *
 *   OMP_NUM_THREADS=4 mpirun -np 2 ./heat_hybrid --config config/small.conf
 */
#include "heat.h"
#include "decomp.h"
#include <mpi.h>
#include <omp.h>

static void gather_grid(const double *local, int nrows, int nx, double *full,
                        const int *counts, const int *displs, MPI_Comm comm)
{
    MPI_Gatherv(local + (size_t)nx, nrows * nx, MPI_DOUBLE,
                full, counts, displs, MPI_DOUBLE, 0, comm);
}

int main(int argc, char **argv)
{
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank, p;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &p);
    if (provided < MPI_THREAD_FUNNELED && rank == 0)
        fprintf(stderr, "warning: MPI gave thread level %d, wanted FUNNELED (%d)\n",
                provided, MPI_THREAD_FUNNELED);

    Config c;
    const char *dump = NULL, *csv = NULL;
    int bad = 0;
    if (rank == 0) bad = (args_parse(&c, argc, argv, &dump, &csv) != 0);
    MPI_Bcast(&bad, 1, MPI_INT, 0, comm);
    if (bad) { MPI_Finalize(); return 1; }
    MPI_Bcast(&c, sizeof(Config), MPI_BYTE, 0, comm);
    if (rank != 0) {
        for (int i = 1; i < argc; i++) {
            if (!strcmp(argv[i], "--dump") && i + 1 < argc) dump = argv[++i];
            else if (!strcmp(argv[i], "--csv") && i + 1 < argc) csv = argv[++i];
        }
    }

    const int nx = c.nx, ny = c.ny;
    int nthreads = omp_get_max_threads();
    if (p > ny) {
        if (rank == 0) fprintf(stderr, "need at most one process per row (%d > %d)\n", p, ny);
        MPI_Finalize(); return 1;
    }

    int row0, nrows;
    decomp(ny, p, rank, &row0, &nrows);

    size_t lcells = (size_t)(nrows + 2) * nx;
    double *cur  = grid_alloc(lcells);
    double *next = grid_alloc(lcells);
    grid_init(cur, &c, row0, nrows, 1);
    memcpy(next, cur, lcells * sizeof(double));

    int up   = (rank == 0)     ? MPI_PROC_NULL : rank - 1;
    int down = (rank == p - 1) ? MPI_PROC_NULL : rank + 1;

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
        printf("hybrid (%d processes x %d threads = %d cores)  ",
               p, nthreads, p * nthreads);
        config_print(&c, stdout);
    }

    MPI_Barrier(comm);
    double t0 = MPI_Wtime(), tcomm = 0.0, tcomp = 0.0;
    double maxdiff = 0.0;

    for (int step = 0; step < c.steps; step++) {
        /* The global measure costs an Allreduce, so it is only computed on the
         * steps where it is actually reported, and once at the end. */
        int want_diff = (c.report_every && (step + 1) % c.report_every == 0)
                        || step == c.steps - 1;

        /* --- Halo exchange: MPI only, outside any parallel region ---------- */
        double ta = MPI_Wtime();
        MPI_Request req[4];
        MPI_Irecv(cur,                            nx, MPI_DOUBLE, up,   0, comm, &req[0]);
        MPI_Irecv(cur + (size_t)(nrows + 1) * nx, nx, MPI_DOUBLE, down, 1, comm, &req[1]);
        MPI_Isend(cur + (size_t)nx,               nx, MPI_DOUBLE, up,   1, comm, &req[2]);
        MPI_Isend(cur + (size_t)nrows * nx,       nx, MPI_DOUBLE, down, 0, comm, &req[3]);
        MPI_Waitall(4, req, MPI_STATUSES_IGNORE);
        tcomm += MPI_Wtime() - ta;

        /* --- Update: OpenMP divides this rank's rows among its threads ----- */
        ta = MPI_Wtime();
        #pragma omp parallel for schedule(runtime)
        for (int li = 0; li < nrows; li++) {
            int gi = row0 + li;
            if (gi == 0 || gi == ny - 1) continue;
            size_t b = (size_t)(li + 1) * nx;
            update_row(cur + b - nx, cur + b, cur + b + nx, next + b, nx, c.r);
        }
        if (step == 0) {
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
        #pragma omp parallel for schedule(runtime) reduction(max:d)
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
                snprintf(path, sizeof path, "%s/hyb_%06d.ppm", c.output_dir, step + 1);
                field_range(full, (size_t)nx * ny, &lo, &hi);
                write_heatmap(path, full, nx, ny, lo, hi);
            }
        }
    }

    double total = MPI_Wtime() - t0;
    double gtotal, gcomp, gcomm;
    MPI_Reduce(&total, &gtotal, 1, MPI_DOUBLE, MPI_MAX, 0, comm);
    MPI_Reduce(&tcomp, &gcomp,  1, MPI_DOUBLE, MPI_MAX, 0, comm);
    MPI_Reduce(&tcomm, &gcomm,  1, MPI_DOUBLE, MPI_MAX, 0, comm);

    gather_grid(cur, nrows, nx, full, counts, displs, comm);

    if (rank == 0) {
        printf("hybrid      total %.4f s   compute %.4f s   comm %.4f s   %.2f MLUP/s   (%d x %d)\n",
               gtotal, gcomp, gcomm,
               (double)nx * ny * c.steps / gtotal / 1e6, p, nthreads);
        if (dump) write_dump(dump, full, nx, ny);
        if (csv)  timing_csv(csv, "hybrid", p, nthreads, &c, gtotal, gcomp, gcomm, maxdiff);
        /* HEAT_NO_FINAL_IMAGE lets a benchmark time the solver rather than
         * the PPM writer, which is a noticeable cost at 4096 x 4096. */
        if (getenv("HEAT_NO_FINAL_IMAGE") == NULL) {
            char path[320]; double lo, hi;
            snprintf(path, sizeof path, "%s/hyb_final.ppm", c.output_dir);
            field_range(full, (size_t)nx * ny, &lo, &hi);
            write_heatmap(path, full, nx, ny, lo, hi);
        }
        free(counts); free(displs); free(full);
    }

    free(cur); free(next);
    MPI_Finalize();
    return 0;
}
