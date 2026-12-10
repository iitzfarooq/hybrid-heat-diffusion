/* heat_omp.c - Feature 3: shared-memory (OpenMP) solver.
 *
 * One process, many threads, one address space. The rows of a time step are
 * divided among threads. Every cell in step n+1 is computed only from step n,
 * so the rows are independent and need no synchronisation inside a step -- the
 * implicit barrier at the end of the `for` is what separates one step from the
 * next.
 *
 * The loop uses schedule(runtime) so the scheduling policy can be compared
 * without recompiling:
 *     OMP_SCHEDULE=static ./heat_omp ...
 *     OMP_SCHEDULE=dynamic,16 ./heat_omp ...
 *     OMP_SCHEDULE=guided ./heat_omp ...
 */
#include "heat.h"
#include <omp.h>

int main(int argc, char **argv)
{
    Config c;
    const char *dump, *csv;
    if (args_parse(&c, argc, argv, &dump, &csv) != 0) return 1;

    const int nx = c.nx, ny = c.ny;
    size_t cells = (size_t)nx * ny;
    int nthreads = omp_get_max_threads();

    double *cur  = grid_alloc(cells);
    double *next = grid_alloc(cells);
    grid_init(cur, &c, 0, ny, 0);
    memcpy(next, cur, cells * sizeof(double));

    printf("openmp (%d threads)  ", nthreads);
    config_print(&c, stdout);

    double t0 = wall_time();
    double maxdiff = 0.0;

    for (int step = 0; step < c.steps; step++) {
        int want_diff = (c.report_every && (step + 1) % c.report_every == 0)
                        || step == c.steps - 1;

        /* Rows are independent within a step, so no synchronisation is needed
         * inside the loop. The implicit barrier at the end of the `for` is what
         * separates step n from step n+1. */
        #pragma omp parallel for schedule(runtime)
        for (int i = 1; i < ny - 1; i++)
            update_row(cur + (size_t)(i - 1) * nx,
                       cur + (size_t)i * nx,
                       cur + (size_t)(i + 1) * nx,
                       next + (size_t)i * nx, nx, c.r);

        if (step == 0) {
            memcpy(next, cur, (size_t)nx * sizeof(double));
            memcpy(next + (size_t)(ny - 1) * nx, cur + (size_t)(ny - 1) * nx,
                   (size_t)nx * sizeof(double));
        }
        grid_apply_sources(next, &c, 0, ny, 0);

        double d = 0.0;
        if (want_diff) {
            /* reduction(max:) is exact in floating point -- the result does not
             * depend on the order the partial maxima are combined in, so every
             * thread count gives the identical number. */
            #pragma omp parallel for schedule(runtime) reduction(max:d)
            for (int i = 1; i < ny - 1; i++) {
                double rd = row_maxdiff(cur + (size_t)i * nx,
                                        next + (size_t)i * nx, nx);
                if (rd > d) d = rd;
            }
            maxdiff = d;
        }

        double *tmp = cur; cur = next; next = tmp;

        if (c.report_every && (step + 1) % c.report_every == 0)
            printf("  step %6d   max change %.6e\n", step + 1, d);
        if (c.output_every && (step + 1) % c.output_every == 0) {
            char path[320]; double lo, hi;
            snprintf(path, sizeof path, "%s/omp_%06d.ppm", c.output_dir, step + 1);
            field_range(cur, cells, &lo, &hi);
            write_heatmap(path, cur, nx, ny, lo, hi);
        }
    }

    double total = wall_time() - t0;
    printf("openmp      total %.4f s   %.2f MLUP/s   (%d threads)\n",
           total, (double)cells * c.steps / total / 1e6, nthreads);

    if (dump) write_dump(dump, cur, nx, ny);
    if (csv)  timing_csv(csv, "omp", 1, nthreads, &c, total, total, 0.0, maxdiff);

    if (getenv("HEAT_NO_FINAL_IMAGE") == NULL) {
        char path[320]; double lo, hi;
        snprintf(path, sizeof path, "%s/omp_final.ppm", c.output_dir);
        field_range(cur, cells, &lo, &hi);
        write_heatmap(path, cur, nx, ny, lo, hi);
    }

    free(cur); free(next);
    return 0;
}
