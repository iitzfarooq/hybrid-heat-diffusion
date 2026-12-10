/* heat_seq.c - Feature 1: sequential solver.
 *
 * Single threaded, single process. This is the correctness reference and the
 * T1 in every speedup figure. The three parallel versions are checked against
 * its --dump output.
 *
 *   ./heat_seq --config config/small.conf --dump out/seq.bin
 */
#include "heat.h"

int main(int argc, char **argv)
{
    Config c;
    const char *dump, *csv;
    if (args_parse(&c, argc, argv, &dump, &csv) != 0) return 1;

    const int nx = c.nx, ny = c.ny;
    size_t cells = (size_t)nx * ny;

    double *cur  = grid_alloc(cells);
    double *next = grid_alloc(cells);
    grid_init(cur, &c, 0, ny, 0);
    memcpy(next, cur, cells * sizeof(double));   /* boundaries into both grids */

    printf("sequential  ");
    config_print(&c, stdout);

    double t0 = wall_time();
    double maxdiff = 0.0;

    for (int step = 0; step < c.steps; step++) {
        /* The global measure is only wanted on reporting steps and at the end. */
        int want_diff = (c.report_every && (step + 1) % c.report_every == 0)
                        || step == c.steps - 1;

        for (int i = 1; i < ny - 1; i++)
            update_row(cur + (size_t)(i - 1) * nx,
                       cur + (size_t)i * nx,
                       cur + (size_t)(i + 1) * nx,
                       next + (size_t)i * nx, nx, c.r);

        /* The outer rows are boundary and never change; copy them once. */
        if (step == 0) {
            memcpy(next, cur, (size_t)nx * sizeof(double));
            memcpy(next + (size_t)(ny - 1) * nx, cur + (size_t)(ny - 1) * nx,
                   (size_t)nx * sizeof(double));
        }
        grid_apply_sources(next, &c, 0, ny, 0);

        double d = 0.0;
        if (want_diff) {
            for (int i = 1; i < ny - 1; i++) {
                double rd = row_maxdiff(cur + (size_t)i * nx,
                                        next + (size_t)i * nx, nx);
                if (rd > d) d = rd;
            }
            maxdiff = d;
        }

        double *tmp = cur; cur = next; next = tmp;      /* swap the two grids */

        if (c.report_every && (step + 1) % c.report_every == 0)
            printf("  step %6d   max change %.6e\n", step + 1, d);
        if (c.output_every && (step + 1) % c.output_every == 0) {
            char path[320]; double lo, hi;
            snprintf(path, sizeof path, "%s/seq_%06d.ppm", c.output_dir, step + 1);
            field_range(cur, cells, &lo, &hi);
            write_heatmap(path, cur, nx, ny, lo, hi);
        }
    }

    double total = wall_time() - t0;
    printf("sequential  total %.4f s   %.2f MLUP/s\n",
           total, (double)cells * c.steps / total / 1e6);

    if (dump) write_dump(dump, cur, nx, ny);
    if (csv)  timing_csv(csv, "seq", 1, 1, &c, total, total, 0.0, maxdiff);

    /* HEAT_NO_FINAL_IMAGE lets a benchmark time the solver rather than the
     * PPM writer, which is a noticeable cost at 4096 x 4096. */
    if (getenv("HEAT_NO_FINAL_IMAGE") == NULL) {
        char path[320]; double lo, hi;
        snprintf(path, sizeof path, "%s/seq_final.ppm", c.output_dir);
        field_range(cur, cells, &lo, &hi);
        write_heatmap(path, cur, nx, ny, lo, hi);
    }

    free(cur); free(next);
    return 0;
}
