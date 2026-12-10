/* grid.c - allocation, initial condition and fixed heat sources.
 * Used unchanged by all four versions. Rank-local buffers describe a band of
 * global rows, so the same code initialises the whole grid (sequential/OpenMP)
 * or one block of rows (MPI/hybrid). */
#include "heat.h"

double *grid_alloc(size_t cells)
{
    /* 64-byte alignment: one cache line, so a row start never shares a line
     * with the previous row's tail. */
    void *p = NULL;
    if (posix_memalign(&p, 64, cells * sizeof(double)) != 0) {
        fprintf(stderr, "grid_alloc: out of memory for %zu cells (%.1f MiB)\n",
                cells, cells * sizeof(double) / 1048576.0);
        exit(1);
    }
    return (double *)p;
}

/* g holds `nrows` owned rows starting at global row row0. If ghost is 1 the
 * buffer has one extra row before and after, and g[0] is the upper ghost. */
void grid_init(double *g, const Config *c, int row0, int nrows, int ghost)
{
    int nx = c->nx;
    size_t total = (size_t)(nrows + 2 * ghost) * nx;
    for (size_t i = 0; i < total; i++) g[i] = c->initial;

    for (int li = 0; li < nrows; li++) {
        int gi = row0 + li;
        double *row = g + (size_t)(li + ghost) * nx;
        if (gi == 0 || gi == c->ny - 1) {
            for (int j = 0; j < nx; j++) row[j] = c->boundary;   /* top/bottom edge */
        } else {
            row[0] = row[nx - 1] = c->boundary;                  /* left/right edge */
        }
    }
    grid_apply_sources(g, c, row0, nrows, ghost);
}

void grid_apply_sources(double *g, const Config *c, int row0, int nrows, int ghost)
{
    for (int k = 0; k < c->nsources; k++) {
        const Source *s = &c->source[k];
        int lo = s->y0 > row0 ? s->y0 : row0;
        int hi = s->y1 < row0 + nrows - 1 ? s->y1 : row0 + nrows - 1;
        for (int gi = lo; gi <= hi; gi++) {
            double *row = g + (size_t)(gi - row0 + ghost) * c->nx;
            for (int j = s->x0; j <= s->x1; j++) row[j] = s->temp;
        }
    }
}
