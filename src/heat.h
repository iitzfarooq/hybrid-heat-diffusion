/* heat.h - shared definitions for the 2-D heat diffusion solvers.
 *
 * Every version (sequential, OpenMP, MPI, hybrid) includes this file and calls
 * the SAME update_row() for every interior cell. That is deliberate: the four
 * versions then perform bit-identical arithmetic in the same order within a row,
 * so their outputs must match exactly, and any difference is a real bug rather
 * than floating-point noise.
 */
#ifndef HEAT_H
#define HEAT_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_SOURCES 32

/* A rectangle of cells held at a fixed temperature for the whole run. */
typedef struct {
    int x0, y0, x1, y1;     /* inclusive, in global grid coordinates */
    double temp;
} Source;

typedef struct {
    int    nx, ny;          /* grid width (cols) and height (rows)            */
    int    steps;           /* number of time steps                           */
    double r;               /* stability coefficient, must be <= 0.25         */
    double boundary;        /* fixed temperature on the outer edge            */
    double initial;         /* initial temperature of the interior            */
    int    output_every;    /* write a heatmap every N steps (0 = off)        */
    int    report_every;    /* compute the global max change every N steps    */
    char   output_dir[256];
    char   tag[64];         /* label used in the timing CSV                   */
    int    nsources;
    Source source[MAX_SOURCES];
} Config;

/* ---------------------------------------------------------------- stencil */

/* Update one interior row of the grid.
 *
 *   up  : row i-1 of the current grid
 *   cur : row i   of the current grid
 *   dn  : row i+1 of the current grid
 *   out : row i   of the next grid (written)
 *
 * Columns 0 and nx-1 are boundary cells and are copied unchanged.
 *
 * `restrict` matters here. Without it the compiler must assume `out` may
 * overlap `cur`, `up` or `dn`, so it has to re-load cur[j+1] from memory after
 * every store instead of keeping it in a register and sliding the window along
 * the row. The two grids are always distinct allocations, so the promise holds.
 * It does not change the arithmetic -- GCC will not reassociate floating point
 * without -ffast-math -- and scripts/verify.sh confirms the results stay
 * bit-identical.
 */
static inline void update_row(const double *restrict up,
                              const double *restrict cur,
                              const double *restrict dn,
                              double *restrict out,
                              int nx, double r)
{
    out[0]      = cur[0];
    out[nx - 1] = cur[nx - 1];
    for (int j = 1; j < nx - 1; j++)
        out[j] = cur[j] + r * (dn[j] + up[j] + cur[j + 1] + cur[j - 1]
                               - 4.0 * cur[j]);
}

/* Largest absolute change in one row between the old and the new grid.
 *
 * This is a separate pass, run only on the steps where the global measure is
 * actually reported, for two reasons. It keeps the branch out of the hot
 * stencil loop, and -- more importantly -- it must run *after* the fixed heat
 * sources have been re-imposed on the new grid. Measuring inside update_row
 * would report the change the stencil tried to make to a source cell, which is
 * then thrown away, and the measure would never settle.
 *
 * max() is exactly reproducible in floating point whatever order the partial
 * maxima are combined in, so every version reports the same number.
 */
static inline double row_maxdiff(const double *a, const double *b, int nx)
{
    double m = 0.0;
    for (int j = 1; j < nx - 1; j++) {
        double d = b[j] - a[j];
        if (d < 0.0) d = -d;
        if (d > m) m = d;
    }
    return m;
}

/* ------------------------------------------------------------------ config */
int  config_load(Config *c, const char *path);
void config_defaults(Config *c);
int  config_override(Config *c, const char *keyval);   /* "nx=512" from argv */
void config_print(const Config *c, FILE *f);
int  config_check(const Config *c);                    /* 0 = ok */
/* Parse the common command line:  [--config f] [--dump f] [--csv f] [key=value ...] */
int  args_parse(Config *c, int argc, char **argv,
                const char **dump, const char **csv);

/* -------------------------------------------------------------------- grid */
double *grid_alloc(size_t cells);
/* Fill rows [row0, row0+nrows) of a local buffer that represents global rows
 * row0.. .  `lead` is the row stride; `ghost` is 1 if the buffer has a ghost
 * row before the first owned row. */
void grid_init(double *g, const Config *c, int row0, int nrows, int ghost);
/* Re-impose the fixed-temperature sources on rows [row0, row0+nrows). */
void grid_apply_sources(double *g, const Config *c, int row0, int nrows,
                        int ghost);

/* ------------------------------------------------------------------ output */
int  write_heatmap(const char *path, const double *g, int nx, int ny,
                   double lo, double hi);
int  write_dump(const char *path, const double *g, int nx, int ny);
void field_range(const double *g, size_t n, double *lo, double *hi);

/* ------------------------------------------------------------------ timing */
double wall_time(void);
void   timing_csv(const char *path, const char *version, int procs,
                  int threads, const Config *c, double total,
                  double compute, double comm, double maxdiff);

#endif /* HEAT_H */
