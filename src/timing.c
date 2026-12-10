/* timing.c - Feature 8: performance instrumentation.
 * Every run appends one row to a CSV so the scaling experiments can be plotted
 * without re-reading the console output. */
#include "heat.h"
#include <time.h>
#include <unistd.h>

double wall_time(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

void timing_csv(const char *path, const char *version, int procs, int threads,
                const Config *c, double total, double compute, double comm,
                double maxdiff)
{
    int fresh = access(path, F_OK) != 0;
    FILE *f = fopen(path, "a");
    if (!f) { fprintf(stderr, "timing_csv: cannot open %s\n", path); return; }
    if (fresh)
        fprintf(f, "version,procs,threads,nx,ny,steps,total_s,compute_s,comm_s,"
                   "maxdiff,cell_updates,mlups,tag\n");

    double updates = (double)c->nx * c->ny * c->steps;
    fprintf(f, "%s,%d,%d,%d,%d,%d,%.6f,%.6f,%.6f,%.6e,%.0f,%.2f,%s\n",
            version, procs, threads, c->nx, c->ny, c->steps,
            total, compute, comm, maxdiff, updates,
            total > 0 ? updates / total / 1e6 : 0.0, c->tag);
    fclose(f);
}
