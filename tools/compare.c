/* compare.c - verification: are two solver outputs the same field?
 *
 * Reports both a bitwise comparison and the largest absolute difference. The
 * four versions do identical arithmetic in identical order, so the expected
 * result is "identical (bitwise)". Anything else is a bug, not rounding.
 *
 *   ./compare results/seq.bin results/mpi.bin
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static double *load(const char *path, int *nx, int *ny)
{
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
    int hdr[2];
    if (fread(hdr, sizeof(int), 2, f) != 2) { fprintf(stderr, "%s: short header\n", path); exit(2); }
    *nx = hdr[0]; *ny = hdr[1];
    size_t n = (size_t)*nx * *ny;
    double *g = malloc(n * sizeof(double));
    if (!g) { fprintf(stderr, "out of memory\n"); exit(2); }
    if (fread(g, sizeof(double), n, f) != n) { fprintf(stderr, "%s: short data\n", path); exit(2); }
    fclose(f);
    return g;
}

int main(int argc, char **argv)
{
    if (argc != 3) { fprintf(stderr, "usage: compare A.bin B.bin\n"); return 2; }

    int ax, ay, bx, by;
    double *a = load(argv[1], &ax, &ay);
    double *b = load(argv[2], &bx, &by);
    if (ax != bx || ay != by) {
        printf("DIFFERENT SIZE  %dx%d vs %dx%d\n", ax, ay, bx, by);
        return 1;
    }
    size_t n = (size_t)ax * ay;

    int bitwise = memcmp(a, b, n * sizeof(double)) == 0;
    double maxabs = 0.0, maxrel = 0.0;
    size_t where = 0, ndiff = 0;
    for (size_t i = 0; i < n; i++) {
        double d = fabs(a[i] - b[i]);
        if (d != 0.0) ndiff++;
        if (d > maxabs) { maxabs = d; where = i; }
        double den = fabs(a[i]) > 1e-300 ? fabs(a[i]) : 1.0;
        if (d / den > maxrel) maxrel = d / den;
    }

    printf("%-28s vs %-28s  %dx%d\n", argv[1], argv[2], ax, ay);
    if (bitwise) {
        printf("  identical (bitwise) over all %zu cells\n", n);
        return 0;
    }
    printf("  NOT bitwise identical\n");
    printf("  cells differing : %zu of %zu (%.4f%%)\n", ndiff, n, 100.0 * ndiff / n);
    printf("  max abs diff    : %.17g  at cell (%d,%d)\n",
           maxabs, (int)(where % ax), (int)(where / ax));
    printf("  max rel diff    : %.17g\n", maxrel);
    return maxabs == 0.0 ? 0 : 1;
}
