/* output.c - Feature 7: heatmap images, plus a raw dump used for verification.
 *
 * Images are written as binary PPM (P6), which needs no external library. The
 * colour map is the usual black -> blue -> red -> yellow -> white ramp, so cold
 * regions are dark and heat sources are white.
 *
 * write_dump() writes the raw doubles. Two versions of the solver are compared
 * by comparing their dumps byte for byte (tools/compare.c), which is a stricter
 * test than comparing images. */
#include "heat.h"

void field_range(const double *g, size_t n, double *lo, double *hi)
{
    double a = g[0], b = g[0];
    for (size_t i = 1; i < n; i++) {
        if (g[i] < a) a = g[i];
        if (g[i] > b) b = g[i];
    }
    *lo = a; *hi = b;
}

static void colour(double t, unsigned char *rgb)
{
    /* t in [0,1] -> black, blue, red, yellow, white */
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    double r, g, b;
    if (t < 0.25)      { double u = t / 0.25;          r = 0;        g = 0;        b = u; }
    else if (t < 0.50) { double u = (t - 0.25) / 0.25; r = u;        g = 0;        b = 1 - u; }
    else if (t < 0.75) { double u = (t - 0.50) / 0.25; r = 1;        g = u;        b = 0; }
    else               { double u = (t - 0.75) / 0.25; r = 1;        g = 1;        b = u; }
    rgb[0] = (unsigned char)(r * 255.0 + 0.5);
    rgb[1] = (unsigned char)(g * 255.0 + 0.5);
    rgb[2] = (unsigned char)(b * 255.0 + 0.5);
}

int write_heatmap(const char *path, const double *g, int nx, int ny,
                  double lo, double hi)
{
    FILE *f = fopen(path, "wb");
    if (!f) { fprintf(stderr, "write_heatmap: cannot open %s\n", path); return -1; }
    fprintf(f, "P6\n%d %d\n255\n", nx, ny);

    double span = hi - lo;
    if (span <= 0.0) span = 1.0;

    unsigned char *line = malloc((size_t)nx * 3);
    if (!line) { fclose(f); return -1; }
    for (int i = 0; i < ny; i++) {
        const double *row = g + (size_t)i * nx;
        for (int j = 0; j < nx; j++)
            colour((row[j] - lo) / span, line + 3 * j);
        fwrite(line, 3, (size_t)nx, f);
    }
    free(line);
    fclose(f);
    return 0;
}

int write_dump(const char *path, const double *g, int nx, int ny)
{
    FILE *f = fopen(path, "wb");
    if (!f) { fprintf(stderr, "write_dump: cannot open %s\n", path); return -1; }
    int hdr[2] = { nx, ny };
    fwrite(hdr, sizeof(int), 2, f);
    size_t n = (size_t)nx * ny;
    size_t w = fwrite(g, sizeof(double), n, f);
    fclose(f);
    if (w != n) { fprintf(stderr, "write_dump: short write\n"); return -1; }
    return 0;
}
