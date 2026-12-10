/* config.c - Feature 2: configurable simulation.
 * Grid size, time steps, heat sources and boundary temperatures are read from
 * a plain text file (or overridden on the command line), so none of them
 * require recompiling. */
#include "heat.h"
#include <ctype.h>

void config_defaults(Config *c)
{
    memset(c, 0, sizeof(*c));
    c->nx = 512;  c->ny = 512;
    c->steps = 1000;
    c->r = 0.2;
    c->boundary = 0.0;
    c->initial  = 0.0;
    c->output_every = 0;
    c->report_every = 100;
    strcpy(c->output_dir, "out");
    strcpy(c->tag, "run");
}

static char *trim(char *s)
{
    while (*s && isspace((unsigned char)*s)) s++;
    char *e = s + strlen(s);
    while (e > s && isspace((unsigned char)e[-1])) *--e = 0;
    return s;
}

/* Apply one "key = value" assignment. Returns 0 on success. */
static int apply(Config *c, char *key, char *val)
{
    if      (!strcmp(key, "nx"))           c->nx = atoi(val);
    else if (!strcmp(key, "ny"))           c->ny = atoi(val);
    else if (!strcmp(key, "steps"))        c->steps = atoi(val);
    else if (!strcmp(key, "r"))            c->r = atof(val);
    else if (!strcmp(key, "boundary"))     c->boundary = atof(val);
    else if (!strcmp(key, "initial"))      c->initial = atof(val);
    else if (!strcmp(key, "output_every")) c->output_every = atoi(val);
    else if (!strcmp(key, "report_every")) c->report_every = atoi(val);
    else if (!strcmp(key, "output_dir"))   snprintf(c->output_dir, sizeof c->output_dir, "%s", val);
    else if (!strcmp(key, "tag"))          snprintf(c->tag, sizeof c->tag, "%s", val);
    else if (!strcmp(key, "source")) {
        if (c->nsources >= MAX_SOURCES) {
            fprintf(stderr, "config: more than %d sources\n", MAX_SOURCES);
            return -1;
        }
        Source *s = &c->source[c->nsources];
        if (sscanf(val, "%d %d %d %d %lf",
                   &s->x0, &s->y0, &s->x1, &s->y1, &s->temp) != 5) {
            fprintf(stderr, "config: bad source line: %s\n", val);
            return -1;
        }
        c->nsources++;
    } else {
        fprintf(stderr, "config: unknown key '%s'\n", key);
        return -1;
    }
    return 0;
}

int config_load(Config *c, const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "config: cannot open %s\n", path); return -1; }

    char line[512];
    int lineno = 0, rc = 0;
    while (fgets(line, sizeof line, f)) {
        lineno++;
        char *h = strchr(line, '#');  if (h) *h = 0;        /* strip comment */
        char *s = trim(line);
        if (!*s) continue;
        char *eq = strchr(s, '=');
        if (!eq) { fprintf(stderr, "config: line %d has no '='\n", lineno); rc = -1; continue; }
        *eq = 0;
        if (apply(c, trim(s), trim(eq + 1)) != 0) rc = -1;
    }
    fclose(f);
    return rc;
}

int config_override(Config *c, const char *keyval)
{
    char buf[512];
    snprintf(buf, sizeof buf, "%s", keyval);
    char *eq = strchr(buf, '=');
    if (!eq) { fprintf(stderr, "override: expected key=value, got '%s'\n", keyval); return -1; }
    *eq = 0;
    return apply(c, trim(buf), trim(eq + 1));
}

int config_check(const Config *c)
{
    if (c->nx < 3 || c->ny < 3) {
        fprintf(stderr, "config: grid must be at least 3x3\n"); return -1;
    }
    if (c->steps < 0) { fprintf(stderr, "config: steps < 0\n"); return -1; }
    /* The explicit five-point scheme is stable only for r <= 1/4. */
    if (c->r <= 0.0 || c->r > 0.25) {
        fprintf(stderr, "config: r = %g is outside the stable range 0 < r <= 0.25\n", c->r);
        return -1;
    }
    for (int i = 0; i < c->nsources; i++) {
        const Source *s = &c->source[i];
        if (s->x0 < 0 || s->y0 < 0 || s->x1 >= c->nx || s->y1 >= c->ny ||
            s->x0 > s->x1 || s->y0 > s->y1) {
            fprintf(stderr, "config: source %d is outside the grid\n", i); return -1;
        }
    }
    return 0;
}

void config_print(const Config *c, FILE *f)
{
    fprintf(f, "grid %d x %d, %d steps, r = %g, boundary = %g, %d source(s)\n",
            c->nx, c->ny, c->steps, c->r, c->boundary, c->nsources);
}

/* Shared command line for all four versions:
 *   --config FILE   read parameters from FILE
 *   --dump FILE     write the final field as raw doubles (for verification)
 *   --csv FILE      append one timing row to FILE
 *   key=value       override any config key, applied in order
 */
int args_parse(Config *c, int argc, char **argv, const char **dump, const char **csv)
{
    config_defaults(c);
    *dump = NULL;
    *csv  = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--config") && i + 1 < argc) {
            if (config_load(c, argv[++i]) != 0) return -1;
        } else if (!strcmp(argv[i], "--dump") && i + 1 < argc) {
            *dump = argv[++i];
        } else if (!strcmp(argv[i], "--csv") && i + 1 < argc) {
            *csv = argv[++i];
        } else if (strchr(argv[i], '=')) {
            if (config_override(c, argv[i]) != 0) return -1;
        } else {
            fprintf(stderr, "usage: %s [--config FILE] [--dump FILE] [--csv FILE] [key=value ...]\n",
                    argv[0]);
            return -1;
        }
    }
    return config_check(c);
}
