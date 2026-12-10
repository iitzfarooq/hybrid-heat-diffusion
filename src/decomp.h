/* decomp.h - row-wise decomposition shared by the MPI and hybrid versions.
 * Rank r owns a block of consecutive rows. When ny does not divide evenly the
 * leftover rows are given one each to the first (ny % p) ranks, so no rank is
 * ever more than one row behind another. */
#ifndef DECOMP_H
#define DECOMP_H

static inline void decomp(int ny, int p, int rank, int *row0, int *nrows)
{
    int base = ny / p, rem = ny % p;
    *nrows = base + (rank < rem ? 1 : 0);
    *row0  = rank * base + (rank < rem ? rank : rem);
}

#endif
