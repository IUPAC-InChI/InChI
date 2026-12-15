/*
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2024 IUPAC and InChI Trust
 */

 #ifndef INCHI_V3000_MAP_H
#define INCHI_V3000_MAP_H

#include <limits.h>
#include <stddef.h>
#include <string.h>
#include "../../../INCHI_BASE/src/mode.h"

/* Return the copy length, zero to omit mismatched maps, or -1 for invalid counts. */
static inline int V3000MapLength(int nat, int non_star, int star, int has_maps)
{
    if (has_maps && non_star == 0 && star == 0)
    {
        non_star = nat;
    }
    if (non_star < 0 || star < 0 || star > INT_MAX - non_star ||
        (size_t)(non_star + star) > (size_t)-1 / sizeof(int))
    {
        return -1;
    }
    if (has_maps && non_star != nat)
    {
        return 0;
    }
    return non_star + star;
}

static inline int CopyV3000Map(int **dest, const int *src, int length)
{
    *dest = NULL;
    if (src && length > 0)
    {
        *dest = (int *) inchi_calloc( length, sizeof( int ) );
        if (!*dest)
        {
            return 0;
        }
        memcpy( *dest, src, length * sizeof( int ) );
    }
    return 1;
}

#endif
