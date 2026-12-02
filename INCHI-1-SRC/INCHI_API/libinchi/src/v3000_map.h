#ifndef INCHI_V3000_MAP_H
#define INCHI_V3000_MAP_H

#include <limits.h>
#include <stddef.h>

/* Return the map length, or -1 for inconsistent or unrepresentable counts. */
static int V3000MapLength(int nat, int non_star, int star, int has_maps)
{
    if (has_maps && non_star == 0 && star == 0)
    {
        non_star = nat;
    }
    if (non_star < 0 || star < 0 || star > INT_MAX - non_star ||
        (has_maps && non_star != nat) ||
        (size_t)(non_star + star) > (size_t)-1 / sizeof(int))
    {
        return -1;
    }
    return non_star + star;
}

#endif
