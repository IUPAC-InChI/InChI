#include <cstdio>
#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
}

static int inchi_to_struct(const char *inchi)
{
    char input[256];
    inchi_InputINCHI request = {};
    inchi_OutputStruct response = {};
    int ret;

    snprintf(input, sizeof(input), "%s", inchi);
    request.szInChI = input;

    ret = GetStructFromINCHI(&request, &response);
    FreeStructFromINCHI(&response);

    return ret;
}

/* C2H4OZz2 has five atoms, so valid canonical numbers in /z are 1..5. */
#define TWO_CARBON_SRU "InChI=1B/C2H4OZz2/c4-2-1-3-5/h1-2H2/z101-1-3"

TEST(test_ichiread_polymer_backbone_bonds, rejects_ring_bond_atom_out_of_range)
{
    EXPECT_EQ(inchi_to_struct(TWO_CARBON_SRU "(5,4-1,2,1,1000)"), inchi_Ret_ERROR);
}

TEST(test_ichiread_polymer_backbone_bonds, rejects_higher_order_bond_atom_out_of_range)
{
    EXPECT_EQ(inchi_to_struct(TWO_CARBON_SRU "(5,4-1.1000)"), inchi_Ret_ERROR);
}

TEST(test_ichiread_polymer_backbone_bonds, rejects_first_number_past_last_atom)
{
    EXPECT_EQ(inchi_to_struct(TWO_CARBON_SRU "(5,4-1,6)"), inchi_Ret_ERROR);
}

TEST(test_ichiread_polymer_backbone_bonds, still_accepts_cap_past_last_heavy_atom)
{
    /* There are four heavy atoms. Only backbone bonds are limited to them, not caps. */
    const int ret = inchi_to_struct("InChI=1B/C2H6O2/c3-1-2-4-5/h3H,1-2H2/z101-1-2,4(5,3-4,1)");

    EXPECT_TRUE(ret == inchi_Ret_OKAY || ret == inchi_Ret_WARNING) << "returned " << ret;
}
