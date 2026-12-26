#include <cstdio>
#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
}

static int inchi_to_inchi(const char *inchi)
{
    char input[256];
    inchi_InputINCHI request = {};
    inchi_Output response = {};
    int ret;

    snprintf(input, sizeof(input), "%s", inchi);
    request.szInChI = input;

    ret = GetINCHIfromINCHI(&request, &response);
    FreeINCHI(&response);

    return ret;
}

TEST(test_ichiread_mobile_h_atom_count, rejects_multiplier_over_components_of_different_size)
{
    /* "/h2*" copies the 1-atom H component onto the 4-atom P4 component */
    EXPECT_EQ(inchi_to_inchi("InChI=1S/H.P4/h2*"), inchi_Ret_ERROR);
    EXPECT_EQ(inchi_to_inchi("InChI=1S/2H.2P4/h4*"), inchi_Ret_ERROR);
}

TEST(test_ichiread_mobile_h_atom_count, accepts_multiplier_over_identical_components)
{
    EXPECT_EQ(inchi_to_inchi("InChI=1S/2C2H4O2/c2*1-2(3)4/h2*1H3,(H,3,4)"), inchi_Ret_OKAY);
    EXPECT_EQ(inchi_to_inchi("InChI=1S/2H2O.2Na/h2*1H2;;"), inchi_Ret_OKAY);
}
