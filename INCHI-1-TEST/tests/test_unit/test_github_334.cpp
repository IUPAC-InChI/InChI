#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
}

// API calls must not leak. Leaks surface only under LeakSanitizer:
// build with -fsanitize=address, a leak fails the test binary.

static const int STRICT = 1;

static bool is_ok(int ret)
{
    return ret == inchi_Ret_OKAY || ret == inchi_Ret_WARNING;
}

// Strict CheckINCHI round-trips through GetINCHIfromINCHI
TEST(test_github_334, strict_check_inchi_frees_output)
{
    EXPECT_EQ(CheckINCHI("InChI=1/H2O/h1H2", STRICT), INCHI_VALID_NON_STANDARD);
}

// Canonicalization must free its bit set
TEST(test_github_334, inchigen_canonicalization_frees_bitset)
{
    inchi_Atom atom = {};
    atom.elname[0] = 'O';
    atom.num_iso_H[0] = -1;

    inchi_Input input = {};
    input.atom = &atom;
    input.num_atoms = 1;

    INCHIGEN_DATA gen_data = {};
    inchi_Output output = {};

    INCHIGEN_HANDLE handle = STDINCHIGEN_Create();
    ASSERT_NE(handle, nullptr);

    EXPECT_TRUE(is_ok(STDINCHIGEN_Setup(handle, &gen_data, &input)));
    EXPECT_TRUE(is_ok(STDINCHIGEN_DoNormalization(handle, &gen_data)));
    EXPECT_TRUE(is_ok(STDINCHIGEN_DoCanonicalization(handle, &gen_data)));
    EXPECT_TRUE(is_ok(STDINCHIGEN_DoSerialization(handle, &gen_data, &output)));
    EXPECT_STREQ(output.szInChI, "InChI=1S/H2O/h1H2");

    STDINCHIGEN_Reset(handle, &gen_data, &output);
    STDINCHIGEN_Destroy(handle);
}
