#include <gtest/gtest.h>
#include <array>
#include <cstring>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inpdef.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichi_io.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichimain.h"
#include "../../../INCHI-1-SRC/INCHI_API/libinchi/src/v3000_map.h"
}

// V3000 star atoms are ignored when polymers are not treated, but the
// atom_index_orig/atom_index_fin maps must still cover the original atom
// list (including the star atoms), and be copied as full int arrays.

static const char *const MOLTEXT_WITH_STAR_ATOMS =
    "\n"
    "  test\n"
    "\n"
    "  0  0  0     0  0            999 V3000\n"
    "M  V30 BEGIN CTAB\n"
    "M  V30 COUNTS 5 2 0 0 0\n"
    "M  V30 BEGIN ATOM\n"
    "M  V30 1 C 0 0 0 0\n"
    "M  V30 2 * 1 0 0 0\n"
    "M  V30 3 C 2 0 0 0\n"
    "M  V30 4 O 3 0 0 0\n"
    "M  V30 5 * 4 0 0 0\n"
    "M  V30 END ATOM\n"
    "M  V30 BEGIN BOND\n"
    "M  V30 1 1 1 3\n"
    "M  V30 2 1 3 4\n"
    "M  V30 END BOND\n"
    "M  V30 END CTAB\n"
    "M  END\n";

static const int EXPECTED_ORIG[] = {1, 2, 3, 4, 5};
static const int EXPECTED_FIN[] = {1, -1, 2, 3, -1};

static void read_molfile(ORIG_ATOM_DATA *atom_data, INCHI_IOSTREAM *input_stream)
{
    inchi_ios_init(input_stream, INCHI_IOS_TYPE_STRING, nullptr);
    inchi_ios_print_nodisplay(input_stream, "%s", MOLTEXT_WITH_STAR_ATOMS);

    INCHI_MODE input_atom_flags = 0;
    int struct_read_error = 0;
    ASSERT_EQ(CreateOrigInpDataFromMolfile(
                  input_stream,
                  atom_data,
                  0, 0, 0, POLYMERS_NO, 0,
                  nullptr, nullptr, nullptr, nullptr,
                  &input_atom_flags,
                  &struct_read_error,
                  nullptr, 0),
              3);
    ASSERT_EQ(struct_read_error, 0);
}

static void expect_index_maps(const OAD_V3000 *v3000, const int *expected_orig, const int *expected_fin)
{
    ASSERT_NE(v3000, nullptr);
    ASSERT_EQ(v3000->n_non_star_atoms, 3);
    ASSERT_EQ(v3000->n_star_atoms, 2);
    ASSERT_NE(v3000->atom_index_orig, nullptr);
    ASSERT_NE(v3000->atom_index_fin, nullptr);
    for (int i = 0; i < v3000->n_non_star_atoms + v3000->n_star_atoms; i++)
    {
        EXPECT_EQ(v3000->atom_index_orig[i], expected_orig[i]) << "i = " << i;
        EXPECT_EQ(v3000->atom_index_fin[i], expected_fin[i]) << "i = " << i;
    }
}

TEST(test_github_330, molfile_index_maps_include_star_atoms)
{
    INCHI_IOSTREAM input_stream;
    ORIG_ATOM_DATA atom_data{};
    read_molfile(&atom_data, &input_stream);

    EXPECT_EQ(atom_data.num_inp_atoms, 3);
    expect_index_maps(atom_data.v3000, EXPECTED_ORIG, EXPECTED_FIN);

    inchi_ios_close(&input_stream);
    FreeOrigAtData(&atom_data);
}

TEST(test_github_330, duplicate_copies_full_index_maps)
{
    INCHI_IOSTREAM input_stream;
    ORIG_ATOM_DATA atom_data{};
    read_molfile(&atom_data, &input_stream);

    ORIG_ATOM_DATA duplicate{};
    ASSERT_EQ(OrigAtData_Duplicate(&duplicate, &atom_data), 0);
    ASSERT_NE(duplicate.v3000, nullptr);
    EXPECT_NE(duplicate.v3000->atom_index_orig, atom_data.v3000->atom_index_orig);
    EXPECT_NE(duplicate.v3000->atom_index_fin, atom_data.v3000->atom_index_fin);
    expect_index_maps(duplicate.v3000, EXPECTED_ORIG, EXPECTED_FIN);

    // Replace an owned copy, then verify it outlives the source.
    ASSERT_EQ(OrigAtData_Duplicate(&duplicate, &atom_data), 0);
    inchi_ios_close(&input_stream);
    FreeOrigAtData(&atom_data);
    expect_index_maps(duplicate.v3000, EXPECTED_ORIG, EXPECTED_FIN);
    FreeOrigAtData(&duplicate);
}

TEST(test_github_330, get_inchi_ex_accepts_v3000_index_maps)
{
    inchi_Atom atom{};
    std::strcpy(atom.elname, "C");
    atom.num_iso_H[0] = -1;
    std::array<int, 3> orig{{1, 2, 3}};
    std::array<int, 3> fin{{1, -1, -1}};
    inchi_Input_V3000 v3000{};
    v3000.n_non_star_atoms = 1;
    v3000.n_star_atoms = 2;
    v3000.atom_index_orig = orig.data();
    v3000.atom_index_fin = fin.data();
    char options = '\0';
    inchi_InputEx input{};
    input.atom = &atom;
    input.num_atoms = 1;
    input.szOptions = &options;
    input.v3000 = &v3000;

    for (int scenario = 0; scenario < 3; ++scenario)
    {
        SCOPED_TRACE(scenario);
        if (scenario == 1)
        {
            v3000.n_non_star_atoms = 0;
            v3000.n_star_atoms = 0;
        }

        else if (scenario == 2)
        {
            v3000.n_non_star_atoms = 1;
            v3000.n_star_atoms = 2;
            v3000.atom_index_orig = nullptr;
            v3000.atom_index_fin = nullptr;
        }

        inchi_Output output{};
        int result = GetINCHIEx(&input, &output);
        EXPECT_EQ(result, inchi_Ret_OKAY) << (output.szMessage ? output.szMessage : "");
        EXPECT_STREQ(output.szInChI, "InChI=1S/CH4/h1H4");
        FreeINCHI(&output);
    }
}

TEST(test_github_330, map_helpers_copy_all_entries_including_star_atoms)
{
    const int length = V3000MapLength(3, 3, 2, true);
    ASSERT_EQ(length, 5);
    for (const int *source : {EXPECTED_ORIG, EXPECTED_FIN})
    {
        int *copy = nullptr;
        ASSERT_TRUE(CopyV3000Map(&copy, source, length));
        ASSERT_NE(copy, nullptr);
        ASSERT_NE(copy, source);
        for (int i = 0; i < length; ++i)
        {
            EXPECT_EQ(copy[i], source[i]) << "i = " << i;
        }
        inchi_free(copy);
    }
}

TEST(test_github_330, maps_without_counts_use_the_input_atom_count)
{
    EXPECT_EQ(2, V3000MapLength(2, 0, 0, true));
}

TEST(test_github_330, drops_maps_with_counts_inconsistent_with_input)
{
    int index = 1;
    inchi_Input_V3000 v3000{};
    v3000.atom_index_orig = &index;
    v3000.atom_index_fin = &index;
    v3000.n_star_atoms = 1;
    inchi_Atom atom{};
    std::strcpy(atom.elname, "C");
    atom.num_iso_H[0] = -1;
    inchi_InputEx input{};
    input.atom = &atom;
    input.num_atoms = 1;
    input.v3000 = &v3000;
    inchi_Output output{};
    int result = GetINCHIEx(&input, &output);
    EXPECT_EQ(result, inchi_Ret_OKAY) << (output.szMessage ? output.szMessage : "");
    EXPECT_STREQ(output.szInChI, "InChI=1S/CH4/h1H4");
    FreeINCHI(&output);

    OAD_V3000 copy{};
    int length = V3000MapLength(input.num_atoms, v3000.n_non_star_atoms, v3000.n_star_atoms, true);
    ASSERT_EQ(length, 0);
    ASSERT_TRUE(CopyV3000Map(&copy.atom_index_orig, v3000.atom_index_orig, length));
    ASSERT_TRUE(CopyV3000Map(&copy.atom_index_fin, v3000.atom_index_fin, length));
    EXPECT_EQ(copy.atom_index_orig, nullptr);
    EXPECT_EQ(copy.atom_index_fin, nullptr);
}
