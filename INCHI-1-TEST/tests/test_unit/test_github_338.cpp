#include <gtest/gtest.h>
#include <string>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/incomdef.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichierr.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mol_fmt.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichi_io.h"
}

// -SDF:<label> must pick up the value of the SD data item "> <label>".
// v1.07.4 broke label trimming: only one-character labels matched.

static const char SDF_VALUE[] = "1111";

// Read the SD data block and return the value found for label
static std::string read_sdf_value(const std::string &data_block, const char *label)
{
    INCHI_IOSTREAM ios;
    inchi_ios_init(&ios, INCHI_IOS_TYPE_STRING, nullptr);
    inchi_ios_print_nodisplay(&ios, "%s", data_block.c_str());

    char value[MAX_SDF_VALUE + 1] = "";
    char err_str[STR_ERR_LEN] = "";
    SDFileSkipExtraData(&ios, nullptr, nullptr, 0, nullptr, 0, 0,
                        label, value, err_str, 1);

    inchi_ios_close(&ios);
    return value;
}

TEST(test_github_338, label_without_spaces)
{
    EXPECT_EQ(read_sdf_value("> <name>\n1111\n\n$$$$\n", "name"), SDF_VALUE);
}

TEST(test_github_338, label_with_surrounding_spaces)
{
    EXPECT_EQ(read_sdf_value("> < name >\n1111\n\n$$$$\n", "name"), SDF_VALUE);
}

TEST(test_github_338, label_case_insensitive)
{
    EXPECT_EQ(read_sdf_value("> <NAME>\n1111\n\n$$$$\n", "name"), SDF_VALUE);
}

TEST(test_github_338, label_after_other_item)
{
    EXPECT_EQ(read_sdf_value("> <id>\n42\n\n> <name>\n1111\n\n$$$$\n", "name"), SDF_VALUE);
}

TEST(test_github_338, prefix_label_does_not_match)
{
    EXPECT_EQ(read_sdf_value("> <names>\n1111\n\n$$$$\n", "name"), "");
}
