#include <gtest/gtest.h>

#include <string>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
}

/* GitHub issue #287: impossible ring stereo makes libinchi return a warning */

/* bicyclo[3.2.1]octane; bond 2 stereo: 1 = in/out, 6 = out/out */
static std::string Bicyclo321(const char *bond2_stereo)
{
    return std::string(
               "\n"
               "     RDKit          2D\n"
               "\n"
               "  8  9  0  0  0  0  0  0  0  0999 V2000\n"
               "    2.0429   -0.0739    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "    1.2332   -1.3366    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "   -0.2652   -1.2667    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "   -1.6686   -0.7372    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "   -1.5987    0.7612    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "   -0.1441    1.3286    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "    1.3543    1.2587    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "   -0.9538    0.0659    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
               "  1  2  1  0\n"
               "  3  2  1  ") +
           bond2_stereo +
           "\n"
           "  3  4  1  0\n"
           "  4  5  1  0\n"
           "  6  5  1  6\n"
           "  6  7  1  0\n"
           "  6  8  1  0\n"
           "  7  1  1  0\n"
           "  8  3  1  0\n"
           "M  END\n";
}

static int RunInChI(const std::string &molblock, std::string &message)
{
    char options[] = "";
    inchi_Output output = {};

    int ret = MakeINCHIFromMolfileText(molblock.c_str(), options, &output);
    message = output.szMessage ? output.szMessage : "";

    FreeINCHI(&output);
    return ret;
}

TEST(test_github_287, in_out_returns_warning)
{
    std::string message;

    EXPECT_EQ(RunInChI(Bicyclo321("1"), message), inchi_Ret_WARNING);
    EXPECT_NE(message.find("Impossible ring stereo: atoms 3,6"), std::string::npos) << message;
}

TEST(test_github_287, out_out_returns_okay)
{
    std::string message;

    EXPECT_EQ(RunInChI(Bicyclo321("6"), message), inchi_Ret_OKAY);
    EXPECT_EQ(message.find("Impossible ring stereo"), std::string::npos) << message;
}
