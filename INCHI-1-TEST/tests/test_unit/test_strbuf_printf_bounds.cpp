#include <gtest/gtest.h>
#include <cfloat>
#include <climits>
#include <cstdio>
#include <cstring>
#include <string>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichi_io.h"
}

// The string print functions must size the buffer by the real output length.
// "%f" of DBL_MAX takes 316 characters, far more than its width and precision suggest.

static std::string dbl_max_text()
{
    char text[400];
    snprintf(text, sizeof(text), "%f", DBL_MAX);
    return text;
}

static void expect_content(const INCHI_IOS_STRING &s, const std::string &expected)
{
    ASSERT_EQ(s.nUsedLength, (int)expected.size());
    ASSERT_GT(s.nAllocatedLength, s.nUsedLength);
    EXPECT_EQ(s.pStr[s.nUsedLength], '\0');
    EXPECT_EQ(s.pStr, expected);
}

typedef int (*ios_print_func)(INCHI_IOSTREAM *, const char *, ...);

class test_ios_print_bounds : public ::testing::TestWithParam<ios_print_func>
{
};

TEST_P(test_ios_print_bounds, long_double_in_nearly_full_stream)
{
    const std::string filler(32700, 'x');
    INCHI_IOSTREAM ios;
    inchi_ios_init(&ios, INCHI_IOS_TYPE_STRING, NULL);

    ASSERT_EQ(GetParam()(&ios, "%s", filler.c_str()), (int)filler.size());
    EXPECT_EQ(GetParam()(&ios, "%f", DBL_MAX), (int)dbl_max_text().size());
    expect_content(ios.s, filler + dbl_max_text());

    inchi_ios_close(&ios);
}

INSTANTIATE_TEST_SUITE_P(ios, test_ios_print_bounds,
                         ::testing::Values(&inchi_ios_print, &inchi_ios_print_nodisplay, &inchi_ios_eprint));

TEST(test_strbuf_printf_bounds, printf_long_double)
{
    INCHI_IOS_STRING buf;
    ASSERT_EQ(inchi_strbuf_init(&buf, 64, 64), 64);

    EXPECT_EQ(inchi_strbuf_printf(&buf, "%f", DBL_MAX), (int)dbl_max_text().size());
    expect_content(buf, dbl_max_text());

    inchi_strbuf_close(&buf);
}

TEST(test_strbuf_printf_bounds, printf_from_long_double_in_the_middle)
{
    INCHI_IOS_STRING buf;
    ASSERT_EQ(inchi_strbuf_init(&buf, 64, 64), 64);

    inchi_strbuf_printf(&buf, "%s", "0123456789");
    EXPECT_EQ(inchi_strbuf_printf_from(&buf, 4, "%f", DBL_MAX), (int)dbl_max_text().size());
    expect_content(buf, "0123" + dbl_max_text());

    inchi_strbuf_close(&buf);
}

TEST(test_strbuf_printf_bounds, printf_across_allocation_boundary)
{
    INCHI_IOS_STRING buf;
    std::string expected;
    ASSERT_EQ(inchi_strbuf_init(&buf, 8, 8), 8);

    for (int i = 0; i < 100; i++)
    {
        ASSERT_EQ(inchi_strbuf_printf(&buf, "%c", 'a' + i % 26), 1);
        expected += (char)('a' + i % 26);
        expect_content(buf, expected);
    }

    inchi_strbuf_close(&buf);
}

TEST(test_strbuf_printf_bounds, printf_grows_after_reset)
{
    const std::string long_text(200, 'y');
    INCHI_IOS_STRING buf;
    ASSERT_EQ(inchi_strbuf_init(&buf, 64, 64), 64);

    inchi_strbuf_printf(&buf, "%s", "old content");
    inchi_strbuf_reset(&buf);
    EXPECT_EQ(inchi_strbuf_printf(&buf, "%s", long_text.c_str()), (int)long_text.size());
    expect_content(buf, long_text);

    inchi_strbuf_close(&buf);
}

TEST(test_strbuf_printf_bounds, length_overflow_is_an_error)
{
    INCHI_IOS_STRING buf;
    ASSERT_EQ(inchi_strbuf_init(&buf, 64, 64), 64);
    inchi_strbuf_printf(&buf, "%s", "0123456789");

    EXPECT_EQ(inchi_strbuf_update(&buf, INT_MAX), -1);
    EXPECT_EQ(inchi_strbuf_printf_from(&buf, INT_MAX - 2, "%s", "abc"), -1);

    EXPECT_EQ(buf.nAllocatedLength, 64);
    expect_content(buf, "0123456789");

    inchi_strbuf_close(&buf);
}
