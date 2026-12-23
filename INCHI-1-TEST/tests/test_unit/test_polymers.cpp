#include <gtest/gtest.h>
#include <string>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
}

/*
* (NaumanUllahKhan :: @nnuk)
* helper function to run the molfiles below as unit tests.
*/
static void ExpectedPolymersInChI(const char* molblock,
                                  const char* expected_inchi,
                                  int expected_retcode)
{
    char options[] = "-Polymers -NPZz";

    inchi_Output output;
    inchi_Output* poutput = &output;
    memset(poutput, 0, sizeof(*poutput));

    int ret = MakeINCHIFromMolfileText(molblock, options, poutput);

    EXPECT_EQ(ret, expected_retcode);
    EXPECT_NE(poutput->szInChI, nullptr);

    if (poutput->szInChI)
    {
        EXPECT_STREQ(poutput->szInChI, expected_inchi);
    }

    FreeINCHI(poutput);
}

/*
* (@nnuk)
* Helper function to verify rejection of invalid polymer structures.
*/
static void ExpectedPolymersError(const char* molblock, const char* expected_error)
{
    char options[] = "-Polymers -NPZz";

    inchi_Output output;
    inchi_Output* poutput = &output;
    memset(poutput, 0, sizeof(*poutput));

    int ret = MakeINCHIFromMolfileText(molblock, options, poutput);

    EXPECT_EQ(ret, mol2inchi_Ret_ERROR);
    EXPECT_EQ(poutput->szInChI, nullptr);
    EXPECT_NE(poutput->szLog, nullptr);

    if (poutput->szLog)
    {
        EXPECT_PRED_FORMAT2(::testing::IsSubstring, expected_error, poutput->szLog);
    }

    FreeINCHI(poutput);
}

/* GitHub issue # 252 */
TEST(test_polymers, test_GHI_252)
{
    const char* molblock = R"(
  ACCLDraw08102613492D

  5  4  0  0  0  0  0  0  0  0999 V2000
    5.9688   -4.0938    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.9916   -3.5032    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.0148   -4.0939    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.0380   -3.5032    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   10.0611   -4.0939    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1 HT
M  SAL   1  3   3   2   4
M  SBL   1  2   1   4
M  SDI   1  4    6.4802   -4.3892    6.4802   -3.2078
M  SDI   1  4    9.5495   -3.2079    9.5495   -4.3892
M  SMT   1 n
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C2H6O2/c3-1-2-4-5/h3H,1-2H2/z101-1-2,4(5-4,3-1)", 0);
}

/* GitHub issue # 254 */
TEST(test_polymers, test_GHI_254)
{
    const char* molblock = R"(
  ACCLDraw08102614222D

 16 15  0  0  0  0  0  0  0  0999 V2000
    2.7188   -5.4688    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    3.7419   -6.0595    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    4.7651   -5.4688    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.7883   -6.0595    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.8114   -5.4688    0.0000 C   0  0  3  0  0  0  0  0  0  0  0  0
    7.8346   -6.0595    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.8578   -5.4688    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.8809   -6.0595    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   10.9041   -5.4688    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    4.7651   -4.2873    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.8114   -4.2873    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.8114   -6.6502    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    5.7883   -3.6966    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    7.8346   -3.6966    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    7.8346   -2.5151    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    8.8578   -4.2873    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
  5  6  1  0  0  0  0
  6  7  1  0  0  0  0
  7  8  1  0  0  0  0
  8  9  1  0  0  0  0
  3 10  2  0  0  0  0
  5 11  1  0  0  0  0
  5 12  1  0  0  0  0
 11 13  2  0  0  0  0
 11 14  1  0  0  0  0
 14 15  1  0  0  0  0
  7 16  2  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1 HT
M  SAL   1 13   3   2   4   5   6   7   8  16  11  13  14  12  10
M  SBL   1  3   1  14   8
M  SDI   1  4    3.2303   -6.3548    3.2303   -5.1734
M  SDI   1  4    7.2439   -3.1058    8.4253   -3.1058
M  SDI   1  4   10.3925   -5.1734   10.3925   -6.3548
M  SMT   1 n
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C6H5O7Zz3/c7-3(11-14)1-6(10,5(9)13-16)2-4(8)12-15/h10H,1-2H2/z101-1-13(14-11,15-12,16-13)", 0);
}

/* GitHub issue # 254 - Four crossing bonds (example 01) */
TEST(test_polymers, test_GHI_254_FourCrossingBonds_01)
{
    const char* molblock = R"(
  ACCLDraw11252614342D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 12 11 1 0 0
M  V30 BEGIN ATOM
M  V30 1 O 6.2813 -5.5313 0 0
M  V30 2 C 7.3041 -4.9407 0 0 CFG=3
M  V30 3 O 7.3041 -3.7592 0 0
M  V30 4 C 8.3273 -5.5314 0 0 CFG=3
M  V30 5 C 9.3505 -4.9407 0 0 CFG=3
M  V30 6 O 8.3273 -6.7129 0 0
M  V30 7 C 9.3505 -3.7592 0 0
M  V30 8 O 10.3736 -5.5314 0 0
M  V30 9 * 5.2581 -4.9405 0 0
M  V30 10 * 11.3968 -4.9407 0 0
M  V30 11 * 9.3505 -7.3036 0 0
M  V30 12 * 6.2809 -3.1685 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 2 4
M  V30 4 1 4 5
M  V30 5 1 4 6
M  V30 6 1 5 7
M  V30 7 1 5 8
M  V30 8 1 1 9
M  V30 9 1 8 10
M  V30 10 1 6 11
M  V30 11 1 3 12
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(8 2 1 3 4 5 7 8 6) XBONDS=(4 8 11 10 9) BRKXYZ=(9 5.77 -
M  V30 -5.83 0 5.77 -4.65 0 0 0 0) BRKXYZ=(9 6.79 -4.05 0 6.79 -2.87 0 -
M  V30 0 0 0) BRKXYZ=(9 8.84 -6.42 0 8.84 -7.6 0 0 0 0) BRKXYZ=(9 -
M  V30 10.89 -4.65 0 10.89 -5.83 0 0 0 0) CONNECT=HT LABEL=n
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";
    /* A warning is expected due to undefined stereochemistry (CFG=3). */
    ExpectedPolymersInChI(molblock, "InChI=1B/C4H6O4Zz4/c1-2(5-9)3(6-10)4(7-11)8-12/h2-4H,1H3/z101-1-8(9-5,10-6,11-7,12-8)", 1);
}

/* GitHub issue # 254 - Four crossing bonds (example 02) */
TEST(test_polymers, test_GHI_254_FourCrossingBonds_02)
{
    const char* molblock = R"(
  ACCLDraw11252614402D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 12 11 1 0 0
M  V30 BEGIN ATOM
M  V30 1 O 4.2595 -5.8957 0 0
M  V30 2 C 5.2824 -5.3052 0 0 CFG=3
M  V30 3 * 3.2367 -5.3052 0 0
M  V30 4 C 6.3052 -5.8957 0 0 CFG=3
M  V30 5 C 7.3281 -5.3052 0 0 CFG=3
M  V30 6 O 8.351 -5.8957 0 0
M  V30 7 * 9.3738 -5.3052 0 0
M  V30 8 O 5.2824 -4.1241 0 0
M  V30 9 C 6.3052 -7.0769 0 0
M  V30 10 O 7.3281 -4.1241 0 0
M  V30 11 * 4.2595 -3.5335 0 0
M  V30 12 * 8.351 -3.5335 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 1 3
M  V30 3 1 2 4
M  V30 4 1 4 5
M  V30 5 1 5 6
M  V30 6 1 6 7
M  V30 7 1 2 8
M  V30 8 1 4 9
M  V30 9 1 5 10
M  V30 10 1 8 11
M  V30 11 1 10 12
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(8 2 8 4 9 5 10 6 1) XBONDS=(4 2 10 11 6) BRKXYZ=(9 3.75 -
M  V30 -6.19 0 3.75 -5.01 0 0 0 0) BRKXYZ=(9 4.77 -4.42 0 4.77 -3.24 0 -
M  V30 0 0 0) BRKXYZ=(9 7.84 -3.24 0 7.84 -4.42 0 0 0 0) BRKXYZ=(9 -
M  V30 8.86 -5.01 0 8.86 -6.19 0 0 0 0) CONNECT=HT LABEL=n
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C4H6O4Zz4/c1-2(3(5-9)6-10)4(7-11)8-12/h2-4H,1H3/z101-1-8(9-5,10-6,11-7,12-8)", 0);
}

/* GitHub issue # 254 - Multiple crossing bonds in a non-SRU unit */
TEST(test_polymers, test_GHI_254_InvalidNonSRU)
{
    const char* molblock = R"(
  GHI254_InvalidNonSRU

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  2  5  1  0  0  0  0
M  STY  1   1 MON
M  SLB  1   1   1
M  SAL   1  2   1   2
M  SBL   1  3   2   3   4
M  END
)";

    ExpectedPolymersError(molblock,
    "Error 9003 (CRU folding and frame shift analysis failed; Unsupported number of crossing bonds in polymer unit)");
}

/* GitHub issue # 254 - Invalid crossing bond endpoints */
TEST(test_polymers, test_GHI_254_InvalidCrossingBondEndpoints)
{
    const char* molblock = R"(
  GHI254_InvalidCrossingBondEndpoints

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  2  5  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1 HT
M  SAL   1  2   1   2
M  SBL   1  3   2   3   1
M  SMT   1 n
M  END
)";

    ExpectedPolymersError(molblock,
    "Error 9032 (CRU folding and frame shift analysis failed; Invalid polymer CRU crossing bond endpoints)");
}

/* GitHub issue # 254 - Crossing bonds sharing an external cap */
TEST(test_polymers, test_GHI_254_DuplicateExternalCap)
{
    const char* molblock = R"(
  GHI254_DuplicateExternalCap

  4  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7500    1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  2  3  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1 HT
M  SAL   1  2   1   2
M  SBL   1  3   2   3   4
M  SMT   1 n
M  END
)";

    ExpectedPolymersError(molblock,
    "Error 9090 (CRU folding and frame shift analysis failed; Invalid polymer CRU surrounding)");
}

/* GitHub issue # 254 - Invariance under atom, bond, SAL and SBL permutation */
TEST(test_polymers, test_GHI_254_PermutationInvariance)
{
    const char* molblock = R"(
  GHI254_PermutationInvariance

 16 15  0  0  0  0  0  0  0  0999 V2000
    8.8578   -4.2873    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    7.8346   -2.5151    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    7.8346   -3.6966    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    5.7883   -3.6966    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.8114   -6.6502    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.8114   -4.2873    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.7651   -4.2873    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   10.9041   -5.4688    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    9.8809   -6.0595    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    8.8578   -5.4688    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.8346   -6.0595    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.8114   -5.4688    0.0000 C   0  0  3  0  0  0  0  0  0  0  0  0
    5.7883   -6.0595    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.7651   -5.4688    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7419   -6.0595    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.7188   -5.4688    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
 10  1  2  0  0  0  0
  3  2  1  0  0  0  0
  6  3  1  0  0  0  0
  6  4  2  0  0  0  0
 12  5  1  0  0  0  0
 12  6  1  0  0  0  0
 14  7  2  0  0  0  0
  9  8  1  0  0  0  0
 10  9  1  0  0  0  0
 11 10  1  0  0  0  0
 12 11  1  0  0  0  0
 13 12  1  0  0  0  0
 14 13  1  0  0  0  0
 15 14  1  0  0  0  0
 16 15  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1 HT
M  SAL   1 13   7   5   3   4   6   1   9  10  11  12  13  15  14
M  SBL   1  3   8   2  15
M  SDI   1  4    3.2303   -6.3548    3.2303   -5.1734
M  SDI   1  4    7.2439   -3.1058    8.4253   -3.1058
M  SDI   1  4   10.3925   -5.1734   10.3925   -6.3548
M  SMT   1 n
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C6H5O7Zz3/c7-3(11-14)1-6(10,5(9)13-16)2-4(8)12-15/h10H,1-2H2/z101-1-13(14-11,15-12,16-13)", 0);
}

/* GitHub issue # 254 - Ladder polymer with four crossing bonds
 * These two ladder polymer representations below document the known
 * bracket-placement dependence of multi-ended SRUs.
 * Rings form between successive repeating units rather than
 * within the individual units.
 * Different InChIs are expected because CRU folding and
 * frame-shift analysis are skipped for multi-ended SRUs.
 */
TEST(test_polymers, test_GHI_254_LadderPolymer_01)
{
    const char* molblock = R"(
  GHI254_LadderPolymer_01

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 9 8 1 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1.5 1.5 0 0
M  V30 2 C 0.0 1.5 0 0
M  V30 3 C 0.0 0.0 0 0
M  V30 4 N 1.5 0.0 0 0
M  V30 5 O 3.0 1.5 0 0
M  V30 6 * -1.5 1.5 0 0
M  V30 7 * -1.5 0.0 0 0
M  V30 8 * 3.0 0.0 0 0
M  V30 9 * 4.5 1.5 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 6 2
M  V30 2 1 2 1
M  V30 3 1 1 5
M  V30 4 1 5 9
M  V30 5 1 2 3
M  V30 6 1 3 7
M  V30 7 1 3 4
M  V30 8 1 4 8
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(5 1 2 3 4 5) XBONDS=(4 1 4 6 8) CONNECT=HT LABEL=n
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C3H5NOZz4/c6-2(1-5-9)3(7)4-8/h2-4H,1H2/z101-1-5(6-2,7-3,8-4,9-5)", 0);
}

/* GitHub issue # 254 - Ladder polymer with shifted repeating-unit boundaries */
TEST(test_polymers, test_GHI_254_LadderPolymer_02)
{
    const char* molblock = R"(
  GHI254_LadderPolymer_02

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 9 8 1 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 1.5 0 0
M  V30 2 C 3.0 0.0 0 0
M  V30 3 C 3.0 1.5 0 0
M  V30 4 N 4.5 0.0 0 0
M  V30 5 O 1.5 1.5 0 0
M  V30 6 * -1.5 1.5 0 0
M  V30 7 * 1.5 0.0 0 0
M  V30 8 * 4.5 1.5 0 0
M  V30 9 * 6.0 0.0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 6 1
M  V30 2 1 1 5
M  V30 3 1 5 3
M  V30 4 1 3 8
M  V30 5 1 3 2
M  V30 6 1 2 7
M  V30 7 1 2 4
M  V30 8 1 4 9
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(5 1 2 3 4 5) XBONDS=(4 1 4 6 8) CONNECT=HT LABEL=n
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C3H5NOZz4/c6-1-5-3(8)2(7)4-9/h2-4H,1H2/z101-1-5(6-1,7-2,8-3,9-4)", 0);
}

/*
 * Verify a four-ended SRU containing an internal aromatic ring.
 * All four crossing bonds and the ring connectivity must be
 * preserved in the generated InChI.
 */
TEST(test_polymers, test_GHI_254_InternalRing)
{
    const char* molblock = R"(GHI254 Four-ended SRU with internal ring
  InChI regression test

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 10 10 1 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1.5000 0.0000 0.0000 0
M  V30 2 C 0.7500 1.2990 0.0000 0
M  V30 3 C -0.7500 1.2990 0.0000 0
M  V30 4 C -1.5000 0.0000 0.0000 0
M  V30 5 C -0.7500 -1.2990 0.0000 0
M  V30 6 C 0.7500 -1.2990 0.0000 0
M  V30 7 * 3.0000 0.0000 0.0000 0
M  V30 8 * 1.5000 2.5980 0.0000 0
M  V30 9 * -3.0000 0.0000 0.0000 0
M  V30 10 * -1.5000 -2.5980 0.0000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 2 1 2
M  V30 2 1 2 3
M  V30 3 2 3 4
M  V30 4 1 4 5
M  V30 5 2 5 6
M  V30 6 1 6 1
M  V30 7 1 1 7
M  V30 8 1 2 8
M  V30 9 1 4 9
M  V30 10 1 5 10
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 0 ATOMS=(6 1 2 3 4 5 6) XBONDS=(4 7 8 9 10) CONNECT=HT LABEL=n
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    const char* expected_inchi = "InChI=1B/C6H2Zz4/c7-3-1-4(8)6(10)2-5(3)9/h1-2H/z101-1-6(7-3,8-4,9-5,10-6)";

    ExpectedPolymersInChI(molblock, expected_inchi, 0);
}

/* GitHub issue #253: Polymer with defined and undefined end groups */
TEST(test_polymers, test_GHI_253)
{
    const char* molblock = R"(
  ACCLDraw11172613002D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 15 15 1 0 0
M  V30 BEGIN ATOM
M  V30 1 N 6.2533 -6.4213 0 0
M  V30 2 C 7.2759 -3.4694 0 0
M  V30 3 C 8.2984 -4.0598 0 0
M  V30 4 C 7.2759 -5.8309 0 0
M  V30 5 C 8.2984 -6.4213 0 0
M  V30 6 * 11.366 -5.8309 0 0
M  V30 7 C 10.3435 -5.2406 0 0
M  V30 8 C 8.2984 -5.2406 0 0 CFG=3
M  V30 9 C 9.3209 -5.8309 0 0 CFG=3
M  V30 10 C 8.2984 -8.7828 0 0
M  V30 11 C 9.3209 -9.3731 0 0
M  V30 12 C 10.3435 -8.7828 0 0
M  V30 13 C 10.3435 -7.6021 0 0
M  V30 14 C 9.3209 -7.0116 0 0
M  V30 15 C 8.2984 -7.6021 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 3 4 1
M  V30 2 1 3 2
M  V30 3 1 8 3
M  V30 4 1 8 4
M  V30 5 1 8 5
M  V30 6 1 7 6
M  V30 7 1 9 7
M  V30 8 1 9 8
M  V30 9 1 14 9
M  V30 10 1 15 10
M  V30 11 2 10 11
M  V30 12 1 11 12
M  V30 13 2 12 13
M  V30 14 1 13 14
M  V30 15 2 14 15
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(8 15 14 13 12 11 10 9 7) XBONDS=(2 8 6) BRKXYZ=(9 8.81 -
M  V30 -6.13 0 8.81 -4.95 0 0 0 0) BRKXYZ=(9 10.85 -4.95 0 10.85 -6.13 -
M  V30 0 0 0 0) CONNECT=HT LABEL=n
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    ExpectedPolymersInChI(molblock, "InChI=1B/C13H16NZz/c1-3-13(2,10-14)12(9-15)11-7-5-4-6-8-11/h4-8,12H,3,9H2,1-2H3/z101-4-9,11-12(13-12,15-9)", 1);
}

/*
 * GHI #255: Support connected copolymer SRUs sharing a crossing
 * bond within a COP unit containing external crossing bonds.
 */
static const char GHI_255_V2000_MOLBLOCK[] = R"(
  ACCLDraw08102614342D

  9  8  0  0  0  0  0  0  0  0999 V2000
    3.7188   -4.9375    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    4.7419   -4.3468    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.7651   -4.9375    0.0000 C   0  0  3  0  0  0  0  0  0  0  0  0
    6.7883   -4.3468    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    7.8114   -4.9375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.8346   -4.3468    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.8578   -4.9375    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   10.8809   -4.3468    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    5.7651   -6.1190    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
  5  6  1  0  0  0  0
  6  7  1  0  0  0  0
  7  8  1  0  0  0  0
  3  9  1  0  0  0  0
M  STY  3   1 SRU   2 SRU   3 COP
M  SLB  3   1   1   2   2   3   3
M  SST  1   3 BLO
M  SCN  3   1 HT    2 HT    3 HT
M  SAL   1  4   3   2   4   9
M  SBL   1  2   1   4
M  SDI   1  4    4.4009   -5.1344    4.4009   -3.9530
M  SDI   1  4    7.1293   -3.9530    7.1293   -5.1344
M  SMT   1 m
M  SAL   2  3   6   5   7
M  SBL   2  2   4   7
M  SDI   2  4    7.5329   -5.3313    7.5329   -4.1499
M  SDI   2  4   10.2613   -4.1499   10.2613   -5.3313
M  SMT   2 n
M  SAL   3  7   3   2   4   5   6   7   9
M  SBL   3  2   1   7
M  SDI   3  4    4.1223   -5.5282    4.1223   -3.9530
M  SDI   3  4   10.6024   -3.7560   10.6024   -5.3313
M  END
)";

TEST(test_polymers, test_GHI_255_V2000)
{
    const char* expected_inchi =
        "InChI=1B/C5H10O2Zz2/c1-5(4-8)6-2-3-7-9/h5H,2-4H2,1H3"
        "/z101-2-3,7(9-7,6-2);101-1,4-6(2-6,8-4);331-1-7(9-7,8-4)";

    /* Warning expected because the input contains undefined stereochemistry. */
    ExpectedPolymersInChI(GHI_255_V2000_MOLBLOCK, expected_inchi, 1);
}

/*
 * GHI #255: Allowing COP units with crossing bonds must not bypass
 * existing crossing-bond and constituent-unit validation.
 */
TEST(test_polymers, test_GHI_255_InvalidCOP)
{
    const std::string original_sbl = "M  SBL   3  2   1   7\n";
    const std::string original_sal = "M  SAL   3  7   3   2   4   5   6   7   9\n";

    const struct
    {
        const char* name;
        const char* sbl;
        const char* sal;
        const char* expected_error;
    } cases[] =
    {
        {
            "OneCrossingBond",
            "M  SBL   3  1   1\n",
            nullptr,
            "Unsupported number of crossing bonds in polymer unit"
        },
        {
            "ThreeCrossingBonds",
            "M  SBL   3  3   1   7   4\n",
            nullptr,
            "Unsupported number of crossing bonds in polymer unit"
        },
        {
            "InternalCrossingBond",
            "M  SBL   3  2   2   7\n",
            nullptr,
            "Invalid polymer CRU crossing bond endpoints"
        },
        {
            "DuplicateCrossingBond",
            "M  SBL   3  2   1   1\n",
            nullptr,
            "Invalid polymer CRU surrounding"
        },
        {
            "SingleConstituentSRU",
            "M  SBL   3  2   1   4\n",
            "M  SAL   3  4   3   2   4   9\n",
            "Polymer COP unit contains a single SRU instead of multiple"
        }
    };

    for (const auto& test_case : cases)
    {
        SCOPED_TRACE(test_case.name);

        std::string molblock = GHI_255_V2000_MOLBLOCK;

        auto pos = molblock.find(original_sbl);
        ASSERT_NE(pos, std::string::npos);

        molblock.replace(pos, original_sbl.size(), test_case.sbl);

        if (test_case.sal)
        {
            pos = molblock.find(original_sal);
            ASSERT_NE(pos, std::string::npos);

            molblock.replace(pos, original_sal.size(), test_case.sal);
        }

        ExpectedPolymersError(molblock.c_str(), test_case.expected_error);
    }
}

/*
 * GHI #255: The V3000 representation of a connected copolymer
 * must generate the same InChI as its V2000 representation.
 */
TEST(test_polymers, test_GHI_255_V3000)
{
    const char* molblock = R"(
  ACCLDraw08102614342D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 9 8 3 0 0
M  V30 BEGIN ATOM
M  V30 1 * 3.7188 -4.9375 0.0000 0
M  V30 2 C 4.7419 -4.3468 0.0000 0
M  V30 3 C 5.7651 -4.9375 0.0000 0 CFG=3
M  V30 4 O 6.7883 -4.3468 0.0000 0
M  V30 5 C 7.8114 -4.9375 0.0000 0
M  V30 6 C 8.8346 -4.3468 0.0000 0
M  V30 7 O 9.8578 -4.9375 0.0000 0
M  V30 8 * 10.8809 -4.3468 0.0000 0
M  V30 9 C 5.7651 -6.1190 0.0000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 3 4
M  V30 4 1 4 5
M  V30 5 1 5 6
M  V30 6 1 6 7
M  V30 7 1 7 8
M  V30 8 1 3 9
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(4 3 2 4 9) XBONDS=(2 1 4) CONNECT=HT LABEL=m
M  V30 2 SRU 2 ATOMS=(3 6 5 7) XBONDS=(2 4 7) CONNECT=HT LABEL=n
M  V30 3 COP 3 ATOMS=(7 3 2 4 5 6 7 9) XBONDS=(2 1 7) -
M  V30 CONNECT=HT SUBTYPE=BLO
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    const char* expected_inchi =
        "InChI=1B/C5H10O2Zz2/c1-5(4-8)6-2-3-7-9/h5H,2-4H2,1H3"
        "/z101-2-3,7(9-7,6-2);101-1,4-6(2-6,8-4);331-1-7(9-7,8-4)";

    /* Warning expected because the input contains undefined stereochemistry. */
    ExpectedPolymersInChI(molblock, expected_inchi, 1);
}

/*
 * GHI #255: Verify invariance under atom, bond and SGroup
 * renumbering and reordering for an asymmetric connected copolymer.
 * Symmetric skeletons are addressed separately in GHI #349.
 */
TEST(test_polymers, test_GHI_255_PermutationInvariance)
{
    const char* molblock = R"(
  GHI255 Permutation Invariance

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 9 8 3 0 0
M  V30 BEGIN ATOM
M  V30 1 C 5.7651 -6.1190 0.0000 0
M  V30 2 * 10.8809 -4.3468 0.0000 0
M  V30 3 O 9.8578 -4.9375 0.0000 0
M  V30 4 C 8.8346 -4.3468 0.0000 0
M  V30 5 C 7.8114 -4.9375 0.0000 0
M  V30 6 O 6.7883 -4.3468 0.0000 0
M  V30 7 C 5.7651 -4.9375 0.0000 0 CFG=3
M  V30 8 C 4.7419 -4.3468 0.0000 0
M  V30 9 * 3.7188 -4.9375 0.0000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 7 1
M  V30 2 1 3 2
M  V30 3 1 4 3
M  V30 4 1 5 4
M  V30 5 1 6 5
M  V30 6 1 7 6
M  V30 7 1 8 7
M  V30 8 1 9 8
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 COP 3 ATOMS=(7 1 3 4 5 6 7 8) XBONDS=(2 2 8) -
M  V30 CONNECT=HT SUBTYPE=BLO
M  V30 2 SRU 2 ATOMS=(3 3 4 5) XBONDS=(2 2 5) CONNECT=HT LABEL=n
M  V30 3 SRU 1 ATOMS=(4 1 6 7 8) XBONDS=(2 5 8) CONNECT=HT LABEL=m
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";

    const char* expected_inchi =
        "InChI=1B/C5H10O2Zz2/c1-5(4-8)6-2-3-7-9/h5H,2-4H2,1H3"
        "/z101-2-3,7(9-7,6-2);101-1,4-6(2-6,8-4);331-1-7(9-7,8-4)";

    /* Warning expected because the input contains undefined stereochemistry. */
    ExpectedPolymersInChI(molblock, expected_inchi, 1);
}

/* GEN and ANY retain their type when the brackets enclose the entire molecule. */
TEST(test_polymers, test_GEN_ANY_V2000)
{
    const std::string structure = R"(Butan-1-ol
  InChI

  5  4  0  0  0  0            999 V2000
    1.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
M  STY  1   1 )";
    const std::string records = R"(
M  SLB  1   1   1
M  SAL   1  5   1   2   3   4   5
M  END
)";

    ExpectedPolymersInChI((structure + "GEN" + records).c_str(),
        "InChI=1B/C4H10O/c1-2-3-4-5/h5H,2-4H2,1H3/z900-1-5", 0);
    ExpectedPolymersInChI((structure + "ANY" + records).c_str(),
        "InChI=1B/C4H10O/c1-2-3-4-5/h5H,2-4H2,1H3/z700-1-5", 0);
}

/* Build a V3000 butan-1-ol molfile with the supplied Sgroup definition. */
static std::string ButanolV3000(const std::string& sgroup)
{
    return R"(Butan-1-ol
  InChI

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 5 4 1 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1 1 0 0
M  V30 2 C 2 0 0 0
M  V30 3 C 3 1 0 0
M  V30 4 C 4 0 0 0
M  V30 5 O 5 1 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 3 4
M  V30 4 1 4 5
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 )" + sgroup + R"(
M  V30 END SGROUP
M  V30 END CTAB
M  END
)";
}

/* GEN ignores connectivity. ANY preserves it and defaults to EU when omitted. */
TEST(test_polymers, test_GEN_ANY_Connectivity)
{
    const struct
    {
        const char* type;
        const char* connection;
        const char* code;
        int retcode;
    } cases[] = {
        {"GEN", "",            "900", 0},
        {"GEN", " CONNECT=EU", "900", 0},
        {"GEN", " CONNECT=HT", "900", 0},
        {"GEN", " CONNECT=HH", "900", 0},
        {"ANY", "",            "703", 1},
        {"ANY", " CONNECT=EU", "703", 0},
        {"ANY", " CONNECT=HT", "701", 0},
        {"ANY", " CONNECT=HH", "702", 0},
    };

    for (const auto& c : cases)
    {
        const std::string sgroup = std::string(c.type)
            + " 1 ATOMS=(2 2 3) XBONDS=(2 1 3)" + c.connection;

        SCOPED_TRACE(sgroup);

        const std::string expected = std::string("InChI=1B/C4H10O/c1-2-3-4-5/h5H,2-4H2,1H3/z")
            + c.code + "-2-3(4-3,1-2)";

        ExpectedPolymersInChI(ButanolV3000(sgroup).c_str(), expected.c_str(), c.retcode);
    }
}

TEST(test_polymers, test_GEN_ANY_BracketPosition)
{
    /* Move the brackets one carbon closer to the hydroxyl group. */
    ExpectedPolymersInChI(ButanolV3000("GEN 1 ATOMS=(2 3 4) XBONDS=(2 2 4)").c_str(),
        "InChI=1B/C4H10O/c1-2-3-4-5/h5H,2-4H2,1H3/z900-3-4(5-4,2-3)", 0);

    ExpectedPolymersInChI(ButanolV3000("ANY 1 ATOMS=(2 3 4) XBONDS=(2 2 4) CONNECT=EU").c_str(),
        "InChI=1B/C4H10O/c1-2-3-4-5/h5H,2-4H2,1H3/z703-3-4(5-4,2-3)", 0);
}

TEST(test_polymers, test_GEN_ANY_SingleCrossingBond)
{
    const char* error = "Unsupported number of crossing bonds in polymer unit";

    ExpectedPolymersError(ButanolV3000("GEN 1 ATOMS=(2 1 2) XBONDS=(1 2)").c_str(), error);
    ExpectedPolymersError(ButanolV3000("ANY 1 ATOMS=(2 1 2) XBONDS=(1 2)").c_str(), error);
}
