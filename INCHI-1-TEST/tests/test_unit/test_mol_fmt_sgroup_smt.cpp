#include <gtest/gtest.h>

#include <string>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
}

/*
 * MolfileReadSgroupOfPolymer() reads the subscript of an "M  SMT" line into an
 * 81 byte local and strcpy's it into MOL_FMT_SGROUP::smt, which is char[80].
 * A subscript of exactly 80 characters puts the terminator one byte past smt[],
 * on the first byte of the INT_ARRAY alist that follows it, so the Sgroup atom
 * list is afterwards read and freed through a displaced pointer. The V3000
 * LABEL= reader bounds the same field already.
 *
 * The 80 character case aborts under AddressSanitizer on the unpatched tree
 * (heap-buffer-overflow READ in SetExtOrigAtDataByMolfileExtInput,
 * mol2atom.c:1509). With the fix the subscript is truncated to 79 characters
 * and the molfile reads as if it had carried a 79 character subscript.
 */
static int RunMolfile( const char* molblock, std::string& inchi )
{
    char options[] = "-Polymers";
    inchi_Output output;
    memset( &output, 0, sizeof( output ) );
    int ret = MakeINCHIFromMolfileText( molblock, options, &output );
    inchi = output.szInChI ? output.szInChI : "";
    FreeINCHI( &output );
    return ret;
}

/* 15-atom SRU, subscript of exactly 80 characters (one past smt[80]) */
static const char* molblock_smt80 = R"(
  repro

 15 14  0  0  0  0  0  0  0  0999 V2000
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   10.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   11.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   12.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   13.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   14.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   15.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
  5  6  1  0  0  0  0
  6  7  1  0  0  0  0
  7  8  1  0  0  0  0
  8  9  1  0  0  0  0
  9 10  1  0  0  0  0
 10 11  1  0  0  0  0
 11 12  1  0  0  0  0
 12 13  1  0  0  0  0
 13 14  1  0  0  0  0
 14 15  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SAL   1 15   1   2   3   4   5   6   7   8   9  10  11  12  13  14  15
M  SMT   1nnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnn
M  END
)";

/* the same, with a subscript of 79 characters */
static const char* molblock_smt79 = R"(
  repro

 15 14  0  0  0  0  0  0  0  0999 V2000
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   10.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   11.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   12.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   13.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   14.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   15.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
  5  6  1  0  0  0  0
  6  7  1  0  0  0  0
  7  8  1  0  0  0  0
  8  9  1  0  0  0  0
  9 10  1  0  0  0  0
 10 11  1  0  0  0  0
 11 12  1  0  0  0  0
 12 13  1  0  0  0  0
 13 14  1  0  0  0  0
 14 15  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SAL   1 15   1   2   3   4   5   6   7   8   9  10  11  12  13  14  15
M  SMT   1nnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnn
M  END
)";

TEST( test_mol_fmt_sgroup_smt, subscript_of_80_chars_is_accepted )
{
    std::string inchi;
    int ret = RunMolfile( molblock_smt80, inchi );
    EXPECT_TRUE( ret == inchi_Ret_OKAY || ret == inchi_Ret_WARNING );
}

TEST( test_mol_fmt_sgroup_smt, subscript_of_80_chars_reads_as_79 )
{
    std::string inchi80, inchi79;
    int ret80 = RunMolfile( molblock_smt80, inchi80 );
    int ret79 = RunMolfile( molblock_smt79, inchi79 );
    EXPECT_EQ( ret80, ret79 );
    EXPECT_EQ( inchi80, inchi79 );
}
