#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
}

/*
 * MolfileReadSgroupOfPolymer() reads the three-letter code of an "M  STY" /
 * "M  SST" / "M  SCN" line into the local stmp with
 * MolfileReadField( stmp, 4, MOL_FMT_STRING_DATA, ... ). That reader writes
 * field_len + 1 bytes (MolfileStrnread() terminates at dest[field_len]), so
 * stmp needed five bytes while it was declared as four. When the code is not
 * preceded by a blank, no leading space is skipped and the terminator lands
 * one byte past the buffer.
 *
 * Under an AddressSanitizer build the first three cases abort on the
 * unpatched tree; with the fix they return cleanly. The fourth case checks
 * that a well-formed SRU is still read.
 */
static int RunMolfile( const char* molblock )
{
    char options[] = "-Polymers";
    inchi_Output output;
    memset( &output, 0, sizeof( output ) );
    int ret = MakeINCHIFromMolfileText( molblock, options, &output );
    FreeINCHI( &output );
    return ret;
}

static const char* molblock_sty_no_blank = R"(
  repro

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  STY  1   1SRU
M  END
)";

static const char* molblock_sst_no_blank = R"(
  repro

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SST  1   1ALT
M  END
)";

static const char* molblock_scn_no_blank = R"(
  repro

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1HT
M  END
)";

static const char* molblock_sru = R"(
  repro

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
M  STY  1   1 SRU
M  SLB  1   1   1
M  SCN  1   1 HT
M  SAL   1  2   2   3
M  SBL   1  2   1   3
M  SMT   1 n
M  SDI   1  4    0.5000    0.0000    0.5000    1.0000
M  SDI   1  4    2.5000    0.0000    2.5000    1.0000
M  END
)";

TEST( test_mol_fmt_sgroup_type_code, sty_code_without_leading_blank )
{
    /* Must not corrupt memory; any return code is acceptable. */
    (void) RunMolfile( molblock_sty_no_blank );
    SUCCEED();
}

TEST( test_mol_fmt_sgroup_type_code, sst_code_without_leading_blank )
{
    (void) RunMolfile( molblock_sst_no_blank );
    SUCCEED();
}

TEST( test_mol_fmt_sgroup_type_code, scn_code_without_leading_blank )
{
    (void) RunMolfile( molblock_scn_no_blank );
    SUCCEED();
}

TEST( test_mol_fmt_sgroup_type_code, well_formed_sru_is_accepted )
{
    int ret = RunMolfile( molblock_sru );
    EXPECT_TRUE( ret == inchi_Ret_OKAY || ret == inchi_Ret_WARNING );
}
