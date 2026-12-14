#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
}

/*
 * A V3000 atom line carries a free-format element symbol. It is read with
 * MolfileV3000ReadField(MOL_FMT_STRING_DATA), which copies nread + 1 bytes
 * into the target while only checking nread <= ATOM_EL_LEN. The atom block
 * reader passed a buffer of exactly ATOM_EL_LEN bytes, so a symbol of
 * ATOM_EL_LEN characters wrote one byte past it (ASan stack-buffer-overflow
 * at mol_fmt3.c:1154). Sizing the buffer to ATOM_EL_LEN + 1 matches the most
 * the reader can write.
 *
 * Under an AddressSanitizer build the first case aborts on the unpatched
 * tree; with the fix it returns cleanly. The second case checks a normal
 * atom symbol is still accepted.
 */
static int RunMolfile( const char* molblock )
{
    char options[] = "";
    inchi_Output output;
    memset( &output, 0, sizeof( output ) );
    int ret = MakeINCHIFromMolfileText( molblock, options, &output );
    FreeINCHI( &output );
    return ret;
}

static const char* molblock_v3000_long_symbol = R"(
  repro

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 ABCDEF 0 0 0 0
M  V30 END ATOM
M  V30 END CTAB
M  END
)";

static const char* molblock_v3000_plain = R"(
  repro

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 END ATOM
M  V30 END CTAB
M  END
)";

TEST( test_mol_fmt_v3000_symbol, long_symbol_does_not_overflow )
{
    /* Must not corrupt memory; any return code is acceptable. */
    (void) RunMolfile( molblock_v3000_long_symbol );
    SUCCEED();
}

TEST( test_mol_fmt_v3000_symbol, plain_symbol_accepted )
{
    EXPECT_EQ( RunMolfile( molblock_v3000_plain ), mol2inchi_Ret_OKAY );
}
