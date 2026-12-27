#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
}

/*
 * MolfileV3000ReadCollections() keeps the offending collection line in a
 * second pointer, line, so that it can be appended to the error message.
 * Every read refills the same growable INCHI_IOS_STRING, and a read that
 * has to grow the buffer frees the old block in inchi_strbuf_update(). When
 * get_V3000_input_line_to_strbuf() fails the reader cleared p but left line
 * pointing into the freed block, and the failure path then wrote into it
 * through dotify_non_printable_chars() (ASan heap-use-after-free at
 * util.c:1401, reached from MakeINCHIFromMolfileText). A collection block
 * that is terminated by a line longer than the buffer, instead of by
 * "END COLLECTION", grows the buffer on the failing read and triggers it.
 *
 * Under an AddressSanitizer build the first case aborts on the unpatched
 * tree; with the fix it returns cleanly. The second case checks that a
 * well-formed collection block is still accepted.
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

/* The line after the collection entry is not an "M  V30 " record and is long
   enough to grow the line buffer, so the failing read frees the old block. */
static const char* molblock_v3000_collection_unterminated = R"(
  repro

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 C 1 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEABS ATOMS=(1 1)
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
)";

static const char* molblock_v3000_collection_plain = R"(
  repro

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 C 1 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEABS ATOMS=(1 1)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
)";

TEST( test_mol_fmt_v3000_collection, unterminated_collection_does_not_use_freed_line )
{
    /* Must not touch freed memory; any return code is acceptable. */
    (void) RunMolfile( molblock_v3000_collection_unterminated );
    SUCCEED();
}

TEST( test_mol_fmt_v3000_collection, well_formed_collection_accepted )
{
    EXPECT_EQ( RunMolfile( molblock_v3000_collection_plain ), mol2inchi_Ret_OKAY );
}
