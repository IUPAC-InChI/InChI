#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
}

/*
 * MolfileV3000ReadCollections reads each collection line into a string
 * buffer that grows as needed. When the next line is longer than the buffer
 * and is not a valid "M  V30 " line, the read reallocates the buffer and then
 * fails, but the local line pointer still pointed at the old buffer. The
 * error path then ran dotify_non_printable_chars() and AddErrorMessage() on
 * that freed memory (ASan heap-use-after-free in MolfileV3000ReadCollections).
 *
 * Under an AddressSanitizer build the first case aborts on the unpatched
 * tree; with the fix the bad collection line is reported as a warning and the
 * structure is still read. The second case checks a well-formed collection
 * block is still accepted.
 */
#include <string>

static int RunMolfile( const char* molblock, std::string* message = nullptr )
{
    char options[] = "";
    inchi_Output output;
    memset( &output, 0, sizeof( output ) );
    int ret = MakeINCHIFromMolfileText( molblock, options, &output );
    if ( message && output.szMessage )
    {
        *message = output.szMessage;
    }
    FreeINCHI( &output );
    return ret;
}

static const char* molblock_v3000_bad_collection_line = R"(
  repro

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 O 1.2 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEABS ATOMS=(1 1)
M  V30XMDLV30/STEABS ATOMS=(1 1) this line is longer than the one before it
M  V30 END COLLECTION
M  V30 END CTAB
M  END
)";

static const char* molblock_v3000_good_collection = R"(
  repro

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 O 1.2 0 0 0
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

TEST( test_mol_fmt_v3000_collection, bad_line_after_collection_entry_is_reported )
{
    std::string message;
    EXPECT_EQ( RunMolfile( molblock_v3000_bad_collection_line, &message ), mol2inchi_Ret_WARNING );
    EXPECT_NE( message.find( "Cannot interpret V3000 collection line(s)" ), std::string::npos );
}

TEST( test_mol_fmt_v3000_collection, good_collection_accepted )
{
    EXPECT_EQ( RunMolfile( molblock_v3000_good_collection ), mol2inchi_Ret_OKAY );
}
