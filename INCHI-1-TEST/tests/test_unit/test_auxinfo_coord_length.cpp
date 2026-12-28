#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/mode.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inpdef.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichi_io.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/readinch.h"
}

/*
 * The AuxInfo readers store the text of each /rC: coordinate in a MOL_COORD,
 * whose three coordinates are fixed LEN_COORD-byte columns (CleanOrigCoord()
 * reads them back that way). The end of a coordinate token comes from
 * inchi_strtod(), so its length is whatever the AuxInfo says: a coordinate
 * written with enough digits runs past the column and past the MOL_COORD.
 *
 * Under an AddressSanitizer build both long-coordinate cases below abort on
 * the unpatched tree with a heap-buffer-overflow WRITE; with the copy bounded
 * to LEN_COORD they return cleanly. The last case is the positive control:
 * coordinates that fit are still parsed and stored unchanged.
 */

static const char AUXINFO_LONG_COORD[] =
    "AuxInfo=1/0/N:1/rA:1C/rB:/rC:0,0,0.00000000000000000001;";

static const char AUXINFO_PLAIN_COORDS[] =
    "AuxInfo=1/0/N:1,2/rA:2CC/rB:s1;/rC:0,0,0;1.5,0,0;";

static int RunAuxInfo( const char* auxinfo, inchi_Input* inp )
{
    char buf[256];
    InchiInpData data;

    snprintf( buf, sizeof( buf ), "%s", auxinfo );
    memset( inp, 0, sizeof( *inp ) );
    memset( &data, 0, sizeof( data ) );
    data.pInp = inp;

    return Get_inchi_Input_FromAuxInfo( buf, 0, 0, &data );
}

TEST( test_auxinfo_coord_length, long_coordinate_does_not_overflow )
{
    inchi_Input inp;

    /* Must not corrupt memory; any return code is acceptable. */
    (void) RunAuxInfo( AUXINFO_LONG_COORD, &inp );
    Free_inchi_Input( &inp );
    SUCCEED();
}

TEST( test_auxinfo_coord_length, long_coordinate_does_not_overflow_in_inp_atom )
{
    INCHI_IOSTREAM inp_stream;
    inp_ATOM* at = NULL;
    MOL_COORD* szCoord = NULL;
    int num_dimensions = 0, num_bonds = 0, err = 0;
    INCHI_MODE inp_atom_flags = 0;
    unsigned long id = 0;

    inchi_ios_init( &inp_stream, INCHI_IOS_TYPE_STRING, NULL );
    inchi_ios_print_nodisplay( &inp_stream, "%s\n", AUXINFO_LONG_COORD );

    /* Must not corrupt memory; any return code is acceptable. */
    (void) InchiToInpAtom( &inp_stream, &szCoord, 0, 0, INPUT_INCHI_PLAIN,
                           &at, NORMALLY_ALLOWED_INP_MAX_ATOMS,
                           &num_dimensions, &num_bonds,
                           NULL, NULL, &id, &inp_atom_flags, &err, NULL );

    inchi_free( szCoord );
    inchi_free( at );
    inchi_ios_close( &inp_stream );
    SUCCEED();
}

TEST( test_auxinfo_coord_length, coordinates_that_fit_are_kept )
{
    inchi_Input inp;

    EXPECT_EQ( RunAuxInfo( AUXINFO_PLAIN_COORDS, &inp ), inchi_Ret_OKAY );
    ASSERT_EQ( inp.num_atoms, 2 );
    EXPECT_DOUBLE_EQ( inp.atom[0].x, 0.0 );
    EXPECT_DOUBLE_EQ( inp.atom[1].x, 1.5 );
    Free_inchi_Input( &inp );
}
