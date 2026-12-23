#include <gtest/gtest.h>

#include <string>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/inchi_api.h"
}

/*
 * InchiToInchiAtom() reads the /rB: bond list of an AuxInfo string and stored
 * each bond with k = atom[i].num_bonds++ (k2 for the reciprocal) without
 * checking the count against MAXVAL, the fixed size of neighbor[]/bond_type[]/
 * bond_stereo[] in inchi_Atom. An atom declared with more than MAXVAL bonds
 * therefore writes past those arrays. The Molfile reader (mol2atom.c) already
 * rejects an atom with more than MAXVAL bonds; the AuxInfo reader did not.
 *
 * Build a star whose central (last) atom carries `degree` single bonds and
 * confirm MAXVAL bonds are accepted while MAXVAL + 1 are rejected.
 */
static std::string MakeStarAuxInfo( int degree )
{
    int natoms = degree + 2;  /* hub (last atom) + `degree` leaves + atom #1 */
    int hub = natoms;         /* 1-based number of the last atom */
    std::string s = "AuxInfo=1/0/N:";
    for (int i = 1; i <= natoms; i++)
    {
        if (i > 1) s += ",";
        s += std::to_string( i );
    }
    s += "/rA:" + std::to_string( natoms );
    for (int i = 0; i < natoms; i++) s += "C";
    s += "/rB:";
    /* one ';'-terminated group per atom index 1..natoms-1; leaves bond to the
       hub, the hub's own group (the last one) is empty */
    for (int i = 1; i <= natoms - 1; i++)
    {
        if (i <= natoms - 2) s += "s" + std::to_string( hub );
        s += ";";
    }
    s += "/rC:";
    for (int i = 0; i < natoms; i++) s += std::to_string( i ) + ",0,0;";
    return s;
}

static int RunAuxInfo( const std::string& auxinfo )
{
    inchi_Input inp;
    InchiInpData data;
    std::string buf = auxinfo;

    memset( &inp, 0, sizeof( inp ) );
    memset( &data, 0, sizeof( data ) );
    data.pInp = &inp;

    int ret = Get_inchi_Input_FromAuxInfo( &buf[0], 0, 0, &data );
    Free_inchi_Input( &inp );
    return ret;
}

TEST( test_auxinfo_bond_count, maxval_bonds_accepted )
{
    EXPECT_EQ( RunAuxInfo( MakeStarAuxInfo( MAXVAL ) ), inchi_Ret_OKAY );
}

TEST( test_auxinfo_bond_count, over_maxval_bonds_rejected )
{
    EXPECT_EQ( RunAuxInfo( MakeStarAuxInfo( MAXVAL + 1 ) ), inchi_Ret_ERROR );
}
