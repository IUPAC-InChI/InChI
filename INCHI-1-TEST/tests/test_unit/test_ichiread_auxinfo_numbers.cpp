#include <cstring>
#include <gtest/gtest.h>

extern "C"
{
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichitime.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichicant.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichi_io.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichimain.h"
#include "../../../INCHI-1-SRC/INCHI_BASE/src/ichirvrs.h"

    int ReadInChICoord(INCHI_IOSTREAM *pInp,
                       SEGM_LINE *pLine,
                       int *pState,
                       INChI *pInpInChI[INCHI_NUM][TAUT_NUM],
                       int nNumComponents[INCHI_NUM][TAUT_NUM]);
}

/* The InChI declares one component; the components that follow it in the array
   stand in for whatever lies past the end of the real pInpInChI[] allocation. */
enum { NUM_DECLARED = 1, NUM_ALLOCATED = 4, NUM_ATOMS = 3, NUM_SPARE = NUM_ALLOCATED - NUM_DECLARED };

/* Canonical numbers of the spare components, poisoned so that a store the
   parser makes past the declared component is visible. */
static const AT_NUMB SPARE_NUMBERS[2 * NUM_ATOMS] = { 11, 12, 13, 14, 15, 16 };

struct AuxInfoResult
{
    int ret;
    int declared_has_numbers;
    AT_NUMB declared[2 * NUM_ATOMS];
    AT_NUMB spare[NUM_SPARE][2 * NUM_ATOMS];
};

static AuxInfoResult ReadAuxInfo(const char *auxinfo)
{
    INChI component[NUM_ALLOCATED];
    AT_NUMB *spare[NUM_SPARE];
    INChI *pInpInChI[INCHI_NUM][TAUT_NUM];
    int nNumComponents[INCHI_NUM][TAUT_NUM];
    SEGM_LINE Line;
    INCHI_IOSTREAM stream;
    AuxInfoResult result;
    int pState = 0;
    int i;

    memset(component, 0, sizeof(component));
    memset(pInpInChI, 0, sizeof(pInpInChI));
    memset(nNumComponents, 0, sizeof(nNumComponents));
    memset(&Line, 0, sizeof(Line));
    memset(&result, 0, sizeof(result));

    for (i = 0; i < NUM_ALLOCATED; i++)
    {
        component[i].nNumberOfAtoms = NUM_ATOMS;
    }
    for (i = 0; i < NUM_SPARE; i++)
    {
        spare[i] = (AT_NUMB *) inchi_calloc(2 * NUM_ATOMS, sizeof(spare[0][0]));
        memcpy(spare[i], SPARE_NUMBERS, sizeof(SPARE_NUMBERS));
        component[NUM_DECLARED + i].nPossibleLocationsOfIsotopicH = spare[i];
    }

    pInpInChI[INCHI_BAS][TAUT_YES] = component;
    nNumComponents[INCHI_BAS][TAUT_YES] = NUM_DECLARED;

    inchi_ios_init(&stream, INCHI_IOS_TYPE_STRING, NULL);
    inchi_ios_print(&stream, "%-s", auxinfo);

    result.ret = ReadInChICoord(&stream, &Line, &pState, pInpInChI, nNumComponents);

    result.declared_has_numbers = NULL != component[0].nPossibleLocationsOfIsotopicH;
    if (result.declared_has_numbers)
    {
        memcpy(result.declared, component[0].nPossibleLocationsOfIsotopicH,
               sizeof(result.declared));
        inchi_free(component[0].nPossibleLocationsOfIsotopicH);
    }
    for (i = 0; i < NUM_SPARE; i++)
    {
        memcpy(result.spare[i], spare[i], sizeof(SPARE_NUMBERS));
        inchi_free(spare[i]);
    }
    if (Line.str)
    {
        inchi_free(Line.str);
    }
    inchi_ios_close(&stream);

    return result;
}

static void ExpectSpareComponentsIntact(const AuxInfoResult &result)
{
    for (int i = 0; i < NUM_SPARE; i++)
    {
        EXPECT_EQ(0, memcmp(result.spare[i], SPARE_NUMBERS, sizeof(SPARE_NUMBERS)))
            << "component " << NUM_DECLARED + i << " was written to";
    }
}

TEST(test_ichiread_auxinfo_numbers, stores_numbers_of_the_declared_component)
{
    AuxInfoResult result = ReadAuxInfo("AuxInfo=1/0/N:3,2,1\n");

    ASSERT_TRUE(result.declared_has_numbers);
    /* non-isotopic numbering is stored in the second half of the array */
    EXPECT_EQ(3, result.declared[NUM_ATOMS]);
    EXPECT_EQ(2, result.declared[NUM_ATOMS + 1]);
    EXPECT_EQ(1, result.declared[NUM_ATOMS + 2]);
    ExpectSpareComponentsIntact(result);
}

TEST(test_ichiread_auxinfo_numbers, rejects_more_groups_than_components)
{
    ExpectSpareComponentsIntact(ReadAuxInfo("AuxInfo=1/0/N:3,2,1;3,2,1\n"));
    ExpectSpareComponentsIntact(ReadAuxInfo("AuxInfo=1/0/N:3,2,1;3,2,1;3,2,1\n"));
}

TEST(test_ichiread_auxinfo_numbers, rejects_abbreviation_past_last_component)
{
    ExpectSpareComponentsIntact(ReadAuxInfo("AuxInfo=1/0/N:3,2,1/I:3m\n"));
}
