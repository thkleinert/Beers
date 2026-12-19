/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of DebugSolution written for Beers: the row activities of the
// debug solution and the check of a stored conflict against it.  The members
// of HiGHS origin are in beers/bnb/DebugSolution.cpp.
#include "beers/bnb/DebugSolution.h"

#ifdef HIGHS_DEBUGSOL

#include <algorithm>
#include <cstdlib>

#include "lp_data/HighsLpUtils.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"

#endif
