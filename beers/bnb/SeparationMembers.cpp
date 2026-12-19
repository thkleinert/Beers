/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of CutSeparation written for Beers, and the node-depth
// statistics of beers/bnb/SeparationHelpers.h.  The members of HiGHS origin
// are in beers/bnb/CutSeparation.cpp.
#include <algorithm>
#include <cstdio>
#include <cstdlib>

#include "beers/bnb/SeparationHelpers.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/CutSeparation.h"
