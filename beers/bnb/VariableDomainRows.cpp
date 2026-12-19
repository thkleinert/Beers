/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of VariableDomain for the rows: row-bound changes, the scan of a
// row whose two sides both propagate, the anchored scans of long rows with
// their shadow check, and the test whether an upper-bound change makes a
// row infeasible.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <queue>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/PropagationPreTests.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/CutSafety.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/BranchAndBoundData.h"

using namespace beers::bnb;

