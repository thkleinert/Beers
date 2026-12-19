/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of NodeQueue written for Beers: the shared path tree of the
// open nodes (segments, attach and detach, compaction, the split rebuild),
// the side histogram, the shared tally and the index self-check.  The members
// of HiGHS origin are in beers/bnb/NodeQueue.cpp.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <tuple>
#include <unordered_map>

#include "beers/util/env_flag.hpp"
#include "lp_data/HConst.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/NodeQueue.h"
