/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of Presolver written for Beers: the dual-side implied-bound tests,
// the capacity guards, the deferred equation reinserts, the column pair
// index, the dual-fixing exemption under complementarity and the loop time
// limit; with the counters of the complementarity presolve that the MIP log
// reports. The complementarity presolve is in PresolveComplTighten.cpp,
// PresolveComplRelease.cpp and PresolveComplProbing.cpp, the strong-duality
// template veto on merges in PresolveSdTemplateVeto.cpp. The forked
// beers/presolve/Presolver.cpp keeps the upstream members.
#include "beers/presolve/Presolver.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/lp_data/Highs.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/MipTimer.h"
#include "beers/presolve/PostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"
#include "beers/presolve/PresolveTiming.h"
#include "beers/presolve/PresolverInternal.h"

using namespace beers::bnb;

namespace presolve {

}  // namespace presolve
