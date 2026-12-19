/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of LpRelaxation written for Beers: the views and settings of
// the LP on its solver object, the solve request and its dispatch, the probe
// checkpoints of the Beers LP, the free sides kept from the model, column
// bound edits, row-bound modification tests and the coupling statistics.
// The face-canonical point is in LpRelaxationFace.cpp, the root LP race in
// LpRelaxationRootRace.cpp; the members of HiGHS origin are in
// beers/bnb/LpRelaxation.cpp.
#include "beers/bnb/LpRelaxation.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/feature_controls.h"
#include "beers/util/env_flag.hpp"
#include "beers/lp_iface/BeersHighsConversions.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "lp_data/HighsSolve.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/TreeWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "simplex/SimplexConst.h"
#include "util/HighsCDouble.h"
#include "beers/util/CondVarWait.h"
#include "util/HighsHash.h"
