/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of TreeWorker written for Beers: the search reset that keeps
// or rebuilds the node relaxation, and the cap and price of a stock
// heuristic call's sub-MIPs (beers::bnb::StockHeuristicScope).  The members
// of HiGHS origin are in beers/bnb/TreeWorker.cpp.
#include <algorithm>
#include <memory>
#include <utility>

#include "beers/node/node_relaxation_registry.h"
#include "beers/util/det_effort.hpp"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/TreeWorker.h"
