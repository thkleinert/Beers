/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of NodeSearch written for Beers: the node relaxation it solves
// through, the node LP load and the leaf completion, the conflict context,
// the local queue of open nodes, and the Beers steps of evaluateNode (the
// pinned upper limits, the node solve through the relaxation, the lambda
// probe's tally of the node solve and its pin round, the leaf) and of
// branch (the pairs of a node LP the engine left unanswered, the closure or
// recovery of a node left without a branching, the node whose LP no method
// solves, the start kept for the child).  The members of HiGHS origin are in
// beers/bnb/NodeSearch.cpp.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <numeric>

#include "beers/util/feature_controls.h"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/LambdaProbe.h"
#include "beers/node/default_node_relaxation.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsDomainChange.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/NodeSearch.h"

using namespace beers::bnb;
