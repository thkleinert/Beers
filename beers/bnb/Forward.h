// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/Forward.h
 * @brief Forward declarations of the Beers types that the MIP headers of
 * HiGHS origin name.
 */
#ifndef BEERS_BNB_FORWARD_H_
#define BEERS_BNB_FORWARD_H_

namespace beers {
class NodeRelaxation;
namespace bnb {
class TreeSearchDriver;
struct ComplBranchingState;
struct ComplBranchCandidate;
struct LambdaCleanup;
struct LambdaCleanupWorker;
struct LambdaProbe;
struct LambdaProbeWorker;
struct PairModelView;
struct SeparationDiagnostics;
struct ProbePassConfig;
struct ProbePassOutputs;
struct ProbeProof;
struct ReportRows;
struct RootTimingBaseline;
}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_FORWARD_H_
