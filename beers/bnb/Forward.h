/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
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
