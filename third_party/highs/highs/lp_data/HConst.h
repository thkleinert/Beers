/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HConst.h
 * @brief Constants for HiGHS
 */
#ifndef LP_DATA_HCONST_H_
#define LP_DATA_HCONST_H_

#include <cmath>
#include <limits>
#include <string>

#include "util/BeersInt.h"

const std::string kBeersCopyrightStatement =
    "Copyright (c) 2026 under MIT licence terms";

const size_t kBeersSize_tInf = (std::numeric_limits<size_t>::max)();
const BeersInt kBeersIInf = (std::numeric_limits<BeersInt>::max)();
const BeersInt kBeersIInf32 = (std::numeric_limits<int>::max)();
const double kBeersInf = std::numeric_limits<double>::infinity();
const double kBeersUndefined = kBeersInf;
const double kBeersTiny = 1e-14;
const double kBeersMacheps = std::ldexp(1, -52);
// 2^52: doubles of larger magnitude cannot represent fractional parts
const double kBeersInvMacheps = 1 / kBeersMacheps;
const double kBeersZero = 1e-50;
const std::string kBeersOffString = "off";
const std::string kBeersChooseString = "choose";
const std::string kBeersOnString = "on";
const BeersInt kBeersMaxStringLength = 512;
const BeersInt kSimplexConcurrencyLimit = 8;
const double kRunningAverageMultiplier = 0.05;

const double kExcessivelySmallObjectiveCoefficient = 1e-4;
const double kExcessivelyLargeObjectiveCoefficient = 1e6;
const double kExcessivelySmallBoundValue = 1e-4;
const double kExcessivelyLargeBoundValue = 1e6;

const BeersInt kNoThreadInstance = -1;
const bool kAllowDeveloperAssert = false;

enum class BeersLogType { kInfo = 1, kDetailed, kVerbose, kWarning, kError };

enum SimplexScaleStrategy {
  kSimplexScaleStrategyMin = 0,
  kSimplexScaleStrategyOff = kSimplexScaleStrategyMin,  // 0
  kSimplexScaleStrategyChoose,                          // 1
  kSimplexScaleStrategyEquilibration,                   // 2
  kSimplexScaleStrategyForcedEquilibration,             // 3
  kSimplexScaleStrategyMaxValue,                        // 4
  kSimplexScaleStrategyMaxValue015 = kSimplexScaleStrategyMaxValue,
  kSimplexScaleStrategyMaxValue0157 = kSimplexScaleStrategyMaxValue,
  kSimplexScaleStrategyMax = kSimplexScaleStrategyMaxValue
};

enum BeersDebugLevel {
  kBeersDebugLevelNone = 0,
  kBeersDebugLevelCheap,
  kBeersDebugLevelCostly,
  kBeersDebugLevelExpensive,
  kBeersDebugLevelMin = kBeersDebugLevelNone,
  kBeersDebugLevelMax = kBeersDebugLevelExpensive
};

enum class BeersDebugStatus {
  kNotChecked = -1,
  kOk,
  kSmallError,
  kWarning,
  kLargeError,
  kError,
  kExcessiveError,
  kLogicalError,
};

enum BeersAnalysisLevel {
  kBeersAnalysisLevelNone = 0,
  kBeersAnalysisLevelSolverSummaryData = 2,
  kBeersAnalysisLevelSolverRuntimeData = 4,
  kBeersAnalysisLevelNlaData = 16,
  kBeersAnalysisLevelMipTime = 128,
  kBeersAnalysisLevelMin = kBeersAnalysisLevelNone,
  kBeersAnalysisLevelMax =
      kBeersAnalysisLevelSolverSummaryData +
      kBeersAnalysisLevelSolverRuntimeData + kBeersAnalysisLevelNlaData +
      kBeersAnalysisLevelMipTime
};

enum class BeersVarType : uint8_t {
  kContinuous = 0,
  kInteger = 1,
  kSemiContinuous = 2,
  kSemiInteger = 3,
  kImplicitInteger = 4,
};

enum class BeersOptionType { kBool = 0, kInt, kDouble, kString };

enum class BeersInfoType { kInt64 = -1, kInt = 1, kDouble };

enum class BeersRunDataType { kInt64 = -1, kInt = 1, kDouble };

enum OptionOffChooseOn {
  kBeersOptionOff = -1,
  kBeersOptionChoose,
  kBeersOptionOn
};

enum IpxDualizeStrategy {
  kIpxDualizeStrategyOff = kBeersOptionOff,
  kIpxDualizeStrategyChoose = kBeersOptionChoose,
  kIpxDualizeStrategyOn = kBeersOptionOn,
  kIpxDualizeStrategyLukas,
  kIpxDualizeStrategyFilippo,
  kIpxDualizeStrategyMin = kIpxDualizeStrategyOff,
  kIpxDualizeStrategyMax = kIpxDualizeStrategyFilippo,
};

/** SCIP/HiGHS Objective sense */
enum class ObjSense { kMinimize = 1, kMaximize = -1 };

enum class MatrixFormat { kColwise = 1, kRowwise, kRowwisePartitioned };

enum class HessianFormat { kTriangular = 1, kSquare };

enum SolutionStatus {
  kSolutionStatusNone = 0,
  kSolutionStatusInfeasible,
  kSolutionStatusFeasible,
  kSolutionStatusMin = kSolutionStatusNone,
  kSolutionStatusMax = kSolutionStatusFeasible
};

enum BasisValidity {
  kBasisValidityInvalid = 0,
  kBasisValidityValid,
  kBasisValidityMin = kBasisValidityInvalid,
  kBasisValidityMax = kBasisValidityValid
};

enum CentringStatus {
  kCentringStatusNone = 0,
  kCentringStatusFailed,
  kCentringStatusSuccess,
  kCentringStatusMin = kCentringStatusNone,
  kCentringStatusMax = kCentringStatusSuccess
};

const std::string kBeersBasisFileV1 = "v1";  // Deprecated
const std::string kBeersBasisFileV2 = "v2";

enum SolutionStyle {
  kSolutionStyleOldRaw = -1,
  kSolutionStyleRaw = 0,
  kSolutionStylePretty,        // 1;
  kSolutionStyleGlpsolRaw,     // 2;
  kSolutionStyleGlpsolPretty,  // 3;
  kSolutionStyleSparse,        // 4;
  kSolutionStyleMin = kSolutionStyleOldRaw,
  kSolutionStyleMax = kSolutionStyleSparse
};

enum GlpsolCostRowLocation {
  kGlpsolCostRowLocationLast = -2,
  kGlpsolCostRowLocationNone,         // -1
  kGlpsolCostRowLocationNoneIfEmpty,  // 0
  kGlpsolCostRowLocationMin = kGlpsolCostRowLocationLast
};

const std::string kBeersFilenameDefault = "";
const std::string kBeersMinimalColNamePrefix = "c";
const std::string kBeersMinimalrowNamePrefix = "r";
const std::string kBeersUniqueColNamePrefix = "c_ekk";
const std::string kBeersUniquerowNamePrefix = "r_ekk";

enum class BeersPresolveStatus {
  kNotPresolved = -1,
  kNotReduced,
  kInfeasible,
  kUnboundedOrInfeasible,
  kReduced,
  kReducedToEmpty,
  kTimeout,
  kNullError,     // V2.0: Delete since it's not used!
  kOptionsError,  // V2.0: Delete since it's not used!
  kNotSet,
  kOutOfMemory,  // V2.0: Move above kNotSet
};

enum class BeersPostsolveStatus {  // V2.0: Delete if not used!
  kNotPresolved = -1,
  kNoPrimalSolutionError,
  kSolutionRecovered,
  kBasisError
};

enum class BeersModelStatus {
  // NB Add new status values to the end so that int cast of status
  // values is unchanged, since enums are not preserved in some
  // interfaces
  kNotset = 0,
  kLoadError,  // V2.0: Delete since it's not used!
  kModelError,
  kPresolveError,  // V2.0: Delete since it's not used!
  kSolveError,
  kPostsolveError,  // V2.0: Delete if not used! Add to documentation if used
  kModelEmpty,
  kOptimal,
  kInfeasible,
  kUnboundedOrInfeasible,
  kUnbounded,
  kObjectiveBound,
  kObjectiveTarget,
  kTimeLimit,
  kIterationLimit,
  // V2.0: put kUnknown after kSolutionLimit and kInterrupt - and then
  // modify kMax
  kUnknown,
  kSolutionLimit,
  kInterrupt,
  kMemoryLimit,
  kBeersInterrupt,
  // MIP stopped gracefully because the open-node storage estimate reached
  // bilevel_max_tree_memory.  Unlike kMemoryLimit (an allocation failure with no
  // solution) this is a limit stop: bounds and incumbent are valid.
  kMemoryStop,
  kMin = kNotset,
  kMax = kMemoryStop
};

enum BeersCallbackType : int {
  kCallbackMin = 0,
  kCallbackLogging = kCallbackMin,    // 0
  kCallbackSimplexInterrupt,          // 1
  kCallbackIpmInterrupt,              // 2
  kCallbackMipSolution,               // 3
  kCallbackMipImprovingSolution,      // 4
  kCallbackMipLogging,                // 5
  kCallbackMipInterrupt,              // 6
  kCallbackMipGetCutPool,             // 7
  kCallbackMipDefineLazyConstraints,  // 8
  kCallbackMipUserSolution,           // 9
  kCallbackMax = kCallbackMipUserSolution,
  kNumCallbackType
};

/** SCIP/CPLEX-like HiGHS basis status for columns and rows. */
enum class BeersBasisStatus : uint8_t {
  kLower =
      0,   // (slack) variable is at its lower bound [including fixed variables]
  kBasic,  // (slack) variable is basic
  kUpper,  // (slack) variable is at its upper bound
  kZero,   // free variable is nonbasic and set to zero
  kNonbasic  // nonbasic with no specific bound information - useful for users
             // and postsolve
};

// Types of LP presolve rules
enum PresolveRuleType : int {
  kPresolveRuleIllegal = -1,
  kPresolveRuleMin = 0,
  kPresolveRuleEmptyRow = kPresolveRuleMin,
  kPresolveRuleSingletonRow,
  kPresolveRuleRedundantRow,
  kPresolveRuleEmptyCol,
  kPresolveRuleFixedCol,
  kPresolveRuleDominatedCol,
  // The remaining rules can be switched off
  kPresolveRuleFirstAllowOff,
  kPresolveRuleForcingRow = kPresolveRuleFirstAllowOff,
  kPresolveRuleForcingCol,
  kPresolveRuleFreeColSubstitution,
  kPresolveRuleDoubletonEquation,
  kPresolveRuleDependentEquations,
  kPresolveRuleDependentFreeCols,
  kPresolveRuleAggregator,
  kPresolveRuleParallelRowsAndCols,
  kPresolveRuleSparsify,
  kPresolveRuleProbing,
  kPresolveRuleEnumeration,
  kPresolveRuleDualFixing,
  kPresolveRuleColStuffing,
  kPresolveRuleInitialSweep,
  kPresolveRuleMax = kPresolveRuleInitialSweep,
  kPresolveRuleLastAllowOff = kPresolveRuleMax,
  kPresolveRuleCount
};

enum MipChooseSubMipRecord : int {
  kMipRecord = -1,
  kChooseRecord,
  kSubMipRecord
};

enum PresolveSolvePostsolveIndex : int {
  kPresolveTime = 0,
  kSolveTime,
  kPostsolveTime,
  kToPresolveSolvePostsolve
};

enum SubSolverIndex : int {
  kFromSubSolver = kToPresolveSolvePostsolve,
  kSubSolverMip = kFromSubSolver,
  kSubSolverDuSimplexBasis,
  kSubSolverDuSimplexNoBasis,
  kSubSolverPrSimplexBasis,
  kSubSolverPrSimplexNoBasis,
  kSubSolverIpx,
  kSubSolverIpxAc,
  kSubSolverSubMip,
  kLastSubSolver = kSubSolverSubMip,
  kToSubSolver = kLastSubSolver + 1
};

// Minimum and default KKT tolerance
const double kMinimumKktTolerance = 1e-10;
const double kDefaultKktTolerance = 1e-7;

// Minimum and default MIP tolerance
const double kMinimumMipTolerance = 1e-10;
const double kDefaultMipTolerance = 1e-6;

// Minimum and default IPM optimality tolerance
const double kMinimumIpmTolerance = 1e-12;
const double kDefaultIpmTolerance = 1e-1 * kDefaultKktTolerance;

// Default and max allowed power-of-two matrix scale factor
const BeersInt kDefaultAllowedMatrixPow2Scale = 20;
const BeersInt kMaxAllowedMatrixPow2Scale = 30;

// Illegal values of num/max/sum infeasibility - used to indicate that true
// values aren't known
const double kBeersIllegalInfeasibilityMeasure = kBeersInf;
const BeersInt kBeersIllegalInfeasibilityCount = -1;

// Illegal values of num/max/sum residual - used to indicate that true
// values aren't known
const double kBeersIllegalResidualMeasure = kBeersInf;
const BeersInt kBeersIllegalResidualCount = -1;

// Illegal values for BeersError - used to indicate that true
// values aren't known
const double kBeersIllegalErrorValue = kBeersInf;
const BeersInt kBeersIllegalErrorIndex = -1;

// Illegal values for complementarity violations used to indicate that true
// values aren't known
const double kBeersIllegalComplementarityViolation = kBeersInf;
const BeersInt kBeersIllegalComplementarityCount = -1;

const double kBeersIllegalDoubleMeasure = -kBeersInf;
const BeersInt kBeersIllegalIntMeasure = -1;

// Maximum upper bound on semi-variables
const double kMaxSemiVariableUpper = 1e5;

// Limit on primal values being realistic
const double kExcessivePrimalValue = 1e25;

// Hash marker for duplicates
const BeersInt kHashIsDuplicate = -1;

// Tolerance values for beersDoubleToString
const double kModelValueToStringTolerance = 1e-15;
const double kBeersSolutionValueToStringTolerance = 1e-13;
const double kGlpsolSolutionValueToStringTolerance = 1e-12;

// Termination link in linked lists
const BeersInt kNoLink = -1;

#endif /* LP_DATA_HCONST_H_ */
