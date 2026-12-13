/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersLpUtils.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef LP_DATA_BEERSLPUTILS_H_
#define LP_DATA_BEERSLPUTILS_H_

#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/BeersInfo.h"
#include "lp_data/BeersLp.h"
#include "lp_data/BeersStatus.h"
#include "util/BeersUtils.h"

// class BeersLp;
struct SimplexScale;
struct BeersBasis;
struct BeersSolution;
class BeersOptions;

using std::vector;

void writeBasisFile(FILE*& file, const BeersOptions& options, const BeersLp& lp,
                    const BeersBasis& basis);

BeersStatus getIndexFromName(
    const BeersLogOptions& log_options, std::string& from_method,
    const bool is_column, const std::string& name,
    const std::unordered_map<std::string, int>& name2index, BeersInt& index,
    const std::vector<std::string>& names);

BeersStatus readBasisStream(const BeersLogOptions& log_options, BeersLp& lp,
                            BeersBasis& basis, std::ifstream& in_file);

// Methods taking BeersLp as an argument
BeersStatus assessLp(BeersLp& lp, const BeersOptions& options);

bool lpDimensionsOk(const std::string& message, const BeersLp& lp,
                    const BeersLogOptions& log_options);

BeersStatus assessCosts(const BeersOptions& options, const BeersInt ml_col_os,
                        const BeersIndexCollection& index_collection,
                        vector<double>& cost, bool& has_infinite_cost,
                        const double infinite_cost);

BeersStatus assessBounds(const BeersOptions& options, const char* type,
                         const BeersInt ml_ix_os,
                         const BeersIndexCollection& index_collection,
                         vector<double>& lower, vector<double>& upper,
                         const double infinite_bound,
                         const BeersVarType* integrality = nullptr);

BeersStatus cleanBounds(const BeersOptions& options, BeersLp& lp);

BeersStatus userScaleLp(BeersLp& lp, BeersUserScaleData& data,
                        const BeersLogOptions& log_options);

void userScaleLp(BeersLp& lp, BeersUserScaleData& data,
                 const bool apply = true);

void userScaleCosts(const vector<BeersVarType>& integrality,
                    vector<double>& cost, BeersUserScaleData& data,
                    const bool apply = true);

void userScaleColBounds(const vector<BeersVarType>& integrality,
                        vector<double>& lower, vector<double>& upper,
                        BeersUserScaleData& data, const bool apply = true);

void userScaleRowBounds(vector<double>& lower, vector<double>& upper,
                        BeersUserScaleData& data, const bool apply = true);

void userScaleMatrix(const vector<BeersVarType>& integrality,
                     BeersSparseMatrix& matrix, BeersUserScaleData& data,
                     const bool apply = true);

BeersStatus userScaleStatus(const BeersLogOptions& log_options,
                            const BeersUserScaleData& data);

BeersStatus assessSemiVariables(BeersLp& lp, const BeersOptions& options,
                                bool& made_semi_variable_mods);
void relaxSemiVariables(BeersLp& lp, bool& made_semi_variable_mods);

bool activeModifiedUpperBounds(const BeersOptions& options, const BeersLp& lp,
                               const std::vector<double>& col_value);

bool considerScaling(const BeersOptions& options, BeersLp& lp);
void scaleLp(const BeersOptions& options, BeersLp& lp,
             const bool force_scaling = false);
bool equilibrationScaleMatrix(const BeersOptions& options, BeersLp& lp,
                              const BeersInt use_scale_strategy);
bool maxValueScaleMatrix(const BeersOptions& options, BeersLp& lp,
                         const BeersInt use_scale_strategy);

BeersStatus applyScalingToLpCol(BeersLp& lp, const BeersInt col,
                                const double colScale);

BeersStatus applyScalingToLpRow(BeersLp& lp, const BeersInt row,
                                const double rowScale);

void unscaleSolution(BeersSolution& solution, const BeersScale& scale);

void appendColsToLpVectors(BeersLp& lp, const BeersInt num_new_col,
                           const vector<double>& colCost,
                           const vector<double>& colLower,
                           const vector<double>& colUpper);

void appendRowsToLpVectors(BeersLp& lp, const BeersInt num_new_row,
                           const vector<double>& rowLower,
                           const vector<double>& rowUpper);

void deleteScale(vector<double>& scale,
                 const BeersIndexCollection& index_collection);

void changeLpMatrixCoefficient(BeersLp& lp, const BeersInt row,
                               const BeersInt col, const double new_value,
                               const bool zero_new_value);

BeersStatus changeLpIntegrality(BeersLp& lp,
                                const BeersIndexCollection& index_collection,
                                const vector<BeersVarType>& new_integrality,
                                const BeersOptions options);

void changeLpCosts(BeersLp& lp, const BeersIndexCollection& index_collection,
                   const vector<double>& new_col_cost,
                   const double infinite_cost);

void changeLpColBounds(BeersLp& lp,
                       const BeersIndexCollection& index_collection,
                       const vector<double>& new_col_lower,
                       const vector<double>& new_col_upper);

void changeLpRowBounds(BeersLp& lp,
                       const BeersIndexCollection& index_collection,
                       const vector<double>& new_row_lower,
                       const vector<double>& new_row_upper);

void changeBounds(vector<double>& lower, vector<double>& upper,
                  const BeersIndexCollection& index_collection,
                  const vector<double>& new_lower,
                  const vector<double>& new_upper);

/**
 * @brief Report the data of an LP
 */
void reportLp(const BeersLogOptions& log_options,
              const BeersLp& lp,  //!< LP whose data are to be reported
              const BeersLogType report_level = BeersLogType::kInfo
              //!< INFO => scalar [dimensions];
              //!< DETAILED => vector[costs/bounds];
              //!< VERBOSE => vector+matrix
);
/**
 * @brief Report the brief data of an LP
 */
void reportLpBrief(const BeersLogOptions& log_options,
                   const BeersLp& lp  //!< LP whose data are to be reported
);
/**
 * @brief Report the data of an LP
 */
void reportLpDimensions(const BeersLogOptions& log_options,
                        const BeersLp& lp  //!< LP whose data are to be reported
);
/**
 * @brief Report the data of an LP
 */
void reportLpObjSense(const BeersLogOptions& log_options,
                      const BeersLp& lp  //!< LP whose data are to be reported
);
/**
 * @brief Report the data of an LP
 */
void reportLpColVectors(const BeersLogOptions& log_options,
                        const BeersLp& lp  //!< LP whose data are to be reported
);
/**
 * @brief Report the data of an LP
 */
void reportLpRowVectors(const BeersLogOptions& log_options,
                        const BeersLp& lp  //!< LP whose data are to be reported
);
/**
 * @brief Report the data of an LP
 */
void reportLpColMatrix(const BeersLogOptions& log_options,
                       const BeersLp& lp  //!< LP whose data are to be reported
);

void reportMatrix(const BeersLogOptions& log_options,
                  const std::string& message, const BeersInt num_col,
                  const BeersInt num_nz, const BeersInt* start,
                  const BeersInt* index, const double* value);

// Get the number of integer-valued columns in the LP
BeersInt getNumInt(const BeersLp& lp);

// Get the bounds for a contiguous set of rows
void getLpRowBounds(const BeersLp& lp, const BeersInt from_row,
                    const BeersInt to_row, double* XrowLower,
                    double* XrowUpper);

// Analyse the data in an LP problem

BeersStatus readSolutionFile(const std::string& filename,
                             const BeersOptions& options, BeersLp& lp,
                             BeersBasis& basis, BeersSolution& solution,
                             const BeersInt style);

BeersStatus readSolutionFileErrorReturn(std::ifstream& in_file);
BeersStatus readSolutionFileReturn(const BeersStatus status,
                                   BeersSolution& solution, BeersBasis& basis,
                                   const BeersSolution& read_solution,
                                   const BeersBasis& read_basis,
                                   std::ifstream& in_file);
bool readSolutionFileIgnoreLineOk(std::ifstream& in_file);
bool readSolutionFileKeywordLineOk(std::string& keyword,
                                   std::ifstream& in_file);
bool readSolutionFileHashKeywordIntLineOk(std::string& hash,
                                          std::string& keyword,
                                          std::string& value_string,
                                          BeersInt& value,
                                          std::ifstream& in_file);
bool readSolutionFileIdIgnoreLineOk(std::string& id, std::ifstream& in_file);
bool readSolutionFileIdDoubleLineOk(std::string& id, double& value,
                                    std::ifstream& in_file);
bool readSolutionFileIdDoubleIntLineOk(std::string& id, double& value,
                                       BeersInt& index, std::ifstream& in_file);

void assessColPrimalSolution(const BeersOptions& options, const double primal,
                             const double lower, const double upper,
                             const BeersVarType type, double& col_infeasibility,
                             double& integer_infeasibility);

BeersStatus assessLpPrimalSolution(const std::string& message,
                                   const BeersOptions& options,
                                   const BeersLp& lp,
                                   const BeersSolution& solution, bool& valid,
                                   bool& integral, bool& feasible);

BeersStatus calculateRowValuesQuad(const BeersLp& lp,
                                   const std::vector<double>& col_value,
                                   std::vector<double>& row_value,
                                   const BeersInt report_row = -1);
BeersStatus calculateRowValuesQuad(const BeersLp& lp, BeersSolution& solution,
                                   const BeersInt report_row = -1);

BeersStatus calculateColDualsQuad(const BeersLp& lp, BeersSolution& solution);

bool isColDataNull(const BeersLogOptions& log_options,
                   const double* usr_col_cost, const double* usr_col_lower,
                   const double* usr_col_upper);
bool isRowDataNull(const BeersLogOptions& log_options,
                   const double* usr_row_lower, const double* usr_row_upper);
bool isMatrixDataNull(const BeersLogOptions& log_options,
                      const BeersInt* usr_matrix_start,
                      const BeersInt* usr_matrix_index,
                      const double* usr_matrix_value);

void reportPresolveReductions(const BeersLogOptions& log_options,
                              BeersPresolveStatus presolve_status,
                              const BeersLp& lp, const BeersLp& presolved_lp);

bool isLessInfeasibleDSECandidate(const BeersLogOptions& log_options,
                                  const BeersLp& lp);

BeersLp withoutSemiVariables(const BeersLp& lp, BeersSolution& solution,
                             const double mip_feasibility_tolerance);

// Get subvectors from data structure of data0, data1, data2 and
// matrix, where the storage of the matrix is compatible with the
// vectors to be extracted from it
//
// Data to be extracted is given by sub_* being nullpointer
//
// * cost, lower and upper bounds for columns, and column-wise LP constraint
// matrix
//
// * lower and upper bounds for rows, and row-wise LP constraint
// * matrix. "cost" is nullptr, and so must be sub_vector_data0
//
void getSubVectors(const BeersIndexCollection& index_collection,
                   const BeersInt data_dim, const double* data0,
                   const double* data1, const double* data2,
                   const BeersSparseMatrix& matrix, BeersInt& num_sub_vector,
                   double* sub_vector_data0, double* sub_vector_data1,
                   double* sub_vector_data2, BeersInt& sub_matrix_num_nz,
                   BeersInt* sub_matrix_start, BeersInt* sub_matrix_index,
                   double* sub_matrix_value);

void getSubVectorsTranspose(const BeersIndexCollection& index_collection,
                            const BeersInt data_dim, const double* data0,
                            const double* data1, const double* data2,
                            const BeersSparseMatrix& matrix,
                            BeersInt& num_sub_vector, double* sub_vector_data0,
                            double* sub_vector_data1, double* sub_vector_data2,
                            BeersInt& sub_matrix_num_nz,
                            BeersInt* sub_matrix_start,
                            BeersInt* sub_matrix_index,
                            double* sub_matrix_value);

std::string beersVarTypeToString(const BeersVarType type);
std::string beersVarTypeToString(const BeersInt type);

void initialiseUserScaleData(const BeersOptions& options,
                             BeersUserScaleData& user_scale_data);

#endif  // LP_DATA_BEERSLPUTILS_H_
