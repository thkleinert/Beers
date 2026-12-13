/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/Beers.h; modified for Beers.
/**@file Beers.h
 * @brief The HiGHS class
 */
#ifndef BEERS_H_
#define BEERS_H_

#include <limits>
#include <memory>
#include <sstream>

#include "lp_data/BeersCallback.h"
#include "lp_data/BeersLpUtils.h"
#include "lp_data/BeersRunData.h"
#include "lp_data/BeersSimplexSolver.h"
#include "lp_data/BeersSolutionDebug.h"
#include "model/BeersModel.h"
#include "presolve/PresolveComponent.h"

/**
 * @brief Return the version
 */
const char* highsVersion();

/**
 * @brief Return detailed version information, githash and compilation
 * date
 */
BeersInt highsVersionMajor();
BeersInt highsVersionMinor();
BeersInt highsVersionPatch();
const char* beersGithash();

/**
 * @brief Class to set parameters and run HiGHS
 */
class Beers {
 public:
  Beers();
  // The simplex solver refers to this object's own members, so an
  // object is neither copied nor moved
  Beers(const Beers&) = delete;
  Beers& operator=(const Beers&) = delete;
  Beers(Beers&&) = delete;
  Beers& operator=(Beers&&) = delete;
  virtual ~Beers() { this->closeLogFile(); }

  /**
   * @brief Return the version as a string
   */
  std::string version() const { return highsVersion(); }

  /**
   * @brief Return major version
   */
  BeersInt versionMajor() const { return highsVersionMajor(); }

  /**
   * @brief Return minor version
   */
  BeersInt versionMinor() const { return highsVersionMinor(); }

  /**
   * @brief Return patch version
   */
  BeersInt versionPatch() const { return highsVersionPatch(); }

  /**
   * @brief Return githash
   */
  std::string githash() const { return beersGithash(); }

  /**
   * @brief Reset the options and then call clearModel()
   */
  BeersStatus clear();

  /**
   * @brief Clear the incumbent model and then call clearSolver()
   */
  BeersStatus clearModel();

  /**
   * @brief Clear all solution data associated with the model
   */
  BeersStatus clearSolver();

  /**
   * @brief Release all retained memory back to the allocator
   *
   * Clears all solver state and shrinks internal vectors to free
   * unused capacity. Useful in long-running services that reuse a
   * Beers instance across multiple solves to prevent unbounded RSS
   * growth from heap fragmentation.
   */
  BeersStatus releaseMemory();

  /**
   * Methods for model input
   */

  /**
   * Every model loading module eventually uses
   * passModel(BeersModel model) to communicate the model to HiGHS.
   */

  /**
   * @brief Pass a BeersModel instance to Beers
   */
  BeersStatus passModel(BeersModel model);

  /**
   * @brief Pass a BeersLp instance to Beers
   */
  BeersStatus passModel(BeersLp lp);

  /**
   * @brief Pass a QP (possibly with integrality data) via pointers to vectors
   * of data
   */
  BeersStatus passModel(
      const BeersInt num_col, const BeersInt num_row, const BeersInt num_nz,
      const BeersInt q_num_nz, const BeersInt a_format, const BeersInt q_format,
      const BeersInt sense, const double offset, const double* col_cost,
      const double* col_lower, const double* col_upper, const double* row_lower,
      const double* row_upper, const BeersInt* a_start, const BeersInt* a_index,
      const double* a_value, const BeersInt* q_start, const BeersInt* q_index,
      const double* q_value, const BeersInt* integrality = nullptr);

  /**
   * @brief Pass an LP (possibly with integrality data) via pointers to vectors
   * of data
   */
  BeersStatus passModel(const BeersInt num_col, const BeersInt num_row,
                        const BeersInt num_nz, const BeersInt a_format,
                        const BeersInt sense, const double offset,
                        const double* col_cost, const double* col_lower,
                        const double* col_upper, const double* row_lower,
                        const double* row_upper, const BeersInt* a_start,
                        const BeersInt* a_index, const double* a_value,
                        const BeersInt* integrality = nullptr);

  /**
   * @brief Pass a BeersHessian instance for the incumbent model
   */
  BeersStatus passHessian(BeersHessian hessian_);

  /**
   * @brief Pass the Hessian for the incumbent model via pointers to vectors of
   * data
   */
  BeersStatus passHessian(const BeersInt dim, const BeersInt num_nz,
                          const BeersInt format, const BeersInt* start,
                          const BeersInt* index, const double* value);
  /**
   * @brief Pass a column name to the incumbent model
   */
  BeersStatus passColName(const BeersInt col, const std::string& name);

  /**
   * @brief Pass a row name to the incumbent model
   */
  BeersStatus passRowName(const BeersInt row, const std::string& name);

  /**
   * @brief Pass a model name to the incumbent model
   */
  BeersStatus passModelName(const std::string& name);

  /**
   * @brief Read in a model
   */
  BeersStatus readModel(const std::string& filename);


  /**
   * @brief Presolve the incumbent model, allowing the presolved model
   * to be extracted. Subsequent solution of the incumbent model will
   * only use presolve if there is no valid basis
   */
  BeersStatus presolve();

  /**
   * @brief Run the solver, applying file-based options and user
   * scaling before optimization
   */
  BeersStatus run();

  /**
   * @brief Re-solve the incumbent LP from the object's retained state:
   * the per-solve wrapper of the simplex implementation, with the
   * request travelling along. Under the built-in simplex it is exactly
   * run() or optimizeLp(), as request.entry says
   */
  BeersStatus resolve(const BeersSimplexRequest& request);

  /**
   * @brief The object's simplex solver, for inspection
   */
  const BeersSimplexSolver& simplexSolver() const { return *simplex_; }

  /**
   * @brief What this LP object is for (BeersSimplexClass): which of its
   * simplex solver's own paths it may take for hinted requests. Kept
   * across a change of the simplex solver
   */
  void setSimplexClass(const BeersSimplexClass& cls);
  const BeersSimplexClass& simplexClass() const { return simplex_class_; }
  /**
   * @brief Whether the simplex solver takes requests with these hints by
   * its own path (false under the built-in)
   */
  bool simplexTakesHints(const uint32_t hints) const {
    return simplex_->takesHints(hints);
  }
  /**
   * @brief How the last solve was answered beyond model status and info
   */
  const BeersSimplexAnswerNote& simplexAnswerNote() const {
    return simplex_->answerNote();
  }
  /**
   * @brief One vector of the current solution (BeersSimplexVector), read
   * without exporting the solution as a whole: a zero-copy read of the
   * simplex solver's own answer while that part is pending. The content is
   * current only as of the call (see getSolution)
   */
  const std::vector<double>& getSolutionVector(BeersSimplexVector which) const;
  /**
   * @brief The validity flags of the current solution and basis, read
   * without exporting a pending part
   */
  bool primalValuesValid() const { return solution_.value_valid; }
  bool dualValuesValid() const { return solution_.dual_valid; }
  bool basisValid() const { return basis_.valid; }
  // (a flag, written eagerly: reading it exports nothing)
  bool basisAlien() const { return basis_.alien; }
  /**
   * @brief Mutable access to one vector of the current solution (its part
   * exported first)
   */
  std::vector<double>& mutableSolutionVector(BeersSimplexVector which);
  /**
   * @brief The objective of the current answer as the simplex solver
   * reports it, when it reports one of its own (false: info's)
   */
  bool simplexAnswerObjective(double& value) const {
    return simplex_->answerObjective(value);
  }
  /**
   * @brief The tag of the basis getBasis() returns, when the simplex
   * solver knows that basis as one of its retained states (held: it is
   * that solver's current state). The caller is about to keep the basis.
   */
  bool getBasisTag(BeersSimplexStartTag& tag, bool& held);
  /**
   * @brief setBasis with the tag getBasisTag gave for that basis
   */
  BeersStatus setBasis(const BeersBasis& basis, const BeersSimplexStartTag& tag);
  /**
   * @brief The current basis, with its tag, in the simplex solver's own
   * form of the id `form` (BeersSimplexSolver::ownBasisForm,
   * kBeersSimplexOwnBasisNeutralLp), for a caller that keeps its
   * bases in that form: written into `basis` (opaque to the object) when a
   * retained state of the simplex solver holds the basis, without the
   * object's BeersBasis; false: nothing written, the caller reads
   * getBasis() and getBasisTag() (the same answer)
   */
  bool getSimplexOwnBasis(const int form, void* basis,
                          const bool handed_out = true) const {
    return form != kBeersSimplexOwnBasisNone &&
           simplex_->ownBasisForm() == form &&
           (simplex_pending_ & kBeersSimplexPartBasis) &&
           simplex_->readOwnBasis(basis, handed_out);
  }
  /**
   * @brief setBasis with the tag for a basis in the simplex solver's own
   * form (with the tag it carries). done false: the simplex solver has no
   * own form of the id `form` and nothing was done, the caller sets a
   * BeersBasis. done
   * true: the basis was offered to the retained states and installed as
   * setBasis(basis, tag) installs it; while a state that took it holds an
   * exact basis, the object keeps its statuses pending instead of copying
   * them
   */
  BeersStatus setSimplexOwnBasis(int form, const void* basis, bool& done);
  /**
   * @brief The status of variable var (column, or num_col + row for a
   * logical) in the current basis, without exporting a basis the simplex
   * solver holds back where it can read the status itself
   */
  BeersBasisStatus getBasisStatus(const BeersInt var) const {
    if (simplex_pending_ & kBeersSimplexPartBasis) {
      BeersBasisStatus status;
      if (simplex_->ownBasisStatus(var, status)) return status;
    }
    const BeersBasis& basis = getBasis();
    const BeersInt num_col = model_.lp_.num_col_;
    return var < num_col ? basis.col_status[var]
                         : basis.row_status[var - num_col];
  }
  /**
   * @brief Whether getBasisStatus(var) is kBasic
   */
  bool basisStatusIsBasic(const BeersInt var) const {
    if (simplex_pending_ & kBeersSimplexPartBasis) {
      bool basic;
      if (simplex_->ownBasisBasic(var, basic)) return basic;
    }
    return getBasisStatus(var) == BeersBasisStatus::kBasic;
  }
  /**
   * @brief Keep, let go of, or prefer a retained state of the simplex
   * solver for a later start (no-ops under the built-in)
   */
  void keepSimplexStart(BeersSimplexStartTag& tag);
  void releaseSimplexStart(const BeersSimplexStartTag& tag);
  void preferSimplexStart(const BeersSimplexStartTag& tag);
  /**
   * @brief Bytes the simplex solver's retained states hold; safe to call
   * from another thread
   */
  size_t simplexRetainedBytes() const { return simplex_->retainedBytes(); }
  /**
   * @brief Put the retained state that answered the last request with
   * these hints into the saved-iterate slot (kWarning: none, nothing
   * saved); whether a retained state is saved there
   */
  BeersStatus putRetainedIterate(const uint32_t hints);
  bool retainedIterateSaved() const { return simplex_->retainedIterateSaved(); }
  /**
   * @brief The duals of the current answer are computed when first read
   */
  void deferSimplexDualExport() { simplex_->deferDualExport(); }
  /**
   * @brief This object (a copy of source's model, class and options)
   * takes the simplex solver's immutable LP data source still holds for
   * that model, and source's class
   */
  void shareSimplexDataFrom(Beers& source);
  /**
   * @brief Every retained state of the simplex solver goes; the current
   * answer stays readable
   */
  void dropSimplexRetainedStates() { simplex_->dropRetainedStates(); }
  /**
   * @brief Whether the incumbent LP has a crossed bound (lower > upper);
   * the count is kept across bound edits
   */
  bool simplexCrossedBounds() const;
  /**
   * @brief Whether a re-solve (Beers::resolve) for entry may be answered
   * without the skeleton: the skeleton would only solve the incumbent LP by
   * simplex from its useful basis and check the answer (the conditions are
   * listed at the definition)
   */
  bool directSimplexPathAdmissible(const BeersSimplexEntry entry);

  /**
   * @brief Postsolve the incumbent model using a solution
   */
  BeersStatus postsolve(const BeersSolution& solution);

  /**
   * @brief Postsolve the incumbent model using a solution and basis
   */
  BeersStatus postsolve(const BeersSolution& solution, const BeersBasis& basis);

  /**
   * @brief Write the current solution to a file in a given style
   */
  BeersStatus writeSolution(const std::string& filename,
                            const BeersInt style = kSolutionStyleRaw);

  /**
   * @brief Read a HiGHS solution file in a given style
   */
  BeersStatus readSolution(const std::string& filename,
                           const BeersInt style = kSolutionStyleRaw);

  /**
   * @brief Assess the validity, integrality and feasibility of the
   * current primal solution. Of value after calling
   * Beers::readSolution
   */
  BeersStatus assessPrimalSolution(bool& valid, bool& integral,
                                   bool& feasible) const;

  /**
   * Methods for HiGHS option input/output
   */

  /**
   * @brief Set an option to the bool/BeersInt/double/string value if it's
   * legal and, for bool/BeersInt/double, only if it's of the correct type
   */

  BeersStatus setOptionValue(const std::string& option, const bool value);

  BeersStatus setOptionValue(const std::string& option, const BeersInt value);

#ifdef BEERSINT64
  BeersStatus setOptionValue(const std::string& option, const int value) {
    return setOptionValue(option, BeersInt{value});
  }
#endif

  BeersStatus setOptionValue(const std::string& option, const double value);

  BeersStatus setOptionValue(const std::string& option,
                             const std::string& value);

  BeersStatus setOptionValue(const std::string& option, const char* value);

  /**
   * @brief Pass a BeersOptions instance to Beers
   */
  BeersStatus passOptions(const BeersOptions& options);

  /**
   * @brief Get a const reference to the internal option values
   */
  const BeersOptions& getOptions() const { return options_; }

  /**
   * @brief Gets an option value as bool/BeersInt/double/string and, for
   * bool/int/double, only if it's of the correct type.
   *
   * NB Deprecate in v2.0, in order to replace with more general
   * get*OptionValues
   */
  BeersStatus getOptionValue(const std::string& option, bool& value) const {
    return this->getBoolOptionValues(option, &value);
  }

  BeersStatus getOptionValue(const std::string& option, BeersInt& value) const {
    return this->getIntOptionValues(option, &value);
  }

  BeersStatus getOptionValue(const std::string& option, double& value) const {
    return this->getDoubleOptionValues(option, &value);
  }

  BeersStatus getOptionValue(const std::string& option,
                             std::string& value) const {
    return this->getStringOptionValues(option, &value);
  }

  /**
   * @brief Get the type expected by an option
   */
  BeersStatus getOptionType(const std::string& option,
                            BeersOptionType& type) const {
    return this->getOptionType(option, &type);
  }

  /**
   * @brief Reset the options to the default values
   */
  BeersStatus resetOptions();

  /**
   * @brief Returns the number of user-settable options
   */
  BeersInt getNumOptions() const {
    return this->options_.num_user_settable_options_;
  }

  /**
   * @brief Get the number of user-settable options
   */
  BeersStatus getOptionName(const BeersInt index, std::string* name) const;

  /**
   * @brief Get the type of an option
   */
  BeersStatus getOptionType(const std::string& option,
                            BeersOptionType* type) const;

  /**
   * @brief Get the current and default values of a bool option
   */
  BeersStatus getBoolOptionValues(const std::string& option,
                                  bool* current_value = nullptr,
                                  bool* default_value = nullptr) const;

  /**
   * @brief Get the current, min, max and default values of an int option
   */
  BeersStatus getIntOptionValues(const std::string& option,
                                 BeersInt* current_value = nullptr,
                                 BeersInt* min_value = nullptr,
                                 BeersInt* max_value = nullptr,
                                 BeersInt* default_value = nullptr) const;

  /**
   * @brief Get the current, min, max and default values of a double option
   */
  BeersStatus getDoubleOptionValues(const std::string& option,
                                    double* current_value = nullptr,
                                    double* min_value = nullptr,
                                    double* max_value = nullptr,
                                    double* default_value = nullptr) const;

  /**
   * @brief Get the current and default values of a string option
   */
  BeersStatus getStringOptionValues(const std::string& option,
                                    std::string* current_value = nullptr,
                                    std::string* default_value = nullptr) const;

  /**
   * @brief Get a const reference to the internal run data values.
   */
  const BeersRunData& getRunData() const { return run_data_; }

  /**
   * @brief Get an run_data value as BeersInt/int64_t/double, and only if
   * it's of the correct type.
   */

  BeersStatus getRunDataValue(const std::string& run_data,
                              BeersInt& value) const;

#ifndef BEERSINT64
  BeersStatus getRunDataValue(const std::string& run_data,
                              int64_t& value) const;
#endif

  BeersStatus getRunDataValue(const std::string& run_data, double& value) const;

  BeersStatus getRunDataType(const std::string& run_data,
                             BeersRunDataType& type) const;

  /**
   * @brief Get a const reference to the internal info values.
   */
  const BeersInfo& getInfo() const { return info_; }

  /**
   * @brief Get an info value as BeersInt/int64_t/double, and only if
   * it's of the correct type.
   */

  BeersStatus getInfoValue(const std::string& info, BeersInt& value) const;

#ifndef BEERSINT64
  BeersStatus getInfoValue(const std::string& info, int64_t& value) const;
#endif

  BeersStatus getInfoValue(const std::string& info, double& value) const;

  BeersStatus getInfoType(const std::string& info, BeersInfoType& type) const;

  /**
   * @brief Get the size of BeersInt
   */
  BeersInt getSizeofBeersInt() const {
    return sizeof(options_.num_user_settable_options_);
  }

  /**
   * @brief Get the run time of HiGHS
   */
  double getRunTime() const { return timer_.read(); }

  /**
   * Methods for model output
   */

  /**
   * @brief Return a const reference to the internal presolved BeersLp
   * instance
   */
  const BeersLp& getPresolvedLp() const { return presolved_model_.lp_; }

  /**
   * @brief Return a const reference to the internal presolved
   * BeersModel instance
   */
  const BeersModel& getPresolvedModel() const { return presolved_model_; }

  /**
   * @brief Return a const reference to the logging data for presolve
   */
  const BeersPresolveLog& getPresolveLog() const { return presolve_log_; }

  /**
   * @brief Return a const pointer to the original column indices for
   * the presolved model
   */
  const BeersInt* getPresolveOrigColsIndex() const {
    return presolve_.data_.postSolveStack.getOrigColsIndex();
  }

  /**
   * @brief Return an LP associated with a MIP and its solution, with
   * each integer variable fixed to the value it takes in the MIP
   * solution. If no solution is available, an error is returned.
   */
  BeersStatus getFixedLp(BeersLp& lp) const;

  /**
   * @brief Return a const reference to the incumbent LP
   */
  const BeersLp& getLp() const { return model_.lp_; }

  /**
   * @brief Return a const reference to the incumbent model
   */
  const BeersModel& getModel() const { return model_; }

  /**
   * @brief Return a const reference to the internal BeersSolution
   * instance
   */
  const BeersSolution& getSolution() const {
    materialiseSimplexAnswer(kBeersSimplexPartSolution);
    return solution_;
  }

  /**
   * @brief Return a const reference to the internal BeersSolution
   * instance
   */
  const std::vector<BeersObjectiveSolution>& getSavedMipSolutions() const {
    return saved_objective_and_solution_;
  }

  /**
   * @brief Return a const reference to the internal BeersBasis instance
   */
  const BeersBasis& getBasis() const {
    materialiseSimplexAnswer(kBeersSimplexPartBasis);
    return basis_;
  }

  /**
   * @brief Return the status for the incumbent model.
   */
  const BeersModelStatus& getModelStatus() const { return model_status_; }

  /**
   * @brief Returns the current model's presolve status
   */
  const BeersPresolveStatus& getModelPresolveStatus() const {
    return model_presolve_status_;
  }

  /**
   * @brief Indicate whether a dual unbounded ray exists, and (at the
   * expense of solving an LP) gets it if it does not and
   * dual_ray_value is not nullptr
   */
  BeersStatus getDualRay(bool& has_dual_ray, double* dual_ray_value = nullptr);

  /**
   * @brief Indicate whether a dual unbounded ray exists, and gets it
   * if it does
   */
  BeersStatus getDualRaySparse(bool& has_dual_ray, HVector& row_ep_buffer);

  /**
   * @brief Indicate whether a dual unboundedness direction exists,
   * and (at the expense of solving an LP) gets it if
   * dual_unboundedness_direction is not nullptr
   */
  BeersStatus getDualUnboundednessDirection(
      bool& has_dual_unboundedness_direction,
      double* dual_unboundedness_direction_value = nullptr);

  /**
   * @brief Indicate whether a primal unbounded ray exists, and (at
   * the expense of solving an LP) gets it if primal_ray is not
   * nullptr
   */
  BeersStatus getPrimalRay(bool& has_primal_ray,
                           double* primal_ray_value = nullptr);

  /**
   * @brief Get the suggested objective and bound scaling for the incumbent
   * model
   */
  BeersStatus getObjectiveBoundScaling(BeersInt& suggested_objective_scale,
                                       BeersInt& suggested_bound_scale);

  /**
   * @brief Get the current model objective function value
   */
  double getObjectiveValue() const { return info_.objective_function_value; }

  /**
   * @brief Try to get the current dual objective function value
   */
  BeersStatus getDualObjectiveValue(double& dual_objective_value) const;

  /**
   * Methods for operations with the invertible representation of the
   * current basis matrix
   */

  /**
   * @brief Returns true if an invertible representation of the
   * current basis matrix is available
   */
  bool hasInvert() const;

  /**
   * @brief Gets the basic variables in the order corresponding to
   * calls to getBasisInverseRow, getBasisInverseCol, getBasisSolve,
   * getBasisTransposeSolve, getReducedRow and
   * getReducedColumn. Non-negative entries are indices of columns,
   * and negative entries are -(row_index+1).
   */
  BeersStatus getBasicVariables(BeersInt* basic_variables);

  /**
   * @brief Form a row of \f$B^{-1}\f$ for basis matrix \f$B\f$,
   * returning the indices of the nonzeros unless row_num_nz is
   * nullptr
   */
  BeersStatus getBasisInverseRow(const BeersInt row, double* row_vector,
                                 BeersInt* row_num_nz = nullptr,
                                 BeersInt* row_indices = nullptr);

  /**
   * @brief Form a column of \f$B^{-1}\f$ for basis matrix \f$B\f$,
   * returning the indices of the nonzeros unless col_num_nz is
   * nullptr
   */
  BeersStatus getBasisInverseCol(const BeersInt col, double* col_vector,
                                 BeersInt* col_num_nz = nullptr,
                                 BeersInt* col_indices = nullptr);

  /**
   * @brief Form \f$\mathbf{x}=B^{-1}\mathbf{b}\f$ for a given vector
   * \f$\mathbf{b}\f$, returning the indices of the nonzeros unless
   * solution_num_nz is nullptr
   */
  BeersStatus getBasisSolve(const double* rhs, double* solution_vector,
                            BeersInt* solution_num_nz = nullptr,
                            BeersInt* solution_indices = nullptr);

  /**
   * @brief Form \f$\mathbf{x}=B^{-T}\mathbf{b}\f$ for a given vector
   * \f$\mathbf{b}\f$, returning the indices of the nonzeros unless
   * solution_num_nz is nullptr
   */
  BeersStatus getBasisTransposeSolve(const double* rhs, double* solution_vector,
                                     BeersInt* solution_num_nz = nullptr,
                                     BeersInt* solution_indices = nullptr);

  /**
   * @brief Form a row of \f$B^{-1}A\f$, returning the indices of the
   * nonzeros unless row_num_nz is nullptr, computing the row using
   * pass_basis_inverse_row_vector unless it is nullptr
   */
  BeersStatus getReducedRow(
      const BeersInt row, double* row_vector, BeersInt* row_num_nz = nullptr,
      BeersInt* row_indices = nullptr,
      const double* pass_basis_inverse_row_vector = nullptr);

  /**
   * @brief Form a column of \f$B^{-1}A\f$, returning the indices of
   * the nonzeros unless col_num_nz is nullptr
   */
  BeersStatus getReducedColumn(const BeersInt col, double* col_vector,
                               BeersInt* col_num_nz = nullptr,
                               BeersInt* col_indices = nullptr);

  /**
   * @brief Get the condition number of the current basis matrix,
   * possibly computing it exactly and reporting the error in the
   * approximate condition number
   */
  BeersStatus getKappa(double& kappa, const bool exact = false,
                       const bool report = false) const;

  /**
   * @brief Get the number of columns in the incumbent model
   */
  BeersInt getNumCol() const { return model_.lp_.num_col_; }

  /**
   * @brief Get the number of rows in the incumbent model
   */
  BeersInt getNumRow() const { return model_.lp_.num_row_; }

  /**
   * @brief Get the number of (constraint matrix) nonzeros in the incumbent
   * model
   */
  BeersInt getNumNz() const { return model_.lp_.a_matrix_.numNz(); }

  /**
   * @brief Get the objective sense of the incumbent model
   */
  BeersStatus getObjectiveSense(ObjSense& sense) const;

  /**
   * @brief Get multiple columns from the model given by an interval [from_col,
   * to_col]
   */
  BeersStatus getCols(
      const BeersInt
          from_col,  //!< The index of the first column to get from the model
      const BeersInt
          to_col,  //!< The index of the last column to get from the model
      BeersInt& num_col,  //!< Number of columns got from the model
      double* cost,       //!< Array of size num_col with costs
      double* lower,      //!< Array of size num_col with lower bounds
      double* upper,      //!< Array of size num_col with upper bounds
      BeersInt& num_nz,   //!< Number of nonzeros got from the model
      BeersInt*
          start,  //!< Array of size num_col with start indices of the columns
      BeersInt*
          index,     //!< Array of size num_nz with row indices for the columns
      double* value  //!< Array of size num_nz with row values for the columns
  ) const;

  /**
   * @brief Get multiple columns from the model given by a set
   */
  BeersStatus getCols(
      const BeersInt num_set_entries,  //!< The number of indices in the set
      const BeersInt* set,  //!< Array of size num_set_entries with indices of
                            //!< columns to get
      BeersInt& num_col,    //!< Number of columns got from the model
      double* cost,         //!< Array of size num_col with costs
      double* lower,        //!< Array of size num_col with lower bounds
      double* upper,        //!< Array of size num_col with upper bounds
      BeersInt& num_nz,     //!< Number of nonzeros got from the model
      BeersInt*
          start,  //!< Array of size num_col with start indices of the columns
      BeersInt*
          index,     //!< Array of size num_nz with row indices for the columns
      double* value  //!< Array of size num_nz with row values for the columns
  ) const;

  /**
   * @brief Get multiple columns from the model given by a mask
   */
  BeersStatus getCols(
      const BeersInt* mask,  //!< Full length array with 1 => get; 0 => not
      BeersInt& num_col,     //!< Number of columns got from the model
      double* cost,          //!< Array of size num_col with cost
      double* lower,         //!< Array of size num_col with lower bounds
      double* upper,         //!< Array of size num_col with upper bounds
      BeersInt& num_nz,      //!< Number of nonzeros got from the model
      BeersInt*
          start,  //!<  Array of size num_col with start indices of the columns
      BeersInt*
          index,     //!<  Array of size num_nz with row indices for the columns
      double* value  //!<  Array of size num_nz with row values for the columns
  ) const;

  /**
   * @brief Get a column name from the incumbent model
   */
  BeersStatus getColName(const BeersInt col, std::string& name) const;

  /**
   * @brief Get column index corresponding to name
   */
  BeersStatus getColByName(const std::string& name, BeersInt& col);

  /**
   * @brief Get a column integrality from the incumbent model
   */
  BeersStatus getColIntegrality(const BeersInt col,
                                BeersVarType& integrality) const;

  /**
   * @brief Get multiple rows from the model given by an interval [from_row,
   * to_row]
   */
  BeersStatus getRows(
      const BeersInt
          from_row,  //!< The index of the first row to get from the model
      const BeersInt
          to_row,         //!< The index of the last row to get from the model
      BeersInt& num_row,  //!< Number of rows got from the model
      double* lower,      //!< Array of size num_row with lower bounds
      double* upper,      //!< Array of size num_row with upper bounds
      BeersInt& num_nz,   //!< Number of nonzeros got from the model
      BeersInt*
          start,  //!< Array of size num_row with start indices of the rows
      BeersInt*
          index,     //!< Array of size num_nz with column indices for the rows
      double* value  //!< Array of size num_nz with column values for the rows
  ) const;

  /**
   * @brief Get multiple rows from the model given by a set
   */
  BeersStatus getRows(
      const BeersInt num_set_entries,  //!< The number of indices in the set
      const BeersInt*
          set,  //!< Array of size num_set_entries with indices of rows to get
      BeersInt& num_row,  //!< Number of rows got from the model
      double* lower,      //!< Array of size num_row with lower bounds
      double* upper,      //!< Array of size num_row with upper bounds
      BeersInt& num_nz,   //!< Number of nonzeros got from the model
      BeersInt*
          start,  //!< Array of size num_row with start indices of the rows
      BeersInt*
          index,     //!< Array of size num_nz with column indices for the rows
      double* value  //!< Array of size num_nz with column values for the rows
  ) const;

  /**
   * @brief Get multiple rows from the model given by a mask
   */
  BeersStatus getRows(
      const BeersInt* mask,  //!< Full length array with 1 => get; 0 => not
      BeersInt& num_row,     //!< Number of rows got from the model
      double* lower,         //!< Array of size num_row with lower bounds
      double* upper,         //!< Array of size num_row with upper bounds
      BeersInt& num_nz,      //!< Number of nonzeros got from the model
      BeersInt*
          start,  //!< Array of size num_row with start indices of the rows
      BeersInt*
          index,     //!< Array of size num_nz with column indices for the rows
      double* value  //!< Array of size num_nz with column values for the rows
  ) const;

  /**
   * @brief Get a row name from the incumbent model
   */
  BeersStatus getRowName(const BeersInt row, std::string& name) const;

  /**
   * @brief Get row index corresponding to name
   */
  BeersStatus getRowByName(const std::string& name, BeersInt& row);

  /**
   * @brief Get a matrix coefficient
   */
  BeersStatus getCoeff(const BeersInt row, const BeersInt col,
                       double& value) const;

  /**
   * @brief Write out the incumbent model to a file
   */
  BeersStatus writeModel(const std::string& filename = "");

  /**
   * @brief Write out the given model to a file
   */
  BeersStatus writeLocalModel(BeersModel& model,
                              const std::string& filename = "");

  /**
   * Methods for incumbent model modification
   */

  /**
   * @brief Change the objective sense of the incumbent model
   */
  BeersStatus changeObjectiveSense(const ObjSense sense);

  /**
   * @brief Change the objective offset of the incumbent model
   */
  BeersStatus changeObjectiveOffset(const double offset);

  /**
   * @brief Change the integrality of a column
   */
  BeersStatus changeColIntegrality(const BeersInt col,
                                   const BeersVarType integrality);

  /**
   * @brief Change the integrality of multiple columns given by an
   * interval [from_col, to_col]
   */
  BeersStatus changeColsIntegrality(const BeersInt from_col,
                                    const BeersInt to_col,
                                    const BeersVarType* integrality);

  /**
   * @brief Change the integrality of multiple columns given by a set of indices
   */
  BeersStatus changeColsIntegrality(const BeersInt num_set_entries,
                                    const BeersInt* set,
                                    const BeersVarType* integrality);

  /**
   * @brief Change the integrality of multiple columns given by a mask
   * (full length array with 1 => change; 0 => not)
   */
  BeersStatus changeColsIntegrality(const BeersInt* mask,
                                    const BeersVarType* integrality);

  /**
   * @brief Clear the integrality of all columns
   */
  BeersStatus clearIntegrality() {
    this->model_.lp_.integrality_.clear();
    return BeersStatus::kOk;
  }

  /**
   * @brief Change the cost of a column
   */
  BeersStatus changeColCost(const BeersInt col, const double cost);

  /**
   * @brief Change the cost of multiple columns given by an interval [from_col,
   * to_col]
   */
  BeersStatus changeColsCost(const BeersInt from_col, const BeersInt to_col,
                             const double* cost);

  /**
   * @brief Change the cost of multiple columns given by a set of indices
   */
  BeersStatus changeColsCost(const BeersInt num_set_entries,
                             const BeersInt* set, const double* cost);

  /**
   * @brief Change the cost of multiple columns given by a mask
   * (full length array with 1 => change; 0 => not)
   */
  BeersStatus changeColsCost(const BeersInt* mask, const double* cost);

  /**
   * @brief Change the bounds of a column
   */
  BeersStatus changeColBounds(const BeersInt col, const double lower,
                              const double upper);

  /**
   * @brief Change the bounds of multiple columns given by an interval
   * [from_col, to_col]
   */
  BeersStatus changeColsBounds(const BeersInt from_col, const BeersInt to_col,
                               const double* lower, const double* upper);

  /**
   * @brief Change the bounds of multiple columns given by a set of indices
   */
  BeersStatus changeColsBounds(const BeersInt num_set_entries,
                               const BeersInt* set, const double* lower,
                               const double* upper);

  /**
   * @brief Change the bounds of multiple columns given by a mask (full
   * length array with 1 => change; 0 => not)
   */
  BeersStatus changeColsBounds(const BeersInt* mask, const double* lower,
                               const double* upper);

  /**
   * @brief Change the bounds of a row
   */
  BeersStatus changeRowBounds(const BeersInt row, const double lower,
                              const double upper);

  /**
   * @brief Change the bounds of multiple rows given by an interval [from_row,
   * to_row]
   */
  BeersStatus changeRowsBounds(const BeersInt from_row, const BeersInt to_row,
                               const double* lower, const double* upper);

  /**
   * @brief Change the bounds of multiple rows given by a set of indices
   */
  BeersStatus changeRowsBounds(const BeersInt num_set_entries,
                               const BeersInt* set, const double* lower,
                               const double* upper);

  /**
   * @brief Change the bounds of multiple rows given by a mask (full
   * length array with 1 => change; 0 => not)
   */
  BeersStatus changeRowsBounds(const BeersInt* mask, const double* lower,
                               const double* upper);

  /**
   * @brief Change a matrix coefficient
   */
  BeersStatus changeCoeff(const BeersInt row, const BeersInt col,
                          const double value);
  /**
   * @brief Sets the constraint matrix format of the incumbent model
   */
  BeersStatus setMatrixFormat(const MatrixFormat desired_format) {
    this->model_.lp_.setFormat(desired_format);
    return BeersStatus::kOk;
  }

  /**
   * @brief Adds a variable to the incumbent model, without the matrix
   * coefficients if num_new_nz = 0, in which case indices and values
   * arrays can be nullptr
   */
  BeersStatus addCol(const double cost, const double lower, const double upper,
                     const BeersInt num_new_nz, const BeersInt* indices,
                     const double* values);

  /**
   * @brief Adds multiple columns to the incumbent model, without the matrix
   * coefficients if num_new_nz = 0, in which case column-wise starts,
   * indices and values arrays can be nullptr
   */
  BeersStatus addCols(const BeersInt num_new_col, const double* cost,
                      const double* lower, const double* upper,
                      const BeersInt num_new_nz, const BeersInt* starts,
                      const BeersInt* indices, const double* values);

  /**
   * @brief Adds a variable to the incumbent model, without the cost or matrix
   * coefficients
   */
  BeersStatus addVar(const double lower = 0, const double upper = kBeersInf) {
    return this->addVars(1, &lower, &upper);
  }

  /**
   * @brief Adds multiple variables to the incumbent model, without the costs or
   * matrix coefficients
   */
  BeersStatus addVars(const BeersInt num_new_var, const double* lower,
                      const double* upper);

  /**
   * @brief Add a row to the incumbent model, without the matrix coefficients if
   * num_new_nz = 0, in which case indices and values arrays can be
   * nullptr
   */
  BeersStatus addRow(const double lower, const double upper,
                     const BeersInt num_new_nz, const BeersInt* indices,
                     const double* values);

  /**
   * @brief Adds multiple rows to the incumbent model, without the matrix
   * coefficients if num_new_nz = 0, in which case row-wise starts,
   * indices and values arrays can be nullptr
   */
  BeersStatus addRows(const BeersInt num_new_row, const double* lower,
                      const double* upper, const BeersInt num_new_nz,
                      const BeersInt* starts, const BeersInt* indices,
                      const double* values);

  /**
   * @brief Registers a complementarity pair (s_col, lam_col) requiring
   * s_col * lam_col = 0.  Triggers MIP-solver routing and native
   * complementarity branching instead of big-M binary variables.
   *
   * `at_upper` selects which of s_col's own MODEL bounds the s-side residual
   * is measured from: false (default, historic behaviour) means the residual
   * is s_col's distance from its lower bound (every pre-existing caller has
   * col_lower == 0, so residual == value); true means the residual is
   * col_upper(s_col) - value, i.e. the pair reads "s_col at its UPPER bound,
   * or lam_col == 0".  This lets a variable-bound complementarity be
   * registered directly on the variable's column, with no slack column and
   * no defining row.
   */
  BeersStatus addComplementarityPair(BeersInt s_col, BeersInt lam_col,
                                     bool at_upper = false);

  /**
   * @brief Install a strong-duality projected-cut template (see
   * BeersLp::bilevel_.sd_template): the base linear form + per-link data
   * describing the z-free strong-duality inequality.  Consumed by
   * SdRootAggregate (the -R default) and the exact-SD build; the
   * on-demand McCormick separator that also read it is deleted.  Indices
   * are this model's columns.
   */
  BeersStatus setSdTemplate(const BeersLp::SdTemplate& tmpl);

  /**
   * @brief Install the lazy SD capacity-bound link data (see
   * BeersLp::bilevel_.sd_capbound) from which SdCapBoundCuts separates.
   * Indices are this model's columns.
   */
  BeersStatus setSdCapBound(const BeersLp::SdCapBoundData& capbound);

  /**
   * @brief Publish the wall time the bilevel wrapper spent preparing the
   * model before run() (instance load, reformulation, bilevel presolve, cut
   * and heuristic setup).  The MIP solving report folds `prep.total` into
   * its headline Timing figure and prints one sub-line per phase.
   */
  BeersStatus setBilevelPrepTime(
      const BeersLp::BilevelAnnotations::BilevelPrepTime& prep);

  /**
   * @brief Bilevel wrapper: the follower's objective over the model's
   * columns, reporting-only (the tree view of the log shows it per
   * incumbent).
   */
  BeersStatus setBilevelFollowerObjective(
      const BeersLp::BilevelAnnotations::BilevelFollowerObjective&
          obj);

  /**
   * @brief Bilevel wrapper: the follower's free duals (lambda of the '='
   * lower-level rows) as column indices of this model, stamped with its
   * width.  Scope for HPresolve's early free-dual upper-bound pass; see
   * BilevelAnnotations::FollowerFreeDuals.
   */
  BeersStatus setFollowerFreeDuals(
      const BeersLp::BilevelAnnotations::FollowerFreeDuals& fd);

  /**
   * @brief Mark this model as produced by the bilevel driver.  Reporting
   * metadata: it selects the bilevel log shape, including for the two model
   * shapes that carry no complementarity pairs (the binarized exact-SD form,
   * and a lower level the bilevel presolve resolved completely).  See
   * BilevelAnnotations::from_bilevel_driver.  It routes nothing.
   */
  BeersStatus setBilevelDriverModel(const bool from_driver);

  /**
   * @brief Mark this model as carrying the exact strong-duality rows of a
   * leader whose linking columns are binary (declared or implied) next to
   * its complementarity pairs.  See
   * BilevelAnnotations::sd_exact_rows.
   */
  BeersStatus setSdExactRows(const bool sd_exact_rows);

  /**
   * @brief Registers a row-based complementarity pair (row, lam_col): the
   * residual of inequality `row` from one of its own bounds is complementary
   * to dual column `lam_col`.  Branching forces the row active at that bound
   * or fixes lam_col to zero, with no slack column introduced.
   *
   * `at_upper` selects which row bound the residual is measured from
   * (see BeersLp::ComplementarityRowPair): 1 = upper (a <= row's
   * residual ru - activity), 0 = lower (a >= row's activity - rl), -1
   * (default) = infer from the row's bound structure -- only possible for
   * one-sided rows.  A RANGED row (both bounds finite and different) must
   * name its side explicitly and carries one pair per registration, so both
   * sides take two calls.  Equality rows are rejected (the pair would be
   * trivially resolved), free rows and an infinite chosen bound too.
   */
  BeersStatus addComplementarityRowPair(BeersInt row, BeersInt lam_col,
                                        BeersInt at_upper = -1);

  BeersStatus ensureColwise() {
    this->model_.lp_.ensureColwise();
    return BeersStatus::kOk;
  }

  BeersStatus ensureRowwise() {
    this->model_.lp_.ensureRowwise();
    return BeersStatus::kOk;
  }

  /**
   * @brief Delete multiple columns from the incumbent model given by an
   * interval [from_col, to_col]
   */
  BeersStatus deleteCols(const BeersInt from_col, const BeersInt to_col);

  /**
   * @brief Delete multiple columns from the incumbent model given by a set
   */
  BeersStatus deleteCols(const BeersInt num_set_entries, const BeersInt* set);

  /**
   * @brief Delete multiple columns from the incumbent model given by
   * a mask (full length array with 1 => delete; 0 => keep). New index
   * of any column kept is returned in place of the value 0.  For
   * deleted columns, a value of -1 is returned.
   */
  BeersStatus deleteCols(BeersInt* mask);

  /**
   * @brief Delete multiple variables from the incumbent model given by an
   * interval [from_var, to_var]
   */
  BeersStatus deleteVars(const BeersInt from_var, const BeersInt to_var) {
    return deleteCols(from_var, to_var);
  }

  /**
   * @brief Delete multiple variables from the incumbent model given by a set
   */
  BeersStatus deleteVars(const BeersInt num_set_entries, const BeersInt* set) {
    return deleteCols(num_set_entries, set);
  }

  /**
   * @brief Delete multiple variables from the incumbent model given
   * by a mask (full length array with 1 => delete; 0 => keep). New
   * index of any variable not deleted is returned in place of the
   * value 0. For deleted variables, a value of -1 is returned.
   */
  BeersStatus deleteVars(BeersInt* mask) { return deleteCols(mask); }

  /**
   * @brief Delete multiple rows from the incumbent model given by an interval
   * [from_row, to_row]
   */
  BeersStatus deleteRows(const BeersInt from_row, const BeersInt to_row);

  /**
   * @brief Delete multiple rows from the incumbent model given by a set
   */
  BeersStatus deleteRows(const BeersInt num_set_entries, const BeersInt* set);

  /**
   * @brief Delete multiple rows from the incumbent model given by a
   * mask (full length array with 1 => delete; 0 => keep). New index
   * of any row not deleted is returned in place of the value 0. For
   * deleted rows, a value of -1 is returned.
   */
  BeersStatus deleteRows(BeersInt* mask);

  /**
   * @brief Scale a matrix column (and cost) by a constant - flipping bounds if
   * the constant is negative
   */
  BeersStatus scaleCol(const BeersInt col, const double scale_value);

  /**
   * @brief Scale a matrix row by a constant - flipping bounds if the constant
   * is negative
   */
  BeersStatus scaleRow(const BeersInt row, const double scale_value);

  /**
   * Other methods for specialist applications
   */

  /**
   * Methods for setting basis_ and solution_
   */

  /**
   * @brief Pass a BeersSolution instance to set the internal
   * BeersSolution instance. If any of col_value, col_dual and
   * row_dual is not set, the internal BeersSolution instance is not
   * updated
   */
  BeersStatus setSolution(const BeersSolution& solution);

  /**
   * @brief Pass a sparse primal solution
   */
  BeersStatus setSolution(const BeersInt num_entries, const BeersInt* index,
                          const double* value);

  /**
   * @brief Set the callback method to use for HiGHS
   */
  BeersStatus setCallback(BeersCallbackFunctionType user_callback,
                          void* user_callback_data = nullptr);
  BeersStatus setCallback(BeersCCallbackType c_callback,
                          void* user_callback_data = nullptr);

  /**
   * @brief Fork addition: install (or, with nullptr, remove) the
   * solver-driven external heuristic hook the MIP core invokes at its
   * native heuristic call points (see beers/mip/MipHeuristicHook.h).  The
   * hook is not owned and must outlive every subsequent run() call.
   */
  BeersStatus setMipHeuristicHook(BeersMipHeuristicHook* hook);

  /**
   * @brief Start callback of given type
   */
  BeersStatus startCallback(const int callback_type);
  BeersStatus startCallback(const BeersCallbackType callback_type);

  /**
   * @brief Stop callback of given type
   */
  BeersStatus stopCallback(const int callback_type);
  BeersStatus stopCallback(const BeersCallbackType callback_type);

  /**
   * @brief Use the BeersBasis passed to set the internal BeersBasis
   * instance. The origin string is used to identify the source of the
   * BeersBasis instance.
   */
  BeersStatus setBasis(const BeersBasis& basis, const std::string& origin = "");

  /**
   * @brief Clear the internal BeersBasis instance
   */
  BeersStatus setBasis();

  /**
   * @brief Report profiling
   */
  void reportProfiling() const;

  /**
   * @brief Close any open log file
   */
  BeersStatus closeLogFile();

  /**
   * @brief Interpret common qualifiers to string values
   */
  std::string presolveStatusToString(
      const BeersPresolveStatus presolve_status) const;
  std::string modelStatusToString(const BeersModelStatus model_status) const;
  std::string solutionStatusToString(const BeersInt solution_status) const;
  std::string basisStatusToString(const BeersBasisStatus basis_status) const;
  std::string basisValidityToString(const BeersInt basis_validity) const;

  /**
   * @brief Ensures that the global scheduler is initialized,
   * returning BeersStatus::kError if it has already been initialized,
   * but the threads option is nonzero and not equal to
   * this->max_threads_.
   */
  BeersStatus initializeMultiThreading();

  /**
   * @brief Releases all resources held by the global scheduler instance. It is
   * not thread-safe to call this function while calling run() or presolve() on
   * any other Beers instance in any thread. After this function has terminated
   * it is guaranteed that eventually all previously created scheduler threads
   * will terminate and allocated memory will be released. After this function
   * has returned the option value for the number of threads may be altered to a
   * new value before the next call to run() or presolve(). If the given bool
   * parameter has value true, then the function will not return until all
   * memory is freed, which might be desirable when debugging heap memory but
   * requires the calling thread to wait for all scheduler threads to wake-up
   * which is usually not necessary.
   */
  static void resetGlobalScheduler(bool blocking = false);

  /**
   * @brief If profiling is not nullptr, sets up profiling and copies
   * its pointer to Beers
   */
  void initializeProfiling(BeersProfiling* profiling);
  void initializeSingleThreadedProfiling(BeersProfiling* profiling);

  /**
   * @brief Clears and then initializes profiling
   */
  void resetProfiling();

  /**
   * @brief If Beers::profiling_ is not nullptr, clears profiling and
   * sets Beers::profiling_ to nullptr
   */
  void clearProfiling();

  /**
   * @brief Checks that pointer is not nullptr, and copies it to Beers
   */
  void setProfiling(BeersProfiling* profiling);

  // Start of advanced methods: only for internal use!

  // Nested methods below Beers::run()
  //
  // See third_party/highs/highs/BeersRun.md
  BeersStatus optimizeBeers();
  BeersStatus optimizeModel();
  BeersStatus calledOptimizeModel();
  // Used in MIP solver as minimal LP solve
  BeersStatus optimizeLp();

  // Cumulative deterministic simplex work (see HEkk::cumulative_synthetic_tick_).
  // A machine-independent stand-in for elapsed solve time.
  // The three counters stay monotone across a rebuild of the simplex
  // solver (selectSimplexSolver keeps them continuous at the switch).
  double cumulativeSyntheticTick() const {
    return simplex_tick_base_[0] + simplex_->cumulativeSyntheticTick();
  }
  // Cumulative INVERT work in HFactor build ticks (see
  // HEkk::cumulative_build_synthetic_tick_); not part of the value above.
  double cumulativeBuildSyntheticTick() const {
    return simplex_tick_base_[1] + simplex_->cumulativeBuildSyntheticTick();
  }
  // Cumulative PRICE/CHUZC/CHUZR work in entries visited (see
  // HEkk::cumulative_scan_work_); not part of either value above.
  double cumulativeScanWork() const {
    return simplex_tick_base_[2] + simplex_->cumulativeScanWork();
  }
  // Cumulative LP presolve and postsolve work of this instance (see
  // cumulative_presolve_work_); not part of any value above.
  double cumulativePresolveWork() const { return cumulative_presolve_work_; }
  double cumulativePostsolveWork() const { return cumulative_postsolve_work_; }
  // Stop the next LP presolves once their work (cumulativePresolveWork
  // units, per presolve run) passes `limit`; kBeersInf (the default)
  // removes the limit.  A stopped presolve hands on its partial reduction.
  void setPresolveWorkLimit(const double limit) {
    presolve_work_limit_ = limit;
  }
  // Stop the next MIP solves once their LP iterations reach `limit`, and cap
  // each of their simplex solves at the iterations left
  // (BeersMipSolver::submip_lp_iteration_limit); the int64_t maximum (the
  // default) removes the limit.  No effect on an LP solve.
  void setMipLpIterationLimit(const int64_t limit) {
    mip_lp_iteration_limit_ = limit;
  }
  // Whether an LP solve by an interior point method finishes with the
  // simplex solver (true, the default): the clean-up of the crossover basis
  // after postsolve, the clean-up after an unwelcome interior point status,
  // the primal simplex solve that settles presolve's unbounded-or-infeasible.
  // Off, such a solve runs no simplex: it returns the crossover basis of the
  // incumbent LP as postsolve leaves it for the caller's own solver to
  // finish, with model status kUnknown unless the KKT check of the
  // postsolved solution confirms optimality (kUnboundedOrInfeasible from
  // presolve is returned as it stands).
  void setIpmBasisCleanup(const bool on) { ipm_basis_cleanup_ = on; }
  bool ipmBasisCleanup() const { return ipm_basis_cleanup_; }
  const BeersSimplexStats& getSimplexStats() const {
    return simplex_->stats();
  }
  void reportSimplexStats(FILE* file) const {
    simplex_->reportStats(file);
  }

  /**
   * @brief Put a copy of the current iterate - basis; invertible
   * representation and dual edge weights - into storage within
   * HSimplexNla. Advanced method: for HiGHS MIP solver
   */
  BeersStatus putIterate();

  /**
   * @brief Get a copy of the iterate stored within HSimplexNla and
   * overwrite the current iterate. Advanced method: for HiGHS MIP
   * solver
   */
  BeersStatus getIterate();

  /**
   * @brief Get the dual edge weights (steepest/devex) in the order of
   * the basic indices or nullptr when they are not available.
   */
  const double* getDualEdgeWeights() const {
    return simplex_->dualEdgeWeights();
  }

  /**
   * @brief Gets the internal basic variable index array in the order
   * corresponding to calls to getBasisInverseRow, getBasisInverseCol,
   * getBasisSolve, getBasisTransposeSolve, getReducedRow and getReducedColumn.
   * Entries are indices of columns if in [0,num_col), and entries in [num_col,
   * num_col+num_row) are (num_col+row_index).
   */
  const BeersInt* getBasicVariablesArray() const;

  /**
   * @brief Form a row of \f$B^{-1}\f$ for basis matrix \f$B\f$,
   * returning the result in the given HVector buffer which is
   * expected to be setup with dimension num_row. The buffers
   * previous contents will be overwritten.
   */
  BeersStatus getBasisInverseRowSparse(const BeersInt row,
                                       HVector& row_ep_buffer);

  /**
   * @brief Generalisation of getColName and getRowName. Advanced
   * method: for HiGHS C++ and C API
   */
  BeersStatus getColOrRowName(const BeersLp& lp, const bool is_col,
                              const BeersInt index, std::string& name) const;

  void logHeader();

  /**
   * @brief Mark the one-shot library log header as already written, so it is
   *        never emitted for this Beers.
   *
   * logHeader() fires from the first model-mutating API call made while
   * output is on, which for an embedder that builds its model in stages puts
   * "Running HiGHS ..." wherever that first call happens to sit -- for the
   * bilevel driver, in the middle of the strategy-cut pass.  That driver
   * prints its own header naming the same HiGHS version, so the library one
   * is a duplicate in an arbitrary place.  Suppressing it this way rather
   * than by toggling output_flag keeps genuine warnings from those same
   * calls visible.
   */
  void suppressLogHeader() { written_log_header_ = true; }
 private:
  BeersSolution solution_;
  BeersBasis basis_;

  BeersModel model_;

  BeersModel presolved_model_;
  BeersTimer timer_;

  BeersCallback callback_;
  BeersOptions options_;
  BeersInfo info_;
  BeersRunData run_data_;
  std::vector<BeersObjectiveSolution> saved_objective_and_solution_;

  BeersPresolveStatus model_presolve_status_ =
      BeersPresolveStatus::kNotPresolved;
  BeersModelStatus model_status_ = BeersModelStatus::kNotset;


  HEkk ekk_instance_;
  // The simplex solver; declared after ekk_instance_, which the
  // built-in implementation refers to
  std::unique_ptr<BeersSimplexSolver> simplex_;
  // What simplex_ is: the built-in, the engine (registered factory), or
  // the failing placeholder of "beers-lp" without a registered factory
  enum class SimplexKind : uint8_t { kNone, kBuiltin, kEngine, kUnregistered };
  SimplexKind simplex_kind_ = SimplexKind::kNone;
  // Calls into simplex_ in progress (a callback inside one may change
  // options): no rebuild while it is nonzero
  int simplex_busy_ = 0;
  struct SimplexBusy {
    Beers& h;
    explicit SimplexBusy(Beers& beers) : h(beers) { ++h.simplex_busy_; }
    ~SimplexBusy() { --h.simplex_busy_; }
  };
  // Builds the simplex solver options_.bilevel_simplex_solver selects
  // when it is not the current one: the built-in for "highs", the
  // registered engine implementation for "beers-lp" (the failing
  // placeholder while none is registered). The current one exports what
  // it still owes and is cleared first; the new one starts without
  // retained data. Called at construction, after every option change and
  // at every solve entry; while a call into the simplex solver is in
  // progress the rebuild waits for the next solve entry.
  void selectSimplexSolver();
  // BeersSimplexPart bits of the answer parts the simplex solver holds
  // back after a direct answer (never set under the built-in)
  mutable uint8_t simplex_pending_ = kBeersSimplexPartNone;
  // setSimplexOwnBasis's BeersBasis for the object's own install
  BeersBasis own_basis_scratch_;
  // The LP object's class, handed to every simplex solver it builds
  BeersSimplexClass simplex_class_;
  // The direct path's scans of the incumbent LP, kept between calls: the
  // number of crossed bounds (lower > upper; -1 not known, kept exact
  // across bound edits) and whether a matrix value exceeds
  // simplex_large_value_ (-1 not known). Every other edit of the LP and
  // every in-place rewrite forgets them (simplexScansStale).
  mutable BeersInt simplex_crossed_ = -1;
  mutable int8_t simplex_large_ = -1;
  mutable double simplex_large_value_ = -1;
  // The offsets that keep the simplex work counters continuous across a
  // rebuild of the simplex solver
  double simplex_tick_base_[3] = {0, 0, 0};
  void simplexScansStale() {
    simplex_crossed_ = -1;
    simplex_large_ = -1;
  }
  // The crossed bounds among the entries of index_collection (cols, or
  // rows) of the incumbent LP
  BeersInt simplexCrossedAmong(const BeersIndexCollection& index_collection,
                               bool cols) const;
  // onLpRewritten, with the scans forgotten
  void simplexLpRewritten() {
    simplexScansStale();
    simplex_->onLpRewritten();
  }
  // Have the simplex solver write the pending ones of parts into
  // solution_ / basis_ before the object reads or rewrites them in place
  void materialiseSimplexAnswer(const uint8_t parts) const {
    if (simplex_pending_ & parts) exportSimplexAnswer(parts);
  }
  void exportSimplexAnswer(const uint8_t parts) const;
  // The request with its limits completed by the current options
  BeersSimplexRequest effectiveSimplexRequest(
      const BeersSimplexRequest& request) const;
  // Whether the skeleton of entry would only solve the incumbent LP
  // by simplex and check the answer (ownPathAdmissible), and in addition
  // from its useful basis without presolve (directSimplexPathAdmissible)
  bool ownSimplexPathAdmissible(const BeersSimplexEntry entry) const;
  // Forget pending parts that the object's code replaces as a whole
  void dropSimplexAnswer(const uint8_t parts) {
    simplex_pending_ &= static_cast<uint8_t>(~parts);
  }

  BeersPresolveLog presolve_log_;

  BeersProfiling* profiling_ = nullptr;

  BeersInt max_threads_ = 0;
  // This is strictly for debugging. It's used to check whether
  // returnFromOptimizeModel() was called after the previous call to
  // Beers::optimizeModel() and, assuming that this is always done, it checks
  // whether Beers::optimizeModel() is called recursively.
  bool called_return_from_optimize_model = true;
  BeersInt debug_optimize_call_num_ = 0;

  bool written_log_header_ = false;

  void reportModelStats() const;

  void exactResizeModel() {
    this->model_.lp_.exactResize();
    this->model_.hessian_.exactResize();
  }

  BeersStatus completeSolutionFromDiscreteAssignment();

  BeersStatus callSolveLp(
      BeersLp& lp, const std::string& message,
      BeersSimplexSolveKind kind = BeersSimplexSolveKind::kIncumbent);
  BeersStatus callSolveMip();
  BeersStatus callRunPostsolve(const BeersSolution& solution,
                               const BeersBasis& basis);

  PresolveComponent presolve_;
  // Deterministic LP presolve / postsolve work: per presolve run the
  // matrix edits (HPresolve::matrixEdits), the incoming nonzeros and
  // kPresolveWorkPerRowCol per row and column (Beers::runPresolve); per
  // postsolve the reductions undone, the 8-byte words of reduction data
  // read back and the nonzeros of the row-activity recompute.  Counted,
  // never timed; only ever added to; read by no HiGHS decision.
  static constexpr double kPresolveWorkPerRowCol = 4.0;
  double cumulative_presolve_work_ = 0.0;
  double cumulative_postsolve_work_ = 0.0;
  double presolve_work_limit_ = kBeersInf;
  int64_t mip_lp_iteration_limit_ = std::numeric_limits<int64_t>::max();
  // setIpmBasisCleanup
  bool ipm_basis_cleanup_ = true;
  BeersPresolveStatus runPresolve(const bool force_lp_presolve,
                                  const bool force_presolve = false);
  BeersPostsolveStatus runPostsolve();

  BeersStatus openWriteFile(const std::string& filename,
                            const std::string& method_name, FILE*& file,
                            BeersFileType& file_type) const;

  void reportModel(const BeersModel& model);
  void newBeersBasis();
  void forceBeersSolutionBasisSize();
  //
  // For cases where there is no solution data for the model, but its
  // status is proved otherwise. Sets the model status, then clears any solution
  // and basis data
  void setBeersModelStatusAndClearSolutionAndBasis(
      const BeersModelStatus model_status);

  // Clears derived model properties (like any presolved model and ray
  // information) that (unlike solution and basis) cannot be updated
  void clearDerivedModelProperties();

  // Clears the presolved model and its status
  void clearPresolve();

  // Clears the ray records
  void clearRayRecords() { simplex_->clearRayRecords(); }
  //
  // Methods to clear solver data for users in Beers class members
  // before (possibly) updating them with data from trying to solve
  // the incumbent model.
  //
  // Invalidates all solver data in Beers class members by calling
  // invalidateModelStatus(), invalidateSolution(), invalidateBasis(),
  // invalidateInfo(), invalidateRunData() and invalidateEkk()
  void invalidateSolverData();

  // Invalidates all solver dual data in Beers class members by calling
  // invalidateModelStatus() and invalidateInfo()
  //
  // Used when only the objective changes
  void invalidateSolverDualData();
  //
  // Invalidates the model status, solution_ and info_
  void invalidateModelStatusSolutionAndInfo();
  //
  // Invalidates the model status and info_
  void invalidateModelStatusAndInfo();
  //
  // Sets model status to BeersModelStatus::kNotset
  void invalidateModelStatus();
  //
  // Invalidates primal and dual solution
  void invalidateSolution();
  //
  // Invalidates basis
  void invalidateBasis();
  //
  // Invalidates info_ and resets the values of its members
  void invalidateInfo();
  //
  // Invalidates run_data_ and resets the values of its members
  void invalidateRunData();

  // Invalidates the simplex solver's retained data
  void invalidateEkk();

  BeersStatus returnFromWriteSolution(FILE* file,
                                      const BeersStatus return_status);
  BeersStatus returnFromOptimizeModel(const BeersStatus return_status,
                                      const bool undo_mods);
  BeersStatus returnFromBeers(const BeersStatus return_status);
  void reportSolvedLpQpStats();

  // Interface methods
  BeersStatus basisForSolution();
  BeersStatus addColsInterface(
      BeersInt ext_num_new_col, const double* ext_col_cost,
      const double* ext_col_lower, const double* ext_col_upper,
      BeersInt ext_num_new_nz, const BeersInt* ext_a_start,
      const BeersInt* ext_a_index, const double* ext_a_value);

  BeersStatus addRowsInterface(BeersInt ext_num_new_row,
                               const double* ext_row_lower,
                               const double* ext_row_upper,
                               BeersInt ext_num_new_nz,
                               const BeersInt* ext_ar_start,
                               const BeersInt* ext_ar_index,
                               const double* ext_ar_value);

  void deleteColsInterface(BeersIndexCollection& index_collection);

  void deleteRowsInterface(BeersIndexCollection& index_collection);

  void getColsInterface(const BeersIndexCollection& index_collection,
                        BeersInt& num_col, double* cost, double* lower,
                        double* upper, BeersInt& num_nz, BeersInt* start,
                        BeersInt* index, double* value) const;

  void getRowsInterface(const BeersIndexCollection& index_collection,
                        BeersInt& num_row, double* lower, double* upper,
                        BeersInt& num_nz, BeersInt* start, BeersInt* index,
                        double* value) const;

  void getCoefficientInterface(const BeersInt ext_row, const BeersInt ext_col,
                               double& value) const;

  BeersStatus changeIntegralityInterface(BeersIndexCollection& index_collection,
                                         const BeersVarType* usr_integrality);
  // order: the caller's set in its own order when the edit came as a set
  // (handed to the simplex solver's hook)
  BeersStatus changeCostsInterface(BeersIndexCollection& index_collection,
                                   const double* usr_col_cost,
                                   const BeersInt* order = nullptr);

  bool feasibleWrtBounds(const bool columns = true) const;
  BeersStatus changeColBoundsInterface(BeersIndexCollection& index_collection,
                                       const double* usr_col_lower,
                                       const double* usr_col_upper,
                                       const BeersInt* order = nullptr);
  BeersStatus changeRowBoundsInterface(BeersIndexCollection& index_collection,
                                       const double* usr_row_lower,
                                       const double* usr_row_upper,
                                       const BeersInt* order = nullptr);
  void changeCoefficientInterface(const BeersInt ext_row,
                                  const BeersInt ext_col,
                                  const double ext_new_value);
  BeersStatus scaleColInterface(const BeersInt col, const double scale_value);
  BeersStatus scaleRowInterface(const BeersInt row, const double scale_value);

  void setNonbasicStatusInterface(const BeersIndexCollection& index_collection,
                                  const bool columns);
  void appendNonbasicColsToBasisInterface(const BeersInt ext_num_new_col);
  void appendBasicRowsToBasisInterface(const BeersInt ext_num_new_row);

  BeersStatus getBasicVariablesInterface(BeersInt* basic_variables);
  BeersStatus basisSolveInterface(const vector<double>& rhs,
                                  double* solution_vector,
                                  BeersInt* solution_num_nz,
                                  BeersInt* solution_indices, bool transpose);

  void zeroIterationCounts();

  BeersStatus getDualRayInterface(bool& has_dual_ray, double* dual_ray_value);

  BeersStatus getPrimalRayInterface(bool& has_primal_ray,
                                    double* primal_ray_value);

  bool aFormatOk(const BeersInt num_nz, const BeersInt format);
  bool qFormatOk(const BeersInt num_nz, const BeersInt format);
  BeersStatus checkOptimality(const std::string& solver_type);
  void callLpKktCheck(const BeersLp& lp, const std::string& message = "");
  BeersStatus invertRequirementError(std::string method_name) const;

  BeersStatus handleInfCost();
  void restoreInfCost(BeersStatus& return_status);
  BeersStatus optionChangeAction();

  BeersStatus userScale(BeersUserScaleData& data);
  BeersStatus userUnscale(BeersUserScaleData& data);
  BeersStatus userScaleModel(BeersUserScaleData& data);
  BeersStatus userScaleSolution(BeersUserScaleData& data,
                                bool update_kkt = false);
  bool infeasibleBoundsOk();
};

#endif
