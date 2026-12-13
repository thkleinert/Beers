// -----------------------------------------------------------------------------
/// @file
/// @brief  Free-function operations on a fork-native Beers / BeersLp.
///
///         These replace the (now deleted) beers::util::BilevelModel
///         facade.  Each hgs_* free function is the exact native Beers/BeersLp
///         operation the old wrapper method performed; overloads are keyed by
///         arity so a uniform `recv.Method(...)` -> `hgs_method(recv, ...)`
///         rewrite is behaviour preserving.
///
///         Constraint sense ('<', '>', '=') and RHS are RECONSTRUCTED on demand
///         from the BeersLp row bounds (the same reconstruction the wrapper ran
///         once after read()).  For rows created with a single sense in
///         {<,>,=} -- the only rows this solver ever builds or reads -- the
///         reconstruction is bijective, so it is identical to the wrapper's
///         cached senses/RHS without any per-model cache.
// -----------------------------------------------------------------------------

#ifndef BEERS_DATA_MODEL_OPS_H
#define BEERS_DATA_MODEL_OPS_H 1

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Beers.h"
#include "beers/mip/AuxiliarySolve.h"
#pragma clang diagnostic pop

#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>

#include <beers/data/default_exception.hpp>
#include <beers/data/hgs_options.hpp>
#include <beers/data/solver_parameters.hpp>
#include <beers/data/mip_solver_exit_codes.hpp>

namespace beers
{
  namespace util
  {
    // Several helpers below pass std::vector<int>::data() to HiGHS as
    // BeersInt*.  That is only sound while the two types have identical
    // layout; under BEERSINT64=ON it would silently read 8 bytes per index
    // from a 4-byte-stride array.  Fail the build instead.
    static_assert(sizeof(BeersInt) == sizeof(int),
                  "bilevel model ops assume HighsInt == int; the "
                  "(HighsInt*) casts on std::vector<int>::data() are unsound "
                  "under HIGHSINT64=ON");

    // ------------------------------------------------------------------
    // constants (receiver-less)
    // ------------------------------------------------------------------
    inline constexpr char hgs_equal()          { return '='; }
    inline constexpr char hgs_less_equal()      { return '<'; }
    inline constexpr char hgs_greater_equal()   { return '>'; }
    inline constexpr char hgs_continuous()      { return 'C'; }
    inline constexpr char hgs_binary()          { return 'B'; }
    inline constexpr char hgs_integer()         { return 'I'; }
    inline constexpr int  hgs_maximize()        { return -1; }
    inline constexpr int  hgs_minimize()        { return 1; }
    inline double         hgs_infinity()        { return kBeersInf; }

    // ------------------------------------------------------------------
    // internal helpers
    // ------------------------------------------------------------------
    inline void hgs_check(BeersStatus status, const char* where)
    {
      if (status == BeersStatus::kError)
        throw beers::util::DefaultException(
          std::string("HGS_MODEL_OPS::") + where,
          "the solver returned an error status");
    }

    inline void hgs_sense_to_bounds(char sense, double rhs, double& lb, double& ub)
    {
      if      (sense == '<') { lb = -kBeersInf; ub = rhs;       }
      else if (sense == '>') { lb = rhs;        ub = kBeersInf; }
      else                   { lb = rhs;        ub = rhs;       }
    }

    inline BeersVarType hgs_char_to_vartype(char type)
    {
      if (type == 'I' || type == 'B') return BeersVarType::kInteger;
      return BeersVarType::kContinuous;
    }

    inline char hgs_vartype_to_char(BeersVarType vtype)
    {
      switch (vtype)
        {
        case BeersVarType::kInteger:     return 'I';
        case BeersVarType::kSemiInteger: return 'I';
        default:                         return 'C';
        }
    }

    // Set output flags on a fresh Beers model (wrapper ctor default: off).
    // (On the untuned LP side the three cross-solve simplex carries this
    // used to opt into do not exist: every Beers keeps the upstream
    // per-solve behaviour.)
    inline void hgs_init(Beers& m, bool output = false)
    {
      m.setOptionValue("output_flag", output);
      m.setOptionValue("log_to_console", output);
    }

    // ------------------------------------------------------------------
    // sense / rhs reconstruction from row bounds (see file header)
    // ------------------------------------------------------------------
    inline char hgs_constr_sense(const Beers& m, int idx)
    {
      const BeersLp& lp = m.getLp();
      const double lo = lp.row_lower_[idx];
      const double hi = lp.row_upper_[idx];
      const bool lo_inf = lo <= -kBeersInf / 2;
      const bool hi_inf = hi >=  kBeersInf / 2;
      // A FREE row has no (sense, rhs) representation; mapping it to '=' 0
      // would force it to equal zero (silently over-constrained).  No
      // current producer creates free rows (HMpsFF drops non-objective N
      // rows), so fail loudly if one ever appears.
      if (lo_inf && hi_inf)
        throw beers::util::DefaultException(
          "HGS_MODEL_OPS::constr_sense",
          "free row " + std::to_string(idx) +
            " has no sense/rhs representation");
      if (lo_inf)           return '<';
      if (hi_inf)           return '>';
      if (lo == hi)         return '=';
      return '<';
    }

    // True for a RANGED row: both bounds finite and different.  Such a row
    // cannot be represented by the single (sense, rhs) pair the two getters
    // below reconstruct -- they map it to '<' with rhs = row_upper, DROPPING
    // the lower side.  Callers that normalize senses must check this and
    // warn (see instance_loader.hpp).
    inline bool hgs_constr_is_ranged(const Beers& m, int idx)
    {
      const BeersLp& lp = m.getLp();
      const double lo = lp.row_lower_[idx];
      const double hi = lp.row_upper_[idx];
      const bool lo_inf = lo <= -kBeersInf / 2;
      const bool hi_inf = hi >=  kBeersInf / 2;
      return !lo_inf && !hi_inf && lo != hi;
    }

    inline double hgs_constr_rhs(const Beers& m, int idx)
    {
      const BeersLp& lp = m.getLp();
      const double lo = lp.row_lower_[idx];
      const double hi = lp.row_upper_[idx];
      const bool lo_inf = lo <= -kBeersInf / 2;
      const bool hi_inf = hi >=  kBeersInf / 2;
      if (lo_inf && hi_inf)
        throw beers::util::DefaultException(
          "HGS_MODEL_OPS::constr_rhs",
          "free row " + std::to_string(idx) +
            " has no sense/rhs representation");
      if (lo_inf)           return hi;
      if (hi_inf)           return lo;
      if (lo == hi)         return lo;
      return hi;
    }

    // ------------------------------------------------------------------
    // scalar getters
    // ------------------------------------------------------------------
    inline int hgs_num_vars(const Beers& m)    { return int(m.getNumCol()); }
    inline int hgs_num_constrs(const Beers& m) { return int(m.getNumRow()); }

    inline double hgs_lb(const Beers& m, int idx) { return m.getLp().col_lower_[idx]; }
    inline double hgs_ub(const Beers& m, int idx) { return m.getLp().col_upper_[idx]; }

    // RHS getter (reconstructed); the setter is hgs_rhs(Beers&, int, double).
    inline double hgs_rhs(const Beers& m, int idx) { return hgs_constr_rhs(m, idx); }

    inline double hgs_x(const Beers& m, int idx)
    {
      const BeersSolution& sol = m.getSolution();
      if (idx >= int(sol.col_value.size()))
        throw beers::util::DefaultException("HGS_MODEL_OPS", "X: index out of range");
      return sol.col_value[idx];
    }

    inline std::string hgs_var_name(const Beers& m, int idx)
    {
      std::string name;
      hgs_check(const_cast<Beers&>(m).getColName(idx, name), "VarName");
      return name;
    }

    inline std::string hgs_constr_name(const Beers& m, int idx)
    {
      std::string name;
      hgs_check(const_cast<Beers&>(m).getRowName(idx, name), "ConstrName");
      return name;
    }

    // Bulk row extraction (all rows in one Beers::getRows call).
    //
    // Beers::getRows(from,to,...) does O(num_row) internal bookkeeping
    // (building an index mask over ALL rows, see getSubVectorsTranspose in
    // BeersLpUtils.cpp) EVERY call, regardless of how many rows are actually
    // requested -- calling it once per row to get per-row nnz/lhs data
    // is therefore O(num_row^2), not
    // O(num_row). Fetching the full [0, num_row-1] range in a single call
    // pays that O(num_row) setup cost exactly once; num_nz(idx) and the
    // per-row slice are then O(1)/O(row nnz) lookups into the result below.
    // (The per-row hgs_constr_num_nz/hgs_lhs helpers this replaced are gone.)
    struct HgsAllConstrsLhs
    {
      std::vector<int> row_start; // size num_row + 1
      std::vector<int> var_idxs;  // size total nnz
      std::vector<double> coeffs; // size total nnz
      int num_nz(int idx) const { return row_start[idx + 1] - row_start[idx]; }
    };

    inline HgsAllConstrsLhs hgs_all_constrs_lhs(const Beers& m)
    {
      HgsAllConstrsLhs result;
      const BeersInt num_row = const_cast<Beers&>(m).getNumRow();
      result.row_start.assign(size_t(num_row) + 1, 0);
      if (num_row == 0) return result;

      BeersInt num_row_out, num_nz;
      // pass 1: sizes only (start filled, index/value left null)
      const_cast<Beers&>(m).getRows(BeersInt(0), BeersInt(num_row - 1), num_row_out,
                                    nullptr, nullptr, num_nz,
                                    result.row_start.data(), nullptr, nullptr);
      result.var_idxs.resize(num_nz);
      result.coeffs.resize(num_nz);
      // pass 2: fill index/value now that buffers are sized
      const_cast<Beers&>(m).getRows(BeersInt(0), BeersInt(num_row - 1), num_row_out,
                                    nullptr, nullptr, num_nz,
                                    result.row_start.data(),
                                    (BeersInt*)result.var_idxs.data(),
                                    result.coeffs.data());
      // getRows only fills row_start[0..num_row-1] (the per-row start
      // offsets); it does NOT write a num_row+1'th sentinel entry, so the
      // last row's end boundary is only known via the separately-returned
      // total num_nz. Set it explicitly to make row_start a proper
      // (num_row+1)-length CSR array, as num_nz(idx) assumes.
      result.row_start[num_row] = num_nz;
      return result;
    }

    inline double hgs_obj_val(const Beers& m)
    {
      return const_cast<Beers&>(m).getObjectiveValue();
    }

    inline double hgs_mip_dual_bound(const Beers& m)
    {
      double lb = -kBeersInf;
      const_cast<Beers&>(m).getInfoValue("mip_dual_bound", lb);
      return lb;
    }

    inline int64_t hgs_mip_node_count(const Beers& m)
    {
      int64_t n = 0;
      const_cast<Beers&>(m).getInfoValue("mip_node_count", n);
      return n;
    }

    inline int hgs_model_sense(const Beers& m)
    {
      ObjSense sense;
      const_cast<Beers&>(m).getObjectiveSense(sense);
      return (sense == ObjSense::kMaximize) ? -1 : 1;
    }

    inline char hgs_vtype(const Beers& m, int idx)
    {
      BeersVarType vtype;
      hgs_check(const_cast<Beers&>(m).getColIntegrality(BeersInt(idx), vtype), "VType get");
      return hgs_vartype_to_char(vtype);
    }

    // The version is a build constant: the config banner prints it before
    // any model object exists.
    inline std::string hgs_version()
    {
      return std::string("HiGHS ") + highsVersion();
    }

    // ------------------------------------------------------------------
    // setters
    // ------------------------------------------------------------------
    inline void hgs_lb(Beers& m, int idx, double value)
    {
      hgs_check(m.changeColBounds(BeersInt(idx), value, m.getLp().col_upper_[idx]), "LB set");
    }

    inline void hgs_ub(Beers& m, int idx, double value)
    {
      hgs_check(m.changeColBounds(BeersInt(idx), m.getLp().col_lower_[idx], value), "UB set");
    }

    inline void hgs_obj_coeff(Beers& m, int idx, double value)
    {
      hgs_check(m.changeColCost(BeersInt(idx), value), "ObjCoeff set");
    }

    // batch objective set (wrapper ObjCoeffs(vector))
    inline void hgs_obj_coeffs(Beers& m, const std::vector<double>& coeffs)
    {
      BeersInt num_col = m.getNumCol();
      if ((BeersInt)coeffs.size() < num_col) num_col = (BeersInt)coeffs.size();
      if (num_col == 0) return;
      hgs_check(m.changeColsCost(0, num_col - 1, coeffs.data()), "ObjCoeffs set");
    }

    // Sparse objective set: only touches the given columns, O(idx.size())
    // instead of O(num_col) -- see Beers::changeColsCost(num_set_entries,
    // set, cost) / changeLpCosts, which loop over the SET, not the whole
    // model, when given a set (as opposed to an interval or mask). Used to
    // re-point a re-solved LP's objective at a new sparse row/column vector
    // without resetting -- and re-validating -- every other column's cost
    // on every call (the pattern the deleted optimize_over used).
    inline std::vector<double> hgs_obj_coeffs(Beers& m, int num_vars)
    {
      std::vector<double> coeffs(num_vars, 0.0);
      if (num_vars == 0) return coeffs;
      BeersInt num_col, num_nz;
      m.getCols(0, (BeersInt)num_vars - 1, num_col, coeffs.data(), nullptr, nullptr,
                num_nz, nullptr, nullptr, nullptr);
      return coeffs;
    }

    inline double hgs_obj_offset(const Beers& m)
    {
      return m.getLp().offset_;
    }

    inline void hgs_obj_offset(Beers& m, double offset)
    {
      hgs_check(m.changeObjectiveOffset(offset), "ObjOffset set");
    }

    inline void hgs_model_sense(Beers& m, int model_sense)
    {
      ObjSense sense = (model_sense == -1) ? ObjSense::kMaximize : ObjSense::kMinimize;
      hgs_check(m.changeObjectiveSense(sense), "ModelSense set");
    }

    inline void hgs_vtype(Beers& m, int idx, char vtype)
    {
      hgs_check(m.changeColIntegrality(BeersInt(idx), hgs_char_to_vartype(vtype)), "VType set");
    }

    // Batched variant over a contiguous range [from, to]: ONE
    // changeColsIntegrality call. The per-column setter above is O(num_col)
    // PER CALL inside HiGHS (a full BeersOptions copy plus an isMip() scan
    // of the whole integrality vector), so a loop over it is O(num_col^2)
    // -- 400+ s of the supportcase19_0_100 build went into exactly that.
    //
    // PRECONDITION: only for models built by ModelBuilder (i.e. through
    // hgs_add_var/hgs_add_vars, whose hgs_char_to_vartype yields ONLY
    // kContinuous or kInteger). This writes `vtype` unconditionally over
    // the whole range, whereas the per-column loops it replaced read the
    // current type first and rewrote only integer/binary columns -- so on
    // a model that can hold kSemiContinuous or kImplicitInteger (e.g. one
    // filled by Beers::passModel or read from MPS) this would silently
    // clobber those types instead of preserving them.
    inline void hgs_vtype_range(Beers& m, int from, int to, char vtype)
    {
      if (to < from) return;
      std::vector<BeersVarType> types(size_t(to - from + 1),
                                      hgs_char_to_vartype(vtype));
      hgs_check(m.changeColsIntegrality(BeersInt(from), BeersInt(to),
                                        types.data()),
                "VType range set");
    }

    // Same batching for a NON-contiguous column set (one changeColsIntegrality
    // set call instead of one changeColIntegrality per column). Same
    // precondition as hgs_vtype_range above.
    //
    // The set overload sorts internally but REJECTS duplicates (its create()
    // reports kIndexCollectionCreateIllegalSetOrder, which hgs_check turns
    // into a throw), so deduplicate here rather than trusting every caller's
    // index list to be unique.
    inline void hgs_vtype_set(Beers& m, std::vector<int> cols, char vtype)
    {
      if (cols.empty()) return;
      std::sort(cols.begin(), cols.end());
      cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
      std::vector<BeersVarType> types(cols.size(), hgs_char_to_vartype(vtype));
      hgs_check(m.changeColsIntegrality(BeersInt(cols.size()),
                                        (const BeersInt*)cols.data(),
                                        types.data()),
                "VType set-of-columns set");
    }

    inline void hgs_constr_sense(Beers& m, int idx, char sense)
    {
      const double rhs = hgs_constr_rhs(m, idx);
      double lb, ub;
      hgs_sense_to_bounds(sense, rhs, lb, ub);
      hgs_check(m.changeRowBounds(BeersInt(idx), lb, ub), "ConstrSense set");
    }

    inline void hgs_rhs(Beers& m, int idx, double rhs)
    {
      const char sense = hgs_constr_sense(m, idx);
      double lb, ub;
      hgs_sense_to_bounds(sense, rhs, lb, ub);
      hgs_check(m.changeRowBounds(BeersInt(idx), lb, ub), "RHS set");
    }

    // ------------------------------------------------------------------
    // model construction
    // ------------------------------------------------------------------
    inline void hgs_add_var(Beers& m, double lb, double ub, double obj, char type,
                            std::string name = "")
    {
      hgs_check(m.addCol(obj, lb, ub, 0, nullptr, nullptr), "addVar");
      BeersInt col = m.getNumCol() - 1;
      if (type == 'I' || type == 'B')
        m.changeColIntegrality(col, BeersVarType::kInteger);
      if (!name.empty())
        m.passColName(col, name);
    }

    inline void hgs_add_vars(Beers& m, int numvars,
                             const std::vector<double>& lbs,
                             const std::vector<double>& ubs,
                             const std::vector<char>& types,
                             const std::vector<std::string>& names = std::vector<std::string>())
    {
      std::vector<double> costs(numvars, 0.0);
      hgs_check(m.addCols(numvars, costs.data(), lbs.data(), ubs.data(),
                          0, nullptr, nullptr, nullptr), "addVars");
      BeersInt base = m.getNumCol() - numvars;
      // Integrality in ONE batched call: the per-column setter is
      // O(num_col) inside HiGHS, so a per-column loop over a large block
      // is quadratic (see hgs_vtype_range).
      bool any_integer = false;
      std::vector<BeersVarType> vtypes(numvars, BeersVarType::kContinuous);
      for (int i = 0; i < numvars; ++i)
        if (types[i] == 'I' || types[i] == 'B')
          {
            vtypes[i] = BeersVarType::kInteger;
            any_integer = true;
          }
      if (any_integer)
        hgs_check(m.changeColsIntegrality(base, base + (BeersInt)numvars - 1,
                                          vtypes.data()),
                  "addVars integrality");
      for (int i = 0; i < numvars; ++i)
        if (!names.empty() && !names[i].empty())
          m.passColName(base + (BeersInt)i, names[i]);
    }

    inline void hgs_add_constr(Beers& m, int numnz, const std::vector<int>& var_idxs,
                               const std::vector<double>& coeffs, char sense, double rhs,
                               std::string name = "")
    {
      double lb, ub;
      hgs_sense_to_bounds(sense, rhs, lb, ub);
      hgs_check(m.addRow(lb, ub, (BeersInt)numnz, (const BeersInt*)var_idxs.data(),
                         coeffs.data()), "addConstr");
      if (!name.empty())
        m.passRowName(m.getNumRow() - 1, name);
    }

    inline void hgs_add_constrs(Beers& m, int numconstrs, int numnzs,
                                const std::vector<int>& row_begins,
                                const std::vector<int>& col_indices,
                                const std::vector<double>& coeffs,
                                const std::vector<char>& senses,
                                const std::vector<double>& rhs,
                                const std::vector<std::string>& names)
    {
      std::vector<double> lbs(numconstrs), ubs(numconstrs);
      for (int i = 0; i < numconstrs; ++i)
        hgs_sense_to_bounds(senses[i], rhs[i], lbs[i], ubs[i]);
      hgs_check(m.addRows(numconstrs, lbs.data(), ubs.data(), (BeersInt)numnzs,
                          (const BeersInt*)row_begins.data(),
                          (const BeersInt*)col_indices.data(), coeffs.data()), "addConstrs");
      BeersInt base = m.getNumRow() - numconstrs;
      for (int i = 0; i < numconstrs; ++i)
        if (!names.empty() && !names[i].empty())
          m.passRowName(base + (BeersInt)i, names[i]);
    }

    // ------------------------------------------------------------------
    // quadratic objective: its nonzero count, for the refusal of an
    // instance with a quadratic objective
    // ------------------------------------------------------------------
    inline int hgs_num_qnzs(const Beers& m)
    {
      const BeersHessian& h = m.getModel().hessian_;
      return h.dim_ > 0 ? int(h.numNz()) : 0;
    }

    // ------------------------------------------------------------------
    // options
    // ------------------------------------------------------------------
    inline void hgs_set_int_option(Beers& m, const std::string& name, BeersInt value)
    { m.setOptionValue(name, value); }
    inline void hgs_set_string_option(Beers& m, const std::string& name, const std::string& value)
    { m.setOptionValue(name, value); }

    inline std::string hgs_int_param_name(SolverIntParam name)
    {
      switch (name)
        {
        case SolverIntParam::OUTPUT_FLAG:    return "output_flag";
        case SolverIntParam::NUM_THREADS:    return "threads";
        case SolverIntParam::PRESOLVE:       return "presolve";
        case SolverIntParam::LP_METHOD:      return "simplex_strategy";
        default:                               return "";
        }
    }

    inline std::string hgs_real_param_name(SolverRealParam name)
    {
      switch (name)
        {
        case SolverRealParam::TIME_LIMIT:                return "time_limit";
        default:                                           return "";
        }
    }

    inline void hgs_param(Beers& m, SolverIntParam name, int val, bool output = true)
    {
      std::string param = hgs_int_param_name(name);
      if (param.empty()) return;
      if (name == SolverIntParam::OUTPUT_FLAG)
        {
          bool flag = (val != 0);
          m.setOptionValue("output_flag", flag);
          m.setOptionValue("log_to_console", flag);
        }
      else if (name == SolverIntParam::PRESOLVE)
        {
          m.setOptionValue("presolve", val != 0 ? "on" : "off");
        }
      else if (name == SolverIntParam::LP_METHOD)
        {
          if (val == 3)
            m.setOptionValue("solver", "ipm");
          else
            {
              m.setOptionValue("solver", (val == 0) ? "choose" : "simplex");
              BeersInt strategy = (val == 1) ? 4 : (val == 2) ? 1 : 0;
              m.setOptionValue("simplex_strategy", strategy);
            }
        }
      else
        {
          m.setOptionValue(param, (BeersInt)val);
        }
      if (output)
        std::cout << "Set parameter " << param << " to " << val << "." << std::endl;
    }

    // The auxiliary LPs' preamble (formerly hgs_aux_lp) is aux_lp.h's
    // aux_lp_settings / make_aux_lp: they run on the solver-neutral LP
    // interface.

    inline void hgs_param(Beers& m, SolverRealParam name, double val, bool output = true)
    {
      std::string param = hgs_real_param_name(name);
      if (param.empty()) return;
      m.setOptionValue(param, (double)val);
      if (output)
        std::cout << "Set parameter " << param << " to " << val << "." << std::endl;
    }


    // ------------------------------------------------------------------
    // solve / io  (update() is a wrapper no-op: HiGHS updates lazily)
    // ------------------------------------------------------------------
    inline void hgs_update(Beers&) {}

    inline void hgs_optimize(Beers& m, const std::vector<double>& mip_start = std::vector<double>())
    {
      if (!mip_start.empty() && (BeersInt)mip_start.size() == m.getNumCol())
        {
          BeersSolution start;
          start.col_value = mip_start;
          start.value_valid = true;
          m.setSolution(start);
        }
      // A serial model (threads=1) solved on a thread whose scheduler has
      // more threads would make run() refuse the solve -- silently for a
      // silent model (see beers/mip/AuxiliarySolve.h).  The callers left
      // are the KKT MIP and the PADM blocks (the auxiliary LPs run on the LP
      // interface, whose LpThreads::kSerial does the same per solve);
      // should a serial one be solved on a scheduler thread, run it
      // serially rather than not at all, for this call only.
      // Any other mismatch (a main or PADM model given a thread count its
      // thread does not have) is a configuration error and still surfaces as
      // one.
      bool restore_threads = false;
      std::string saved_parallel;
      {
        const int attached = beers::parallel::attached_num_threads();
        BeersInt threads = 0;
        m.getOptionValue("threads", threads);
        if (attached > 1 && threads == 1)
          {
            m.getOptionValue("parallel", saved_parallel);
            m.setOptionValue("threads", (BeersInt)attached);
            m.setOptionValue("parallel", kBeersOffString);
            restore_threads = true;
          }
      }
      const BeersStatus rc = m.run();
      if (restore_threads)
        {
          m.setOptionValue("threads", (BeersInt)1);
          m.setOptionValue("parallel", saved_parallel);
        }
      // kSolveError is a DIAGNOSED outcome, not an opaque failure: the MIP
      // solver sets it when the solution it would otherwise have reported as
      // optimal violates a complementarity pair of the original model (see
      // BeersMipSolver::cleanupSolve).  beersStatusFromBeersModelStatus maps
      // every *Error model status to BeersStatus::kError, so letting
      // hgs_check throw here would replace the solver's own verdict with
      // "the solver returned an error status" and skip the solving report
      // entirely.  Let it through instead: hgs_status turns kSolveError into
      // MIPSolverExitCode::NUMERIC, which the solver renders as "Numerical
      // trouble".  Every other error status still throws.
      if (const_cast<Beers&>(m).getModelStatus() == BeersModelStatus::kSolveError)
        return;
      hgs_check(rc, "optimize");
    }

    inline MIPSolverExitCode hgs_status(const Beers& m)
    {
      BeersModelStatus status = const_cast<Beers&>(m).getModelStatus();
      switch (status)
        {
        case BeersModelStatus::kNotset:                return MIPSolverExitCode::LOADED;
        case BeersModelStatus::kOptimal:               return MIPSolverExitCode::OPTIMAL;
        case BeersModelStatus::kInfeasible:            return MIPSolverExitCode::INFEASIBLE;
        case BeersModelStatus::kUnboundedOrInfeasible: return MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED;
        case BeersModelStatus::kUnbounded:             return MIPSolverExitCode::UNBOUNDED;
        // objective_bound stops the dual simplex of a plain LP (the MIP
        // solver only uses it as a cutoff); objective_target stops the MIP
        // at a good enough incumbent.  Kept apart: the solver reports the
        // target as "Objective target reached" with its bounds, which a
        // bound stop is not (issue #156).
        case BeersModelStatus::kObjectiveBound:        return MIPSolverExitCode::CUTOFF;
        case BeersModelStatus::kObjectiveTarget:       return MIPSolverExitCode::USER_OBJ_LIMIT;
        case BeersModelStatus::kTimeLimit:             return MIPSolverExitCode::TIME_LIMIT;
        // A user interrupt is only ever raised by our own deterministic
        // tick clamp on PADM sub-solves (see PadmReformulation::solve_1st/
        // solve_2nd): it is a budget stop exactly like kTimeLimit, just
        // denominated in synthetic ticks instead of wall seconds.
        case BeersModelStatus::kInterrupt:             return MIPSolverExitCode::TIME_LIMIT;
        case BeersModelStatus::kIterationLimit:        return MIPSolverExitCode::ITERATION_LIMIT;
        case BeersModelStatus::kSolutionLimit:         return MIPSolverExitCode::SOLUTION_LIMIT;
        case BeersModelStatus::kMemoryStop:            return MIPSolverExitCode::MEMORY_STOP;
        case BeersModelStatus::kSolveError:            return MIPSolverExitCode::NUMERIC;
        case BeersModelStatus::kUnknown:               return MIPSolverExitCode::SUBOPTIMAL;
        default:
          throw beers::util::DefaultException(
            "HGS_MODEL_OPS",
            std::string("Unknown model status = ")
              + std::to_string(static_cast<int>(status)));
        }
    }

    // Total over BeersModelStatus by construction: never throws, returning
    // `fallback` for anything hgs_status does not map.
    //
    // FOR THE PADM SUB-SOLVE PATH ONLY.  hgs_status's throwing `default:` is
    // correct at its other library call site, the KKT MIP (KktReformulation::run_mip),
    // where a non-throwing default would silently convert
    // kModelError/kLoadError from a surfaced error into an ordinary "not
    // optimal" branch.  Do NOT "simplify" this by making hgs_status total.
    // The auxiliary LPs (aux_lp.h) keep the same invariant differently:
    // aux_lp_exit_code maps a failed LP solve to NUMERIC, a "not optimal"
    // outcome the sites handle, and reports it on stderr with the LP's
    // native status, so an error never turns silently into "not optimal".
    //
    // On the PADM path the throw is wrong for a different reason: it unwinds
    // out of solve_1st/solve_2nd, out of resume(), and is caught by
    // padm_root_giveup, which returns an EMPTY candidate -- discarding an
    // incumbent already standing in best_upper_bound_.  That is exactly the
    // lost-incumbent failure 3.1 fixed at the mapper level, one frame further
    // up (backlog 3.11).
    //
    // Seven enumerators reach it today: kLoadError, kModelError,
    // kPresolveError, kPostsolveError, kModelEmpty, kMemoryLimit and
    // kBeersInterrupt.  (kInterrupt IS mapped -- it is our own tick clamp --
    // but kBeersInterrupt is a distinct, later enumerator and is not.)
    // Written as a catch rather than a seven-case list so a future upstream
    // enumerator cannot cost an incumbent either.
    inline MIPSolverExitCode hgs_status_or(const Beers& m,
                                           MIPSolverExitCode fallback) noexcept
    {
      try { return hgs_status(m); }
      catch (...) { return fallback; }
    }


    // POSIX-shell single-quote: safe against spaces and metacharacters in
    // user-supplied paths handed to std::system.
    std::string hgs_shell_quote(const std::string& s);

    void hgs_read(Beers& m, std::string filename);

    inline void hgs_write(const Beers& m, std::string filename = "default.lp")
    {
      hgs_check(const_cast<Beers&>(m).writeModel(filename), "write");
    }

    // ------------------------------------------------------------------
    // complementarity registration (fork-native)
    // ------------------------------------------------------------------
    // at_upper selects which of s_col's own model bounds the s-side residual
    // is measured from (see Beers::addComplementarityPair): false keeps the
    // historic "value vs zero lower bound" semantic, true reads "s_col at
    // its UPPER bound, or lam_col == 0" -- a variable-bound complementarity
    // with no slack column and no defining row.
    inline void hgs_add_compl_pair(Beers& m, int s_col, int lam_col,
                                   bool at_upper = false)
    {
      hgs_check(m.addComplementarityPair((BeersInt)s_col, (BeersInt)lam_col,
                                         at_upper),
                "addComplementarityPair");
    }

    // at_upper selects which of `row`'s own bounds the residual is measured
    // from (see Beers::addComplementarityRowPair), mirroring the column-pair
    // helper above: 1 = upper (<= row), 0 = lower (>= row), -1 (default) =
    // infer from the row's bound structure.  Inference covers every row the
    // bilevel layer registers -- the loader normalizes each LL row to a
    // single sense -- so callers pass nothing.  A RANGED row must name its
    // side and takes one call per side.
    inline void hgs_add_compl_row_pair(Beers& m, int row, int lam_col,
                                       int at_upper = -1)
    {
      hgs_check(m.addComplementarityRowPair((BeersInt)row, (BeersInt)lam_col,
                                            (BeersInt)at_upper),
                "addComplementarityRowPair");
    }

  } // namespace util
} // namespace beers

#endif // BEERS_DATA_MODEL_OPS_H
