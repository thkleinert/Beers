// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for InstanceLoader (see instance_loader.h): MPS
///         + .aux parsing and the assembly of InstanceData (variable/constraint
///         index conversion maps, the C/D/H matrix splits, the refusal of a
///         quadratic objective).  The small constructors stay inline in the
///         header.
// -----------------------------------------------------------------------------

#include <beers/data/instance_loader.h>
#include <beers/util/log_layout.hpp>

namespace beers
{
  namespace util
  {
InstanceLoader::InstanceData
InstanceLoader::get_instance_data()
      {
	// Per-step wall times of the load phase (BEERS_LOAD_TIMING=1): the
	// "instance load" figure hides whether a slow load is the MPS parse, the aux parse or our own
	// post-processing.
	load_timing_ = ::beers::util::beers_env_on("BEERS_LOAD_TIMING", false);

	const auto t0 = std::chrono::steady_clock::now();
	if (!in_memory_)
	  get_aux_data();
	stamp_load(t0, "aux parse");

	get_mps_data();

	// The matrices, vectors, index lists and stats have already been written
	// straight into result_ (the members above are references into it).  Only
	// the derived sizes remain to be filled in.
	result_.num_primal_vars           = ul_num_vars_ + ll_num_vars_;
	result_.ul_num_primal_vars        = ul_num_vars_;
	result_.ll_num_primal_vars        = ll_num_vars_;
	result_.num_primal_constraints    = ul_num_constrs_ + ll_num_constrs_;
	result_.ul_num_primal_constraints = ul_num_constrs_;
	result_.ll_num_primal_constraints = ll_num_constrs_;

	result_.linking_vars_idxs   = result_.C.unique_cols();

	result_.ll_num_var_with_lb  = ll_var_with_lb_idxs_.size();
	result_.ll_num_var_with_ub  = ll_var_with_ub_idxs_.size();
	result_.num_linking_variables = result_.linking_vars_idxs.size();

	return std::move(result_);
      }

InstanceLoader::InstanceLoader(const HighsLp& lp, const IndexVector& ll_cols,
			       const RealVector& ll_obj, IntValue ll_obj_sense,
			       const IndexVector& ll_rows)
	: InstanceLoader(std::string(), std::string())
      {
	const std::string e_where("InstanceLoader");
	if (ll_obj.size() != ll_cols.size())
	  throw beers::util::DefaultException(e_where, "the follower objective must have one coefficient per follower column");
	if (ll_obj_sense != 1 && ll_obj_sense != -1)
	  throw beers::util::DefaultException(e_where, "the follower objective sense must be 1 (minimize) or -1 (maximize)");
	if (mps_model_.passModel(lp) != HighsStatus::kOk)
	  throw beers::util::DefaultException(e_where, "the model given in memory is not valid");
	in_memory_ = true;
	ll_num_vars_ = Dimension(ll_cols.size());
	ll_num_constrs_ = Dimension(ll_rows.size());
	ll_obj_sense_ = ll_obj_sense;

	// The follower's columns and rows, sorted and without repetition, as
	// resolve_aux_names_to_indices() gives them.
	std::vector<std::pair<Index, Real>> var_idx_coeff;
	var_idx_coeff.reserve(ll_cols.size());
	for (std::size_t pos = 0; pos < ll_cols.size(); ++pos)
	  {
	    if (ll_cols[pos] < 0 || ll_cols[pos] >= lp.num_col_)
	      throw beers::util::DefaultException(e_where, "a follower column index is out of range");
	    var_idx_coeff.emplace_back(ll_cols[pos], ll_obj[pos]);
	  }
	std::sort(var_idx_coeff.begin(), var_idx_coeff.end());
	for (const auto& p : var_idx_coeff)
	  {
	    if (!ll_orig_vars_idxs_.empty() && ll_orig_vars_idxs_.back() == p.first)
	      throw beers::util::DefaultException(e_where, "a follower column is given twice");
	    ll_orig_vars_idxs_.push_back(p.first);
	    ll_obj_coeffs_.push_back(p.second);
	  }

	ll_orig_constrs_idxs_ = ll_rows;
	std::sort(ll_orig_constrs_idxs_.begin(), ll_orig_constrs_idxs_.end());
	for (std::size_t pos = 0; pos < ll_orig_constrs_idxs_.size(); ++pos)
	  {
	    if (ll_orig_constrs_idxs_[pos] < 0 || ll_orig_constrs_idxs_[pos] >= lp.num_row_)
	      throw beers::util::DefaultException(e_where, "a follower row index is out of range");
	    if (pos > 0 && ll_orig_constrs_idxs_[pos] == ll_orig_constrs_idxs_[pos - 1])
	      throw beers::util::DefaultException(e_where, "a follower row is given twice");
	  }
      }

void
InstanceLoader::get_aux_data()
      {
	util::AUXFileParser::parse_aux_file(
	  aux_filename_, ll_num_vars_, ll_num_constrs_, ll_var_names_,
	  ll_constr_names_, ll_obj_coeffs_, ll_obj_sense_);
      }

void
InstanceLoader::resolve_aux_names_to_indices()
      {
	std::map<std::string, Index> var_name_to_idx;
	for (Index j = 0; j < ::beers::util::hgs_num_vars(mps_model_); ++j)
	  var_name_to_idx[::beers::util::hgs_var_name(mps_model_, j)] = j;
	std::map<std::string, Index> constr_name_to_idx;
	for (Index i = 0; i < ::beers::util::hgs_num_constrs(mps_model_); ++i)
	  constr_name_to_idx[::beers::util::hgs_constr_name(mps_model_, i)] = i;

	std::vector<std::pair<Index, Real>> var_idx_coeff;
	var_idx_coeff.reserve(ll_var_names_.size());
	for (Dimension pos = 0; pos < ll_num_vars_; ++pos)
	  {
	    const std::string& name = ll_var_names_[pos];
	    auto it = var_name_to_idx.find(name);
	    if (it == var_name_to_idx.end())
	      {
		std::string e_where("InstanceLoader");
		std::string e_msg = std::string("Lower-level variable name not found in instance: ") + name;
		throw beers::util::DefaultException(e_where, e_msg);
	      }
	    var_idx_coeff.push_back(std::make_pair(it->second, ll_obj_coeffs_[pos]));
	  }
	std::sort(var_idx_coeff.begin(), var_idx_coeff.end(),
		  [](const std::pair<Index, Real>& a, const std::pair<Index, Real>& b)
		  { return a.first < b.first; });
	ll_orig_vars_idxs_.clear();
	ll_orig_vars_idxs_.reserve(ll_num_vars_);
	ll_obj_coeffs_.clear();
	ll_obj_coeffs_.reserve(ll_num_vars_);
	for (const auto& p : var_idx_coeff)
	  {
	    ll_orig_vars_idxs_.push_back(p.first);
	    ll_obj_coeffs_.push_back(p.second);
	  }

	ll_orig_constrs_idxs_.clear();
	ll_orig_constrs_idxs_.reserve(ll_num_constrs_);
	for (Dimension pos = 0; pos < ll_num_constrs_; ++pos)
	  {
	    const std::string& name = ll_constr_names_[pos];
	    auto it = constr_name_to_idx.find(name);
	    if (it == constr_name_to_idx.end())
	      {
		std::string e_where("InstanceLoader");
		std::string e_msg = std::string("Lower-level constraint name not found in instance: ") + name;
		if (name.find_first_of(" \t") != std::string::npos)
		  e_msg += "; names cannot contain spaces: replace the blanks (for example with \"_\") in the MPS and the .aux file";
		throw beers::util::DefaultException(e_where, e_msg);
	      }
	    ll_orig_constrs_idxs_.push_back(it->second);
	  }
	std::sort(ll_orig_constrs_idxs_.begin(), ll_orig_constrs_idxs_.end());
      }

namespace
{
// Removes the coefficients of magnitude `limit` or less from the rows.
void
remove_small_coefficients(::beers::util::HgsAllConstrsLhs& rows, double limit)
      {
	int kept = 0;
	int begin = 0;
	for (std::size_t row = 0; row + 1 < rows.row_start.size(); ++row)
	  {
	    const int end = rows.row_start[row + 1];
	    for (int pos = begin; pos < end; ++pos)
	      if (std::abs(rows.coeffs[pos]) > limit)
		{
		  rows.var_idxs[kept] = rows.var_idxs[pos];
		  rows.coeffs[kept] = rows.coeffs[pos];
		  ++kept;
		}
	    begin = end;
	    rows.row_start[row + 1] = kept;
	  }
	rows.var_idxs.resize(kept);
	rows.coeffs.resize(kept);
      }
} // namespace

void
InstanceLoader::get_mps_data()
      {
	auto t = std::chrono::steady_clock::now();

	// Matrix coefficients of this magnitude or less are not part of the
	// model.  The reader keeps those above 1e-12 (the least its option
	// takes), so that the warning can name them; they leave the rows below,
	// the only copy of the matrix the loader uses.
	Real ignored = Real(0);
	mps_model_.getOptionValue("small_matrix_value", ignored);

	// 1. read mps-file, and 2. resolve aux variable/constraint names to
	// model indices (sorted); an instance given in memory has both already.
	if (!in_memory_)
	  {
	    mps_model_.setOptionValue("small_matrix_value", 1e-12);
	    ::beers::util::hgs_read(mps_model_, mps_filename_);
	    t = stamp_load(t, "MPS read");

	    resolve_aux_names_to_indices();
	    t = stamp_load(t, "name resolution");
	  }

	// 3. get missing basic model sizes
	num_vars_ = ::beers::util::hgs_num_vars(mps_model_);
	ul_num_vars_ = num_vars_ - ll_num_vars_;
	num_constrs_ = ::beers::util::hgs_num_constrs(mps_model_);
	orig_num_constrs_ = num_constrs_;
	ul_num_constrs_ = num_constrs_ - ll_num_constrs_;

	// 4. init some more stuff
	/// some resizing
	constraint_sense_.resize(num_constrs_, ::beers::util::hgs_equal());
	/// get map to convert original variable indicies to ordered variable indices
	orig_var_idx_to_ordered_var_idx_ = get_variable_index_conversion_map();
	/// Fetch every row's sparsity pattern in one bulk call (not one
	/// Highs::getRows call per row -- see hgs_all_constrs_lhs). mps_model_
	/// is never mutated after this point (get_constraint_index_conversion_map
	/// does not remove rows), so a single fetch here is valid for both
	/// that function and constraints() below.
	::beers::util::HgsAllConstrsLhs all_constrs_lhs =
	  ::beers::util::hgs_all_constrs_lhs(mps_model_);
	coefficient_risk(all_constrs_lhs, ignored);
	remove_small_coefficients(all_constrs_lhs, ignored);
	/// generate maps to reorder constraints
	orig_constraint_idx_to_ordered_constraint_idx_ = get_constraint_index_conversion_map(all_constrs_lhs);
	t = stamp_load(t, "index maps + row fetch");

	// 5. extract data from the (unordered) solver model
	objectives();
	constraints(all_constrs_lhs);
	vars();
	stamp_load(t, "extract obj/rows/vars");
      }

std::chrono::steady_clock::time_point
InstanceLoader::stamp_load(std::chrono::steady_clock::time_point from, const char* label)
      {
	if (!load_timing_) return from;
	const auto now = std::chrono::steady_clock::now();
	// Restore the log stream's flags/precision afterwards: left/fixed/precision are
	// sticky, and this writes to the same stream the solver reports use.
	const std::ios_base::fmtflags flags = beers::util::log_out().flags();
	const std::streamsize prec = beers::util::log_out().precision();
	beers::util::log_out() << "  [load] " << std::left << std::setw(24) << label
		  << std::fixed << std::setprecision(3)
		  << std::chrono::duration<double>(now - from).count() << " s\n";
	beers::util::log_out().flags(flags);
	beers::util::log_out().precision(prec);
	return now;
      }

void
InstanceLoader::vars()
      {
	var_vector_.resize(num_vars_);
	for (Index orig_var_idx = 0; orig_var_idx < num_vars_; ++orig_var_idx)
	  {
	    // 0. get some variable data
	    Real lb = ::beers::util::hgs_lb(mps_model_, orig_var_idx);
	    Real ub = ::beers::util::hgs_ub(mps_model_, orig_var_idx);
	    char type = ::beers::util::hgs_vtype(mps_model_, orig_var_idx);
	    std::string name = ::beers::util::hgs_var_name(mps_model_, orig_var_idx);
	    // 1. Integer to Binary conversion
	    if (type == ::beers::util::hgs_integer() && lb == 0 && ub == 1) type = ::beers::util::hgs_binary();
	    if (type == ::beers::util::hgs_integer() && lb == 0 && ub == 0) type = ::beers::util::hgs_binary();
	    if (type == ::beers::util::hgs_integer() && lb == 1 && ub == 1) type = ::beers::util::hgs_binary();

	    // 2. store variables in variable vector
	    Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];
	    var_vector_.add_entry(ordered_var_idx, lb, ub, type, name);

	    // 3. also store variables with bounds separately
	    if (lb > -::beers::util::hgs_infinity())
	      {
		if (ordered_var_idx >= ul_num_vars_)
		  ll_var_with_lb_idxs_.push_back(ordered_var_idx);
	      }
	    if (ub < ::beers::util::hgs_infinity())
	      {
		if (ordered_var_idx >= ul_num_vars_)
		  ll_var_with_ub_idxs_.push_back(ordered_var_idx);
	      }

	    // 4. count variable types
	    if (type == ::beers::util::hgs_integer() && ordered_var_idx < ul_num_vars_) ul_num_integer_vars_  += 1;
	    if (type == ::beers::util::hgs_integer() && ordered_var_idx >= ul_num_vars_) ll_num_integer_vars_  += 1;
	    if (type == ::beers::util::hgs_binary() && ordered_var_idx < ul_num_vars_) ul_num_binary_vars_  += 1;
	    if (type == ::beers::util::hgs_binary() && ordered_var_idx >= ul_num_vars_) ll_num_binary_vars_  += 1;
	  }
      }

InstanceLoader::IndexVector
InstanceLoader::get_variable_index_conversion_map()
      {
	IndexVector orig_var_idxs_to_ordered_var_idxs(num_vars_);

	Index ul_ordered_var_idx = 0; // initial ul_ordered_idx
	Index ll_ordered_var_idx = ul_num_vars_; // initial ll_ordered_idx
	Index last_ll_orig_var_idx = -1;
	for (Index ll_orig_var_idx : ll_orig_vars_idxs_)
	  {
	    // I ensure, that the ll_idx in ll_orig_vars_idxs_ are ordered
	    ensure(ll_orig_var_idx >= last_ll_orig_var_idx + 1);

	    // 1. set upper level index
	    // if ll_orig_idx and last_ll_orig_idx are consecutive, then nothing happens...
	    // otherwise every index in between is an upper level index
	    for (Index ul_orig_var_idx = last_ll_orig_var_idx + 1;
		 ul_orig_var_idx < ll_orig_var_idx;
		 ++ul_orig_var_idx)
	      {
		orig_var_idxs_to_ordered_var_idxs[ul_orig_var_idx] = ul_ordered_var_idx;
		++ul_ordered_var_idx;
	      }
	    // 2. set lower level index
	    orig_var_idxs_to_ordered_var_idxs[ll_orig_var_idx] = ll_ordered_var_idx;
	    ++ll_ordered_var_idx;
	    last_ll_orig_var_idx = ll_orig_var_idx;
	  }

	// get the rest, i.e., the indeces that are all greater then the ll var idxs
	for (Index ul_orig_var_idx = last_ll_orig_var_idx + 1;
	     ul_orig_var_idx < num_vars_; ++ul_orig_var_idx)
	  {
	    orig_var_idxs_to_ordered_var_idxs[ul_orig_var_idx] = ul_ordered_var_idx;
	    ++ul_ordered_var_idx;
	  }

	return orig_var_idxs_to_ordered_var_idxs;

      }

InstanceLoader::IndexVector
InstanceLoader::get_constraint_index_conversion_map(const ::beers::util::HgsAllConstrsLhs& all_constrs_lhs)
      {
	// NOTE: this only READS mps_model_ and never removes rows from it --
	// deleting rows desyncs both this function's later num_nz lookups and
	// every ORIGINAL-index consumer downstream.  Skipping empty rows is
	// sufficient: constraints() independently re-checks num_nz==0.
	// (details: docs/internal/misc.md, "Loader: never remove empty rows")
	const Index original_num_constrs = num_constrs_;
	IndexVector orig_constraint_idxs_to_ordered_constraint_idxs(original_num_constrs);

	// Visits every original constraint index exactly once, in "upper-level
	// gap, then this lower-level index, ... , trailing upper-level gap"
	// order -- classifying each as lower-level (true) or upper-level
	// (false) via ll_orig_constrs_idxs_ membership. Shared by both passes
	// below so their traversal order can never drift apart.
	auto for_each_original_index = [&](auto&& visit)
	  {
	    Index last_ll_orig_constraint_idx = -1;
	    for (Index ll_orig_constraint_idx : ll_orig_constrs_idxs_)
	      {
		// I ensure, that the ll_idx in ll_orig_constrs_idxs_ are ordered
		ensure(ll_orig_constraint_idx >= last_ll_orig_constraint_idx + 1);
		for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
		     ul_orig_constraint_idx < ll_orig_constraint_idx;
		     ++ul_orig_constraint_idx)
		  visit(ul_orig_constraint_idx, false);
		visit(ll_orig_constraint_idx, true);
		last_ll_orig_constraint_idx = ll_orig_constraint_idx;
	      }
	    // the rest, i.e. the indeces that are all greater than the ll idxs
	    for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
		 ul_orig_constraint_idx < original_num_constrs; ++ul_orig_constraint_idx)
	      visit(ul_orig_constraint_idx, false);
	  };

	// Pass 1 (counting only): determine the FINAL ul/ll constraint counts
	// BEFORE assigning any lower-level ordered index -- LL indices must
	// start after ALL valid UL rows, and UL rows can appear both before
	// and after a given LL row in original order, so the final UL count
	// is unknown until the whole range is scanned once.
	// (details: docs/internal/misc.md, "Loader: two-pass ordered-index")
	for_each_original_index([&](Index orig_idx, bool is_ll)
	  {
	    if (all_constrs_lhs.num_nz(orig_idx) == 0)
	      {
		if (is_ll) ll_num_constrs_ -= 1;
		else       ul_num_constrs_ -= 1;
		num_constrs_ -= 1;
	      }
	  });

	// Pass 2 (assignment): ul_num_constrs_ now holds its FINAL value, so
	// the lower-level block can correctly start right after it.
	Index ul_ordered_constraint_idx = 0;
	Index ll_ordered_constraint_idx = ul_num_constrs_;
	for_each_original_index([&](Index orig_idx, bool is_ll)
	  {
	    if (all_constrs_lhs.num_nz(orig_idx) == 0) return; // skip empty (see note above)
	    if (is_ll)
	      orig_constraint_idxs_to_ordered_constraint_idxs[orig_idx] = ll_ordered_constraint_idx++;
	    else
	      orig_constraint_idxs_to_ordered_constraint_idxs[orig_idx] = ul_ordered_constraint_idx++;
	  });

	return orig_constraint_idxs_to_ordered_constraint_idxs;

      }

void
InstanceLoader::objectives()
      {
	refuse_quadratic_objective();
	cu_du();
	cl_dl();
	ensure(cl_.num_nonzeros() == 0); // cl should be empty!
      }

void
InstanceLoader::constraints(const ::beers::util::HgsAllConstrsLhs& all_constrs_lhs)
      {
	// NOTE: iterates orig_num_constrs_ (the ORIGINAL row count), not
	// num_constrs_ (already reduced by get_constraint_index_conversion_map)
	// -- mps_model_ is never physically shrunk, so its rows are still at
	// their original indices; see get_constraint_index_conversion_map().
	// Row data comes from the single bulk fetch in get_mps_data() rather
	// than a per-row Highs::getRows call (see hgs_all_constrs_lhs).
	// RANGED rows (both bounds finite, lb != ub) cannot be represented in
	// the single-sense normalization below: hgs_constr_sense/hgs_rhs map
	// them to '<' with rhs = row_upper, dropping the LOWER side of the
	// original model.  Counted per LEVEL below, once the ordered index is
	// known: an upper-level drop enlarges the leader's feasible set (warn),
	// a LOWER-level drop enlarges the FOLLOWER's, which changes phi(x)
	// itself -- every KKT row, the SD row and every lambda bound then
	// describe a different bilevel problem, so that one is refused.
	Count num_ranged_rows = 0;
	Count num_ranged_ll_rows = 0;
	std::string first_ranged_row_name;
	std::string first_ranged_ll_row_name;
	for (Index orig_constraint_idx = 0;
	     orig_constraint_idx < orig_num_constrs_;
	       ++ orig_constraint_idx)
	  {
	    // get constraint sense
	    const char sense = ::beers::util::hgs_constr_sense(mps_model_, orig_constraint_idx);

	    // get number of non-zeros to know array sizes
	    const Count num_nz = all_constrs_lhs.num_nz(orig_constraint_idx);

	    // if constraint is empty print warning!
	    // think about deleting these constraints
	    if (num_nz == 0)
	      {
		beers::util::log_out() << "Warning: original constraint " << orig_constraint_idx
			  << " is empty."
			  << std::endl;
		continue;
	      }

	    // get ordered constraint idx
	    const Index ordered_constraint_idx = orig_constraint_idx_to_ordered_constraint_idx_[orig_constraint_idx];

	    // Ranged-row bookkeeping, split by level (see the note above).
	    if (::beers::util::hgs_constr_is_ranged(mps_model_, orig_constraint_idx))
	      {
		if (num_ranged_rows == 0)
		  first_ranged_row_name = ::beers::util::hgs_constr_name(mps_model_, orig_constraint_idx);
		++num_ranged_rows;
		if (ordered_constraint_idx >= ul_num_constrs_)
		  {
		    if (num_ranged_ll_rows == 0)
		      first_ranged_ll_row_name = ::beers::util::hgs_constr_name(mps_model_, orig_constraint_idx);
		    ++num_ranged_ll_rows;
		  }
	      }

	    /// read out the constraint: slice directly into the bulk-fetched
	    /// arrays instead of an extra per-row getRows call
	    const int row_begin = all_constrs_lhs.row_start[orig_constraint_idx];
	    IndexVector orig_var_idxs(all_constrs_lhs.var_idxs.begin() + row_begin,
				      all_constrs_lhs.var_idxs.begin() + row_begin + num_nz);
	    RealVector coeffs(all_constrs_lhs.coeffs.begin() + row_begin,
			      all_constrs_lhs.coeffs.begin() + row_begin + num_nz);

	    /// write the constraint to my data structure
	    for (Count pos = 0; pos < num_nz; ++pos)
	      {
		// get orig var idx
		Index orig_var_idx = orig_var_idxs[pos];
		// convert orig var idx to orderd var idx
		const Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];
		// get coefficient
		const Real coeff = coeffs[pos];

		// sort it to correct matrix
		// upper level constraint...
		if (ordered_constraint_idx < ul_num_constrs_)
		  {
		    const int sign = (sense == ::beers::util::hgs_less_equal()) ? -1 : 1;
		    const Real signed_coeff = sign * coeff;
		    //  ...and upper level var: A
		    if (ordered_var_idx < ul_num_vars_)
		      {
			A_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		    // ...and lower level var: B
		    else
		      {
			B_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		  }
		// lower level constraint...
		else
		  {
		    const int sign = (sense == ::beers::util::hgs_greater_equal()) ? -1 : 1;
		    const Real signed_coeff = sign * coeff;
		    // ...and upper level var: C
		    if (ordered_var_idx < ul_num_vars_)
		      {
			C_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		    // ...and lower level var: D
		    else
		      {
			D_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		  }
	      } // run through specific constraint

	    // store RHS vectors
	    const Real rhs = ::beers::util::hgs_rhs(mps_model_, orig_constraint_idx);
	    // upper level constraint: a
	    if ((rhs != 0) && (ordered_constraint_idx < ul_num_constrs_))
	      {
		const int sign = (sense == ::beers::util::hgs_less_equal()) ? -1 : 1;
		a_.add_entry(ordered_constraint_idx, sign * rhs);
	      }
	    // lower level constraint: b
	    else if ((rhs != 0) && (ordered_constraint_idx >= ul_num_constrs_))
	      {
		const int sign = (sense == ::beers::util::hgs_greater_equal()) ? -1 : 1;
		b_.add_entry(ordered_constraint_idx, sign * rhs);
	      }

	    // store constraint senses
	    // upper level
	    if (ordered_constraint_idx < ul_num_constrs_)
	      {
		constraint_sense_[ordered_constraint_idx] = (sense != ::beers::util::hgs_equal()) ? ::beers::util::hgs_greater_equal() : ::beers::util::hgs_equal();
	      }
	    // lower level
	    else
	      {
		ensure(ordered_constraint_idx >= ul_num_constrs_);
		constraint_sense_[ordered_constraint_idx] = (sense != ::beers::util::hgs_equal()) ? ::beers::util::hgs_less_equal() : ::beers::util::hgs_equal();
	      }

	  } // run through all constraints

	// A ranged LOWER-LEVEL row is not a relaxation we may solve and report:
	// dropping its lower side enlarges the FOLLOWER's feasible set, so the
	// optimal-value function phi(x) changes and the KKT reformulation, the
	// strong-duality row and every lambda bound characterize a DIFFERENT
	// bilevel problem.  The reported optimum can then be wrong in either
	// direction, with nothing downstream able to detect it.  Refuse the
	// instance instead of solving the wrong one.
	if (num_ranged_ll_rows > 0)
	  throw ::beers::util::DefaultException(
	    "INSTANCE_LOADER::constraints",
	    std::to_string(num_ranged_ll_rows)
	    + " RANGED lower-level row(s) (e.g. row '" + first_ranged_ll_row_name
	    + "'). The loader normalizes every row to a single sense and keeps"
	      " only the upper side, which would change the follower's feasible"
	      " set and therefore the bilevel problem itself. Split these rows"
	      " into two one-sided rows in the input model.");

	if (num_ranged_rows > 0)
	  {
	    std::cerr << "WARNING: " << num_ranged_rows
		      << " RANGED upper-level row(s) in the original model "
		      << "(e.g. row '" << first_ranged_row_name
		      << "'): the loader normalizes every row to a single "
		      << "sense and keeps only the UPPER side (<= row_upper); "
		      << "the lower sides of these rows are DROPPED.  The "
		      << "leader's feasible set is ENLARGED, so the reported "
		      << "solution may be infeasible for the original model."
		      << std::endl;
	  }

      }

void
InstanceLoader::remaining_boxes(const ::beers::util::HgsAllConstrsLhs& all_constrs_lhs, Real ignored,
				RealVector& lower, RealVector& upper) const
      {
	const HighsLp& lp = mps_model_.getLp();
	const Real infinity = ::beers::util::hgs_infinity();
	const std::vector<int>& cols = all_constrs_lhs.var_idxs;
	const std::vector<double>& coeffs = all_constrs_lhs.coeffs;
	lower = lp.col_lower_;
	upper = lp.col_upper_;
	// Another pass only where one has found a first finite bound or at least
	// halved a range.
	bool again = true;
	for (int pass = 0; pass < 3 && again; ++pass)
	  {
	    again = false;
	    for (Index row = 0; row < orig_num_constrs_; ++row)
	      // The row as sign * (a x) <= side, for each of its finite sides.
	      for (const Real sign : {Real(1), Real(-1)})
		{
		  const Real side = sign > 0 ? lp.row_upper_[row] : -lp.row_lower_[row];
		  if (!(side < infinity)) continue;
		  const int begin = all_constrs_lhs.row_start[row];
		  const int end = all_constrs_lhs.row_start[row + 1];
		  // The least value of a term; the bound the row gives its column
		  // is the opposite one, so the terms stay valid below.
		  const auto least = [&](int pos)
		    {
		      const Real coef = sign * coeffs[pos];
		      return coef * (coef > 0 ? lower[cols[pos]] : upper[cols[pos]]);
		    };
		  Real activity = Real(0);
		  int num_infinite = 0;
		  for (int pos = begin; pos < end && num_infinite < 2; ++pos)
		    {
		      if (std::abs(coeffs[pos]) <= ignored) continue;
		      const Real term = least(pos);
		      if (term > -infinity) activity += term;
		      else ++num_infinite;
		    }
		  if (num_infinite > 1) continue;
		  for (int pos = begin; pos < end; ++pos)
		    {
		      if (std::abs(coeffs[pos]) <= ignored) continue;
		      const Real term = least(pos);
		      if (num_infinite == 1 && term > -infinity) continue;
		      const Real rest = term > -infinity ? activity - term : activity;
		      const Real coef = sign * coeffs[pos];
		      const Index col = cols[pos];
		      Real bound = (side - rest) / coef;
		      // A bound beyond the opposite one meets it where the two
		      // agree up to rounding.  Otherwise it belongs to an
		      // infeasible model and says nothing about the range.
		      const Real opposite = coef > 0 ? lower[col] : upper[col];
		      const Real beyond = coef > 0 ? opposite - bound : bound - opposite;
		      if (beyond > Real(0))
			{
			  if (beyond > Real(1e-9) * std::max(Real(1), std::abs(opposite)))
			    continue;
			  bound = opposite;
			}
		      if (coef > 0 ? bound < upper[col] : bound > lower[col])
			{
			  Real& improved = coef > 0 ? upper[col] : lower[col];
			  const Real range = upper[col] - lower[col];
			  const bool first = std::isinf(improved);
			  improved = bound;
			  again = again || first ||
			    (range < infinity && upper[col] - lower[col] <= Real(0.5) * range);
			}
		    }
		}
	  }
      }

void
InstanceLoader::coefficient_risk(const ::beers::util::HgsAllConstrsLhs& all_constrs_lhs, Real ignored)
      {
	const HighsLp& lp = mps_model_.getLp();
	const Real infinity = ::beers::util::hgs_infinity();
	const std::vector<int>& cols = all_constrs_lhs.var_idxs;
	const std::vector<double>& coeffs = all_constrs_lhs.coeffs;
	RealVector lower;
	RealVector upper;
	remaining_boxes(all_constrs_lhs, ignored, lower, upper);
	const auto fixed = [&](Index col)
	  { return lp.col_lower_[col] == lp.col_upper_[col]; };
	const auto integer = [&](Index col)
	  {
	    return std::size_t(col) < lp.integrality_.size() &&
	      lp.integrality_[col] != HighsVarType::kContinuous;
	  };
	const auto range = [&](Index col)
	  { return std::max(Real(0), upper[col] - lower[col]); };
	// The movement of a column that counts: one unit, or the share 1e-4 of
	// its range (the default relative gap) where that is more.  One unit
	// where the range stays infinite.
	const auto noticeable = [&](Index col)
	  {
	    return range(col) < infinity ? std::max(Real(1), Real(1e-4) * range(col)) : Real(1);
	  };

	using Risk = InstanceData::CoefficientRisk;
	std::array<Risk::Entry, Risk::kNumTolerances>& entries = result_.coefficient_risk.entries;
	struct Place
	{
	  Index row = -1;
	  Index large = -1;
	  Index small = -1;
	  Index ignored_row = -1;
	  Index ignored_col = -1;
	};
	std::array<Place, Risk::kNumTolerances> places;

	for (Index row = 0; row < orig_num_constrs_; ++row)
	  {
	    const int begin = all_constrs_lhs.row_start[row];
	    const int end = all_constrs_lhs.row_start[row + 1];
	    Index large = -1;
	    Real large_coef = Real(0);
	    Real least_coef = infinity;
	    // The largest term that can take up a small error.
	    Real yielding = Real(0);
	    bool has_ignored = false;
	    for (int pos = begin; pos < end; ++pos)
	      {
		const Index col = cols[pos];
		const Real coef = std::abs(coeffs[pos]);
		if (coef <= ignored)
		  {
		    has_ignored = has_ignored || coef > Real(0);
		    continue;
		  }
		if (fixed(col)) continue;
		least_coef = std::min(least_coef, coef);
		if (!integer(col) || coef != std::floor(coef))
		  yielding = std::max(yielding, coef * range(col));
		if (coef > large_coef)
		  {
		    large = col;
		    large_coef = coef;
		  }
	      }
	    for (int idx = 0; idx < Risk::kNumTolerances; ++idx)
	      {
		Risk::Entry& entry = entries[idx];
		Place& place = places[idx];
		if (!has_ignored &&
		    std::max(Real(1), large_coef) / least_coef <= entry.amplification)
		  continue;
		const Real tolerance = Risk::tolerance_of(idx);
		// The most a unit of error in the row's activity moves a column.
		Real per_unit = Real(0);
		Real lost = Real(0);
		int lost_pos = -1;
		for (int pos = begin; pos < end; ++pos)
		  {
		    const Index col = cols[pos];
		    const Real coef = std::abs(coeffs[pos]);
		    if (coef <= ignored)
		      {
			const Real activity = coef > Real(0)
			  ? coef * std::max(std::abs(lower[col]), std::abs(upper[col])) : Real(0);
			// Worth less than the tolerance, it still ties its column
			// to a row in which nothing else takes up an error.
			if (activity > lost &&
			    (activity > tolerance ||
			     (yielding <= tolerance && !fixed(col) && range(col) > Real(0))))
			  {
			    lost = activity;
			    lost_pos = pos;
			  }
			continue;
		      }
		    if (fixed(col)) continue;
		    if (yielding > tolerance && coef * range(col) <= tolerance) continue;
		    per_unit = std::max(per_unit, Real(1) / (coef * noticeable(col)));
		    const Real movement = std::max(Real(1), large_coef) / coef;
		    if (movement / noticeable(col) <= entry.amplification) continue;
		    entry.amplification = movement / noticeable(col);
		    entry.movement = movement;
		    entry.large_coef = large_coef;
		    entry.small_coef = coef;
		    place.row = row;
		    place.large = large;
		    place.small = col;
		  }
		if (lost_pos < 0) continue;
		// A row that holds nothing else is lost altogether.
		Real effect = per_unit > Real(0) ? lost * per_unit : infinity;
		// A column that is no longer tied to the row moves over its range.
		const bool untied = lost <= tolerance;
		if (untied)
		  effect = range(cols[lost_pos]) / noticeable(cols[lost_pos]);
		if (place.ignored_col >= 0 &&
		    (effect < entry.ignored_effect ||
		     (effect == entry.ignored_effect && lost <= entry.ignored_activity)))
		  continue;
		entry.ignored_activity = lost;
		entry.ignored_effect = effect;
		entry.ignored_untied = untied;
		entry.ignored_coef = std::abs(coeffs[lost_pos]);
		place.ignored_row = row;
		place.ignored_col = cols[lost_pos];
	      }
	  }

	// The smallest coefficient of the follower objective.
	Index cost_col = -1;
	Real cost = infinity;
	for (Dimension pos = 0; pos < ll_num_vars_; ++pos)
	  {
	    const Real coef = std::abs(ll_obj_coeffs_[pos]);
	    if (coef == Real(0) || coef >= cost || fixed(ll_orig_vars_idxs_[pos])) continue;
	    cost = coef;
	    cost_col = ll_orig_vars_idxs_[pos];
	  }

	// A model given in memory can come without names.
	const auto name = [](const std::vector<std::string>& names, Index idx)
	  {
	    return std::size_t(idx) < names.size() && !names[idx].empty()
	      ? names[idx] : "[index " + std::to_string(idx) + "]";
	  };
	for (int idx = 0; idx < Risk::kNumTolerances; ++idx)
	  {
	    Risk::Entry& entry = entries[idx];
	    Place& place = places[idx];
	    if (cost_col >= 0 && Real(1) / cost > entry.amplification)
	      {
		entry.amplification = entry.movement = Real(1) / cost;
		entry.small_coef = cost;
		entry.follower_cost = true;
		place.small = cost_col;
	      }
	    if (place.small >= 0)
	      {
		entry.small_col = name(lp.col_names_, place.small);
		entry.small_integer = integer(place.small);
		entry.small_width = lp.col_upper_[place.small] - lp.col_lower_[place.small];
		if (!entry.follower_cost)
		  {
		    entry.row = name(lp.row_names_, place.row);
		    entry.large_col = name(lp.col_names_, place.large);
		  }
	      }
	    if (place.ignored_col >= 0)
	      {
		entry.ignored_row = name(lp.row_names_, place.ignored_row);
		entry.ignored_col = name(lp.col_names_, place.ignored_col);
		entry.ignored_integer = integer(place.ignored_col);
	      }
	  }
      }

void
InstanceLoader::refuse_quadratic_objective()
      {
	if (::beers::util::hgs_num_qnzs(mps_model_) > 0)
	  throw beers::util::DefaultException("InstanceLoader",
					      kQuadraticObjectiveRefusal);
      }

void
InstanceLoader::cu_du()
      {
	IntValue ul_obj_sense = ::beers::util::hgs_model_sense(mps_model_);
	RealVector coeffs = ::beers::util::hgs_obj_coeffs(mps_model_, num_vars_);
	// The objective CONSTANT gets the same sense treatment as the
	// coefficients below: an instance whose .mps puts an RHS entry on the
	// objective row has its optimum shifted by exactly this amount.
	ul_obj_const_ = ul_obj_sense
	  * ::beers::util::hgs_obj_offset(mps_model_);
	for (Index orig_var_idx = 0; orig_var_idx < num_vars_; ++orig_var_idx)
	  {
	    Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];

	    Real coeff = ul_obj_sense * coeffs[orig_var_idx];
	    if (coeff != Real(0))
	      {
		// belongs to du
		if (ordered_var_idx >= ul_num_vars_)
		  {
		    du_.add_entry(ordered_var_idx, coeff);
		  }
		// belongs to cu
		else
		  {
		    ensure(ordered_var_idx < ul_num_vars_);
		    cu_.add_entry(ordered_var_idx, coeff);
		  }
	      }
	  }
      }

void
InstanceLoader::cl_dl()
      {

	for (Dimension pos = 0; pos < ll_num_vars_; ++pos)
	  {
	    Index orig_var_idx = ll_orig_vars_idxs_[pos];
	    Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];
	    Real coeff = -1 * ll_obj_sense_ * ll_obj_coeffs_[pos];
	    result_.ll_obj_sense = ll_obj_sense_ < 0 ? -1 : 1;
	    if (coeff != Real(0))
	      {
		dl_.add_entry(ordered_var_idx, coeff);
	      }
	  }
      }

  } // namespace util
} // namespace beers
