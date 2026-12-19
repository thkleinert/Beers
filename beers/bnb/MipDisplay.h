/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/MipDisplay.h
 * @brief State of the Beers log table and progress display of the forked
 * MIP solver data: block titles, the tree snapshot's refresh and chart
 * state, the incumbent's source letter and follower objective, the
 * complementarity-presolve census and the open-node count of the
 * asynchronous tree.
 */
#ifndef BEERS_BNB_MIP_DISPLAY_H_
#define BEERS_BNB_MIP_DISPLAY_H_

#include <cstdint>
#include <string>

#include "lp_data/HConst.h"
#include "util/HighsInt.h"

namespace beers {
namespace bnb {

// Held once per HighsMipSolverData (its display_).  Only the log and the
// progress display read these members.
struct MipDisplay {
  // incumbent_source_ before any incumbent: kSolutionSourceNone (checked
  // where HighsMipSolverData.h defines the solution sources).
  static constexpr int kNoIncumbentSource = -1;
  // Whether the Root block's title has been printed: evaluateRootNode prints
  // it once per root pass, ahead of the pass's first row, and sets the flag;
  // performRestart clears it, so the root pass after a restart opens the
  // block again.
  bool bnb_block_open_ = false;
  // Last refresh of the terminal footer's tree snapshot (printDisplayLine).
  double last_footer_time_ = -1e9;
  // Incumbent (internal space) of the last row of the tree chart's table.
  double last_plot_ub_ = kHighsInf;
  // Follower objective at the current incumbent (bilevel, for the log).
  double follower_obj_ = 0.0;
  bool has_follower_obj_ = false;
  // Source of the incumbent in hand, kept because a bilevel root suppresses
  // every display line the lanes would have printed: the node-0 row is the
  // first row that prints, and without this it would carry a blank Src even
  // though a named lane owns the value it reports.  Last write wins, which
  // is the winning lane -- HighsMipSolverData::addIncumbent writes it only
  // on ACCEPTANCE, so the final write is the one that produced the incumbent
  // being displayed.  DELIBERATELY survives a restart: performRestart
  // clears only the reduced-space `incumbent` vector, and the
  // solution is re-installed from the postsolve stack by assignment rather
  // than through addIncumbent.  The lane that produced the value still on
  // display is the one named here; clearing it would blank the letter on
  // every root point that survives a restart.
  int incumbent_source_ = kNoIncumbentSource;
  // Complementarity-presolve census, kept for the KKT model block's row.  It
  // is computed inside presolve but printed after it, so the block reads
  // Presolve -> Compl. presolve rather than the order the code runs in.
  int compl_col_total_ = 0, compl_col_kept_ = 0;
  int compl_row_total_ = 0, compl_row_kept_ = 0;
  // Tree-table letter of the last kSolutionSourceBilevelUser incumbent (a
  // user bilevel heuristic's own HeuristicSchedule::source_letter).
  char user_source_letter_ = 'E';
  // Open-node count shown by printDisplayLine while the asynchronous search
  // owns the nodes (they live in per-worker queues, not in `nodequeue`);
  // -1 = show nodequeue.numActiveNodes() as usual.
  int64_t display_open_nodes_override_ = -1;
  // LP columns whose bounds the LP relaxation leaves looser than the
  // global domain's at the first model load (HighsLpRelaxation::
  // keepModelFreeSides), for the restart log line.
  HighsInt lpFreeSideColsFirstRound_ = 0;
};

// The table header of printDisplayLine as printed (displayHeader): the
// lead before it ("\n", or nothing for the first header of a bilevel run,
// which sits right under the Branch-and-bound title), the group line and the
// column-name line.
struct DisplayHeader {
  const char* lead;
  std::string group;
  std::string columns;
};

// The styled fields of one table row of printDisplayLine
// (displayRowStyle).  On an interactive terminal, bilevel runs only
// (log_bold is a no-op when piped, so logs are byte-identical): a row that
// brings a new incumbent shows its source letter and BestSol in bold, and
// the diagnostic columns are dimmed.  Fields are padded BEFORE they are
// wrapped, so the columns stay aligned.
struct DisplayRowStyle {
  bool styled;
  // A row brings an incumbent when it has a source letter; the closing row
  // is printed with a source whose letter is blank.
  bool new_incumbent;
  std::string src_letter;
  // The Src field.
  std::string src() const;
  // The BestSol field: `v` padded to 15 columns.
  std::string bestSol(const char* v) const;
  // The diagnostic columns (Cuts .. LpIters) as one field, dimmed on a
  // terminal: the progress columns are what the eye should land on, and
  // nothing is dropped.
  std::string diag(const std::string& d) const;
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_MIP_DISPLAY_H_
