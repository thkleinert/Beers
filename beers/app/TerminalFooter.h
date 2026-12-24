// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The beers executable's live terminal footer: a status line pinned
///         to the terminal's last row, redrawn every 100 ms, with the tree
///         view's table above it while the tree runs.
///
///         It draws the library's progress state (util::live_frame) through
///         the library's util::LiveDisplay hook.  While it is live it owns
///         the process-wide pieces a library must not take: the redraw
///         thread, an exit handler and handlers for SIGINT, SIGTERM, SIGHUP
///         and SIGQUIT that give the terminal back before the signal's
///         default action ends the process.
// -----------------------------------------------------------------------------

#ifndef BEERS_APP_TERMINAL_FOOTER_H
#define BEERS_APP_TERMINAL_FOOTER_H 1

namespace beers::app
{
  /// Installs the footer as the library's live display.  Call once, first
  /// thing in main, before the first block title.
  void install_terminal_footer();
}  // namespace beers::app

#endif  // BEERS_APP_TERMINAL_FOOTER_H
