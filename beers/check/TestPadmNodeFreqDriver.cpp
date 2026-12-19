// -----------------------------------------------------------------------------
/// @file
/// @brief  beers-test-padm-node-freq <K> <beers arguments>...
///
///         The run of the executable `beers` (beers/app/run_main.cpp) on the
///         given arguments, with node PADM at every K-th evaluated open node
///         instead of every 50th: RunSettings::padm_node_freq, which the
///         solve receives as Options::padm_node_freq.  Its output and exit
///         status are the executable's; a K below 1 is the solve's usage
///         error.  The checkers check_node_padm_budget.py,
///         check_feature_controls.py and check_node_hook_parallel.py run it
///         where node PADM must fire from the first evaluated open node.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cerrno>
#include <climits>
#include <cstdlib>
#include <iostream>
#include <vector>

#include "run_steps.h"

int
main(int argc, char** argv)
{
  char* end = nullptr;
  errno = 0;
  const long k = argc >= 2 ? std::strtol(argv[1], &end, 10) : 0;
  if (argc < 2 || end == argv[1] || *end != '\0' || errno != 0 ||
      k < INT_MIN || k > INT_MAX)
    {
      std::cerr << "usage: " << argv[0] << " <K> <beers arguments>...\n";
      return beers::app::kExitError;
    }
  // argv without K, null-terminated: the executable's command line.
  std::vector<char*> args(argv, argv + argc);
  args.erase(args.begin() + 1);
  args.push_back(nullptr);
  return beers::app::run_main(
    (int)args.size() - 1, args.data(),
    [k](beers::app::RunSettings& run) { run.padm_node_freq = (int)k; });
}
