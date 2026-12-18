// -----------------------------------------------------------------------------
/// @file
/// @brief  The table of the BEERS_* environment variables
///         (beers/core/env_settings.h) and the validation of the
///         environment at the entry points (environment_error).
// -----------------------------------------------------------------------------

#include <beers/core/env_settings.h>
#include <beers/util/env_flag.hpp>
#include <beers/core/retired_environment.h>
#include <beers/util/env_snapshot.h>

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>

#if defined(_WIN32)
#include <stdlib.h>       // _environ
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>       // environ
#endif

#include "beers/lp_iface/LpRequestDump.h"

namespace beers {
namespace {
  // The entry calls alive whose check of the environment found nothing
  // (EnvironmentCheck), and the snapshot they share: taken by the one that
  // opened while no other was alive, released when the last one closes.
  // The count and the owner change under the mutex; a reader loads the
  // pointer, which is null exactly while no such entry call is alive.
  std::mutex g_entries_mutex;
  int g_validated_entries = 0;
  std::unique_ptr<const util::EnvSnapshot> g_snapshot_owner;
  std::atomic<const util::EnvSnapshot*> g_snapshot{nullptr};
}  // namespace

namespace util {
  bool beers_env_validated()
  {
    return g_snapshot.load(std::memory_order_acquire) != nullptr;
  }

  const EnvSnapshot* env_snapshot_of_solve()
  {
    return g_snapshot.load(std::memory_order_acquire);
  }

  EnvSnapshot env_snapshot()
  {
    const EnvSnapshot* s = env_snapshot_of_solve();
    return s ? *s : core::read_env_snapshot();
  }
}  // namespace util

namespace core {
  namespace {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    constexpr double kIntMax = 2147483647.0;
    using K = EnvKind;
    constexpr EnvRead kPerSolve = EnvRead::kPerSolve;

    // name, kind, default, min, max, min_open[, kPerSolve].  Name order.
    const std::vector<EnvSetting> kSettings = {
      {"BEERS_ALLOW_MIP_LP", K::kSwitch, "off", 0, 0, false},
      {"BEERS_BNB_PLOT", K::kSwitch, "off", 0, 0, false},
      {"BEERS_BNB_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_BRANCH_LEVERAGE_FRAC", K::kNumber, "0.3", 0, 1, false,
       kPerSolve},
      {"BEERS_BRANCH_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_C1D_ABSORB_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_CANDSTAT", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COMPL_ANALYTICS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COMPL_CUT_CHECK_SOL", K::kText, "unset", 0, 0, false},
      {"BEERS_COMPL_FBBT_LOG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COMPL_FBBT_ROUNDS", K::kInteger, "2", 0, kIntMax, false,
       kPerSolve},
      {"BEERS_COMPL_GLOBAL_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COMPL_PROP_VERBOSE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COMPL_REDCOST_LOG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COMPL_ROWDIRTY_CHECK", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COUPLING_DIAG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_COUPLING_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_CUT_DIAG", K::kInteger, "0", 0, 2, false},
      {"BEERS_DBGSOL_LPSCAN", K::kSwitch, "off", 0, 0, false},
      {"BEERS_DEBUGSOL_FILE", K::kText, "unset", 0, 0, false},
      {"BEERS_DEBUG_PRESCAN", K::kSwitch, "off", 0, 0, false},
      {"BEERS_DEPTHSTAT", K::kSwitch, "off", 0, 0, false},
      {"BEERS_DETERMINISTIC", K::kSwitch, "on", 0, 0, false,
       kPerSolve},
      {"BEERS_DVS_TIME", K::kNumber, "1", 0, kInf, false,
       kPerSolve},
      {"BEERS_FACE_CANON_ITERS", K::kInteger, "20000", 0, kIntMax, false,
       kPerSolve},
      {"BEERS_FACE_CANON_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_FC_DEBUG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_FLOORSTAT", K::kSwitch, "off", 0, 0, false},
      {"BEERS_GREEDY_DEBUG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_HEUR_ATTR", K::kSwitch, "off", 0, 0, false},
      {"BEERS_HEUR_INJECT_DEBUG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LAMBDA_CLEANUP_DIAG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LAMBDA_CLEANUP_NONCAND_W", K::kNumber, "1.1", 0, kInf, false,
       kPerSolve},
      {"BEERS_LAMBDA_CLEANUP_PV_CHECK", K::kInteger, "0", 0, 2, false},
      {"BEERS_LAMBDA_CLEANUP_PV_INCR", K::kSwitch, "on", 0, 0, false},
      {"BEERS_LAMBDA_CLEANUP_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LAMBDA_CLEANUP_TRACE", K::kText, "unset", 0, 0, false},
      {"BEERS_LAMBDA_PROBE_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LAMBDA_PROBE_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LOAD_TIMING", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LP_DRIFT_LOG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LP_DUMP", K::kDumpSelection, "unset", 0, 0, false},
      {"BEERS_LP_ITLOG", K::kText, "unset", 0, 0, false},
      {"BEERS_LP_ITLOG_VARS", K::kIntegerList, "unset", 0, kIntMax, false},
      {"BEERS_LP_NODE_LP_REPORT", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LP_PERTURB_LOG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_LP_PROBE_LOG", K::kText, "unset", 0, 0, false},
      {"BEERS_LP_SLOW_LOG", K::kSlowLog, "unset", 0, 0, false},
      {"BEERS_LP_SOLVE_LOG", K::kText, "unset", 0, 0, false},
      {"BEERS_LP_TIMERS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_NODE_HEUR_DRY_MAX", K::kInteger, "8", 0, kIntMax, false,
       kPerSolve},
      {"BEERS_NODE_PROFILE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_NODE_STACK_CHECK", K::kSwitch, "off", 0, 0, false},
      {"BEERS_NODE_STACK_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PADM_DEBUG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PADM_NODE_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PADM_PROBE", K::kNumber, "0.4", 0, kInf, false,
       kPerSolve},
      {"BEERS_PADM_SOLVER_LOG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PADM_SUBSOLVE_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PRC_STATS", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PRESOLVE_TIMING", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PROBE_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PROBING_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PROP_FUSED_CAPACITY_SHADOW", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PROP_ROW_ANCHOR_SHADOW", K::kSwitch, "off", 0, 0, false},
      {"BEERS_PROP_ROW_SKIP_SHADOW", K::kSwitch, "off", 0, 0, false},
      {"BEERS_ROOT", K::kCMakeHint, "unset", 0, 0, false},
      {"BEERS_ROOT_PRIMAL_LOG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_ROUND2_DIFF", K::kSwitch, "off", 0, 0, false},
      {"BEERS_ROUND_DEBUG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_SDTEST_CAPBOUND", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_SDTEST_CAPSCALE", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_SDTEST_DEBUG", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_SDTEST_MCAP", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_SDTEST_ZPAYOFF", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_SD_CAPBOUND_DEBUG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_SD_CAPBOUND_MUT", K::kNumber, "1", 0, kInf, true,
       kPerSolve},
      {"BEERS_SD_GATE_MIX", K::kSwitch, "on", 0, 0, false,
       kPerSolve},
      {"BEERS_SD_ROOT_AGG_DEBUG", K::kInteger, "0", 0, 2, false},
      {"BEERS_SEP_TRACE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_STRATCUT_DIAG", K::kSwitch, "off", 0, 0, false},
      {"BEERS_TEST_LP_COST_CAPTURE", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_DUMP_FAIL", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_FULL_VERIFY", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_FUZZ", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_FUZZ_LANE", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_FUZZ_SEEDS", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_FUZZ_TRIALS", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_MIXED_FORCE", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_PARTS", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_PATH_DIAG", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_PFI_FT", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_PRIMAL_ONLY", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_PRIMAL_TRIALS", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_ROW_CONFIGS", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_ROW_LOG", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_ROW_NO_GHOST_DRAW", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_LP_VERIFY_CROSSCHECK", K::kTestProgram, "unset", 0, 0, false},
      {"BEERS_TEST_PADM_LANES_SEQUENTIAL", K::kSwitch, "off", 0, 0, false,
       kPerSolve},
      {"BEERS_TEST_PADM_NODE_FREQ", K::kInteger, "50", 1, kIntMax, false},
      {"BEERS_TICKS_PER_SEC", K::kNumber, "2.1e8", 0, kInf, true,
       kPerSolve},
      {"BEERS_VERBOSE", K::kSwitch, "off", 0, 0, false},
      {"BEERS_WRITE_MODEL", K::kText, "unset", 0, 0, false},
      {"BEERS_WRITE_SOL", K::kText, "unset", 0, 0, false},
    };

    std::string bound(double x)
    {
      std::ostringstream s;
      s << x;
      return s.str();
    }

    // "from 0 to 2", ">= 0", "> 0"
    std::string range(const EnvSetting& s)
    {
      const bool integer = s.kind != K::kNumber;
      const double top = integer ? kIntMax : kInf;
      if (s.max < top)
        return "from " + bound(s.min) + " to " + bound(s.max);
      return std::string(s.min_open ? "> " : ">= ") + bound(s.min);
    }

    bool in_range(const EnvSetting& s, double x)
    {
      if (!std::isfinite(x)) return false;
      if (s.min_open ? !(x > s.min) : !(x >= s.min)) return false;
      return x <= s.max;
    }
  }  // namespace

  const std::vector<EnvSetting>& env_settings() { return kSettings; }

  const EnvSetting* find_env_setting(const std::string& name)
  {
    for (const EnvSetting& s : kSettings)
      if (name == s.name) return &s;
    return nullptr;
  }

  const char* env_kind_name(EnvKind kind)
  {
    switch (kind)
      {
      case K::kSwitch: return "switch";
      case K::kInteger: return "integer";
      case K::kNumber: return "number";
      case K::kText: return "text";
      case K::kIntegerList: return "integer list";
      case K::kSlowLog: return "seconds[,bt]";
      case K::kDumpSelection: return "dump selection";
      case K::kTestProgram: return "test program";
      case K::kCMakeHint: return "CMake hint";
      }
    return "";
  }

  std::string env_setting_accepts(const EnvSetting& s)
  {
    switch (s.kind)
      {
      case K::kSwitch:
        return "a switch: on, true, yes or off, false, no (any case), or an "
               "integer (0 is off)";
      case K::kInteger: return "an integer " + range(s);
      case K::kNumber: return "a finite number " + range(s);
      case K::kText: return "a file name (not empty)";
      case K::kIntegerList:
        return "a comma-separated list of integers " + range(s);
      case K::kSlowLog:
        return "a number of seconds >= 0, optionally followed by ,bt";
      case K::kDumpSelection:
        return "a dump selection DIR,CLASS:OCCURRENCES[,...] "
               "(lp_request_dump.md)";
      case K::kTestProgram: return "any value (read by a test program)";
      case K::kCMakeHint:
        return "any value (a package hint of find_package(beers); not read)";
      }
    return "";
  }

  std::string env_setting_problem(const EnvSetting& s, const char* value)
  {
    const std::string not_ = "is not " + env_setting_accepts(s);
    switch (s.kind)
      {
      case K::kSwitch:
        {
          bool on = false;
          return util::beers_env_parse_switch(value, on) ? "" : not_;
        }
      case K::kInteger:
        {
          long n = 0;
          return util::beers_env_parse_integer(value, n) &&
                         in_range(s, double(n))
                     ? ""
                     : not_;
        }
      case K::kNumber:
        {
          double x = 0;
          return util::beers_env_parse_number(value, x) && in_range(s, x)
                     ? ""
                     : not_;
        }
      case K::kText: return *value ? "" : not_;
      case K::kIntegerList:
        {
          const std::string v(value);
          std::size_t start = 0;
          for (;;)
            {
              const std::size_t comma = v.find(',', start);
              const std::string item = v.substr(start, comma - start);
              long n = 0;
              if (!util::beers_env_parse_integer(item.c_str(), n) ||
                  !in_range(s, double(n)))
                return not_;
              if (comma == std::string::npos) return "";
              start = comma + 1;
            }
        }
      case K::kSlowLog:
        {
          std::string v(value);
          const std::string bt = ",bt";
          if (v.size() >= bt.size() &&
              v.compare(v.size() - bt.size(), bt.size(), bt) == 0)
            v.resize(v.size() - bt.size());
          double x = 0;
          return util::beers_env_parse_number(v.c_str(), x) &&
                         std::isfinite(x) && x >= 0
                     ? ""
                     : not_;
        }
      case K::kDumpSelection:
        {
          const std::string why = lpRequestDumpSelectionError(value);
          return why.empty() ? "" : "is not a dump selection: " + why;
        }
      case K::kTestProgram:
      case K::kCMakeHint: return "";
      }
    return "";
  }

  const char* env_setting_read(const EnvSetting& s)
  {
    if (s.kind == K::kTestProgram || s.kind == K::kCMakeHint) return "-";
    return s.read == EnvRead::kPerSolve ? "per solve" : "at use";
  }

  namespace {
    // The table entry of a kPerSolve setting of kind `kind`.
    const EnvSetting& per_solve_setting(const char* name, EnvKind kind)
    {
      const EnvSetting* s = find_env_setting(name);
      assert(s && s->kind == kind && s->read == EnvRead::kPerSolve);
      (void)kind;
      return *s;
    }

    double snapshot_number(const char* name)
    {
      double d = 0;
      util::beers_env_parse_number(
        per_solve_setting(name, K::kNumber).default_value, d);
      return util::beers_env_number(name, d);
    }

    int snapshot_integer(const char* name)
    {
      long d = 0;
      util::beers_env_parse_integer(
        per_solve_setting(name, K::kInteger).default_value, d);
      return util::beers_env_integer(name, (int)d);
    }

    bool snapshot_switch(const char* name)
    {
      bool d = false;
      util::beers_env_parse_switch(
        per_solve_setting(name, K::kSwitch).default_value, d);
      return util::beers_env_on(name, d);
    }
  }  // namespace

  util::EnvSnapshot read_env_snapshot()
  {
    util::EnvSnapshot s;
    s.branch_leverage_frac = snapshot_number("BEERS_BRANCH_LEVERAGE_FRAC");
    s.compl_fbbt_rounds = snapshot_integer("BEERS_COMPL_FBBT_ROUNDS");
    s.deterministic = snapshot_switch("BEERS_DETERMINISTIC");
    s.dvs_time = snapshot_number("BEERS_DVS_TIME");
    s.face_canon_iters = snapshot_integer("BEERS_FACE_CANON_ITERS");
    s.lambda_cleanup_noncand_w =
      snapshot_number("BEERS_LAMBDA_CLEANUP_NONCAND_W");
    s.node_heur_dry_max = snapshot_integer("BEERS_NODE_HEUR_DRY_MAX");
    s.padm_probe = snapshot_number("BEERS_PADM_PROBE");
    s.sd_capbound_mut = snapshot_number("BEERS_SD_CAPBOUND_MUT");
    s.sd_gate_mix = snapshot_switch("BEERS_SD_GATE_MIX");
    s.test_padm_lanes_sequential =
      snapshot_switch("BEERS_TEST_PADM_LANES_SEQUENTIAL");
    s.ticks_per_sec = snapshot_number("BEERS_TICKS_PER_SEC");
    return s;
  }

  std::string
  environment_error()
  {
    std::set<std::string> retired;
    std::string msg = retired_environment_error(retired);
#if defined(_WIN32)
    char** env = _environ;
#elif defined(__APPLE__)
    char** env = *_NSGetEnviron();
#else
    char** env = environ;
#endif
    std::vector<std::pair<std::string, std::string>> set;
    for (; env && *env; ++env)
      {
        const std::string kv(*env);
        const std::size_t eq = kv.find('=');
        const std::string name = kv.substr(0, eq);
        if (name.rfind("BEERS_", 0) != 0) continue;
        set.emplace_back(name, eq == std::string::npos ? "" : kv.substr(eq + 1));
      }
    std::sort(set.begin(), set.end());
    for (const auto& kv : set)
      {
        const std::string& name = kv.first;
        // A retired name has its own line above.
        if (retired.count(name)) continue;
        const EnvSetting* s = find_env_setting(name);
        if (!s)
          {
            msg += "Error: the environment variable " + name +
                   " is not a setting of Beers; unset it (solver_options.md "
                   "lists the settings).\n";
            continue;
          }
        const std::string why = env_setting_problem(*s, kv.second.c_str());
        if (!why.empty())
          msg += "Error: " + util::beers_env_quoted(name.c_str(),
                                                    kv.second.c_str()) +
                 " " + why + ".\n";
      }
    return msg;
  }

  EnvironmentCheck::EnvironmentCheck() : error_(environment_error())
  {
    count_if_valid();
  }

  EnvironmentCheck::EnvironmentCheck(Join)
  {
    {
      const std::lock_guard<std::mutex> lock(g_entries_mutex);
      if (g_validated_entries > 0)
        {
          ++g_validated_entries;
          counted_ = true;
          return;
        }
    }
    error_ = environment_error();
    count_if_valid();
  }

  void EnvironmentCheck::count_if_valid()
  {
    if (!error_.empty()) return;
    const std::lock_guard<std::mutex> lock(g_entries_mutex);
    // The snapshot first, then the count: a snapshot that cannot be built
    // leaves the state as it was.
    if (g_validated_entries == 0)
      {
        g_snapshot_owner.reset(new util::EnvSnapshot(read_env_snapshot()));
        g_snapshot.store(g_snapshot_owner.get(), std::memory_order_release);
      }
    ++g_validated_entries;
    counted_ = true;
  }

  EnvironmentCheck::~EnvironmentCheck()
  {
    if (!counted_) return;
    const std::lock_guard<std::mutex> lock(g_entries_mutex);
    if (--g_validated_entries == 0)
      {
        g_snapshot.store(nullptr, std::memory_order_release);
        g_snapshot_owner.reset();
      }
  }
}  // namespace core
}  // namespace beers
