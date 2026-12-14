// The library's live display hook (beers/util/log_layout.hpp) with stdout on
// a terminal: the tree view's end-of-solve output and the start/stop
// protocol of an installed display.
//
// stdout is a pseudo-terminal for the library calls, so styling and the
// live rows are on (log_styled reads isatty(1) once); the verdicts print
// after stdout is restored.
//
//   no display   a solve without a display gets what a piped log gets: the
//                table, no BEERS_BNB_PLOT chart, every line of its natural
//                width.
//   display      with a display installed the chart is composed, fitted to
//                the terminal size the display's stop() reports.
//   stop racing  a stop on another thread while start() runs waits for it
//                and stops the display that started, once.
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <pty.h>
#include <string>
#include <thread>
#include <unistd.h>

#include "beers/util/log_layout.hpp"
#include "TestUtil.hpp"

namespace {

namespace lg = beers::util;
using beers_test::check;

// Terminal columns of a line: code points outside escape sequences.
int visibleWidth(const std::string& s) {
  int n = 0;
  for (size_t k = 0; k < s.size(); ++k) {
    if (s[k] == '\033') {
      while (k < s.size() && !(s[k] >= '@' && s[k] <= '~' && s[k] != '['))
        ++k;
      continue;
    }
    n += ((unsigned char)s[k] & 0xC0) != 0x80;
  }
  return n;
}

int widest(const std::string& text) {
  int w = 0;
  size_t a = 0;
  while (a < text.size()) {
    size_t b = text.find('\n', a);
    if (b == std::string::npos) b = text.size();
    w = std::max(w, visibleWidth(text.substr(a, b - a)));
    a = b + 1;
  }
  return w;
}

// A tree view of a few points: the root, two incumbents, the last state.
std::string treeView() {
  lg::log_plot_begin();
  lg::log_plot_point(-300, -100, true, 66.0, 1, 'A', "PADM", 2);
  lg::log_plot_point(-280, -150, true, 46.0, 50, 'T', "tree", 30);
  lg::log_plot_point(-250, -189, true, 24.0, 400, 'H', "heuristic", 80);
  lg::log_plot_point(-240, -189, true, 21.0, 900, 0, "", 60);
  return lg::log_footer_stop();
}

const char* const kAxis = "\u2514";   // the chart's axis corner

struct Display final : lg::LiveDisplay {
  std::atomic<int> starts{0}, stops{0};
  std::atomic<bool> in_start{false}, stopped_inside_start{false};
  std::atomic<bool> hold{false};
  bool start() override {
    in_start = true;
    ++starts;
    while (hold) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    in_start = false;
    return true;
  }
  void stop(int& rows, int& cols) override {
    if (in_start) stopped_inside_start = true;
    ++stops;
    rows = 40;
    cols = 120;
  }
};

}  // namespace

int main() {
  setenv("BEERS_BNB_PLOT", "1", 1);
  setenv("TERM", "xterm-256color", 1);
  unsetenv("NO_COLOR");
  unsetenv("BEERS_VERBOSE");
  std::fflush(stdout);
  int master = -1, slave = -1;
  if (openpty(&master, &slave, nullptr, nullptr, nullptr) != 0) {
    std::fprintf(stderr, "FAIL: openpty\n");
    return 1;
  }
  const int saved = dup(1);
  dup2(slave, 1);

  const bool live = lg::live_rows_enabled();

  // No display installed.
  (void)lg::log_title("Branch-and-bound");
  const std::string bare = treeView();

  // A display installed.
  Display display;
  lg::set_live_display(&display);
  (void)lg::log_title("Branch-and-bound");
  const std::string fitted = treeView();
  const int starts1 = display.starts, stops1 = display.stops;

  // A stop on another thread while start() runs.
  display.hold = true;
  std::thread title([] { (void)lg::log_title("Root"); });
  while (!display.in_start)
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  std::thread stopper([] { (void)lg::log_footer_stop(); });
  std::this_thread::sleep_for(std::chrono::milliseconds(200));
  display.hold = false;
  title.join();
  stopper.join();
  const int starts2 = display.starts, stops2 = display.stops;
  lg::set_live_display(nullptr);

  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  close(slave);
  close(master);

  check(live, "stdout on a pseudo-terminal: live rows enabled");
  check(!bare.empty(), "no display: the tree view's table is composed");
  check(bare.find(kAxis) == std::string::npos,
        "no display: no chart (as in a piped log)");
  check(widest(bare) < 200,
        "no display: table lines of their natural width (widest " +
            std::to_string(widest(bare)) + ")");
  check(starts1 == 1 && stops1 == 1,
        "display: started at the title and stopped once");
  check(fitted.find(kAxis) != std::string::npos,
        "display: the chart is composed");
  check(widest(fitted) <= 119,
        "display: every line fits the reported 120 columns (widest " +
            std::to_string(widest(fitted)) + ")");
  check(starts2 == 2 && stops2 == 2 && !display.stopped_inside_start,
        "stop during start: waits for start, stops the display once");
  return beers_test::failures == 0 ? 0 : 1;
}
