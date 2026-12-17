/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/check/floor_hold.cpp
 * @brief Test helper, loaded with LD_PRELOAD: raises the resident set
 * during a guessed-cutoff sub-MIP call, in a thread of the call, for
 * check_floor_during_submip.py.
 *
 * The free-memory floor (bilevel_min_free_memory) stops a solve only while
 * the process holds at least 1 GB, and it is read at most once per 0.25 s of
 * solve time over all the threads that test it (memory_probe::read, whose
 * last file is /proc/self/statm).  The helper allocates and touches as many
 * bytes as bring the resident set to FLOOR_HOLD_MB (default 1200), at the
 * moment FLOOR_HOLD_AT names:
 *
 *   start  In the thread that prints the first guessed-cutoff call's start
 *          line ("[guessed-cutoff] start at work ..."), which is the thread
 *          that runs the call; the helper then holds that thread for
 *          FLOOR_HOLD_SECONDS (default 0.5) of wall time, more than the
 *          reading interval, so the call's first floor test finds a reading
 *          due or the floor latched.
 *   sweep  As probe, after the calling thread has paused 0.5 s, more than
 *          the reading interval, at the first probe LP census line it
 *          writes (BEERS_LP_PROBE_LOG; the pass's warm base solve), so
 *          the reading falls at the pass's next poll, in its
 *          propagation-only sweep.
 *   probe  Inside the first floor reading, after that start line, that a
 *          sub-MIP's complementarity root probe makes (an open of
 *          /proc/self/statm with a beers::mip::ProbePass frame on its stack;
 *          only a sub-MIP's probe reads the floor; with
 *          bilevel_parallel_root_probe the probe runs on several threads,
 *          and the reading can be any of theirs), before the reading opens
 *          the file: that reading is the first to see the raised resident
 *          set, so the poll that made it trips the floor.
 *
 * It writes to FLOOR_HOLD_REPORT one line "placed <start|probe> <caller|
 * other> rss_before_mb <x> rss_after_mb <y>" (caller: the placing thread is
 * the one that printed the start line), for start a line "held <s> s", for
 * probe with the probe LP census on (BEERS_LP_PROBE_LOG) a line
 * "census_bytes <n>" (the census file's length at the placing), and
 * for every open of /proc/self/statm after the placing until the process
 * exits a line
 * "reading caller" or "reading other" (a floor reading by the calling
 * thread or by another thread).  It sees the start line through the output
 * functions the library calls: fwrite, which the run log
 * (beers::util::log_out(), std::cout) reaches stdout through, and printf and
 * fprintf with their _FORTIFY_SOURCE forms; and the readings through fopen,
 * all interposed.  Linux and glibc only.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dlfcn.h>
#include <execinfo.h>
#include <pthread.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <atomic>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>

extern "C" int __vprintf_chk(int flag, const char* format, va_list ap);
extern "C" int __vfprintf_chk(FILE* stream, int flag, const char* format,
                              va_list ap);
// glibc's own names of the functions this helper interposes (the same
// implementations), so that the wrappers need no symbol lookup.
extern "C" FILE* fopen64(const char* path, const char* mode);
extern "C" size_t _IO_fwrite(const void* ptr, size_t size, size_t count,
                             FILE* stream);

namespace {

// kIdle -> kArmed (start line seen; probe: waiting for the probe's reading)
// -> kPlacing -> kPlaced.
enum State { kIdle, kArmed, kPlacing, kPlaced };

bool at_probe = false;
// FLOOR_HOLD_AT=sweep: the probe placing, after the calling thread has
// paused at its first probe LP census line.
bool pause_at_census = false;
std::atomic<bool> census_paused{false};
std::atomic<int> state{kIdle};
std::atomic<pthread_t> caller{};
void* volatile ballast = nullptr;
FILE* report = nullptr;
pthread_mutex_t report_mx = PTHREAD_MUTEX_INITIALIZER;

double residentMb() {
  long long size_pages = 0, rss_pages = 0;
  FILE* f = fopen64("/proc/self/statm", "r");
  if (!f) return 0.0;
  const int n = std::fscanf(f, "%lld %lld", &size_pages, &rss_pages);
  std::fclose(f);
  if (n != 2) return 0.0;
  return double(rss_pages) * double(sysconf(_SC_PAGESIZE)) / 1048576.0;
}

void note(const char* line) {
  if (!report) return;
  pthread_mutex_lock(&report_mx);
  std::fputs(line, report);
  std::fflush(report);
  pthread_mutex_unlock(&report_mx);
}

bool isCaller() { return pthread_equal(caller.load(), pthread_self()); }

// Allocates and touches the bytes that bring the resident set to
// FLOOR_HOLD_MB and reports it.
void placeBallast(const char* where) {
  const char* mb_env = std::getenv("FLOOR_HOLD_MB");
  const double target_mb = mb_env ? std::atof(mb_env) : 1200.0;
  const double before_mb = residentMb();
  const double need_mb = target_mb - before_mb;
  if (need_mb > 0.0) {
    const size_t bytes = size_t(need_mb * 1048576.0);
    void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE,
                   MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (p != MAP_FAILED) {
      // Huge pages, where the kernel offers them, touch the block in a few
      // hundred faults instead of a few hundred thousand.
      madvise(p, bytes, MADV_HUGEPAGE);
      std::memset(p, 1, bytes);
      ballast = p;
    }
  }
  char line[256];
  std::snprintf(line, sizeof(line),
                "placed %s %s rss_before_mb %.0f rss_after_mb %.0f\n", where,
                isCaller() ? "caller" : "other", before_mb, residentMb());
  note(line);
}

void sleepSeconds(double s) {
  timespec t;
  t.tv_sec = time_t(s);
  t.tv_nsec = long((s - double(t.tv_sec)) * 1e9);
  while (nanosleep(&t, &t) != 0) {
  }
}

// A return address on the stack of the calling thread lies in a function of
// beers::mip::ProbePass (by the dynamic symbol nearest below it; lambdas and
// member functions of the class carry its name).
bool inProbePass() {
  void* frames[64];
  const int n = backtrace(frames, 64);
  for (int i = 0; i < n; ++i) {
    Dl_info info;
    if (dladdr(frames[i], &info) && info.dli_sname &&
        std::strstr(info.dli_sname, "9ProbePass"))
      return true;
  }
  return false;
}

// With the probe LP census on (BEERS_LP_PROBE_LOG=<path>), the census
// file's length at the placing, after every output stream is flushed: the
// census lines before it were written before the probe's poll tripped the
// floor.
void censusMark() {
  const char* path = std::getenv("BEERS_LP_PROBE_LOG");
  if (!path || !*path) return;
  std::fflush(nullptr);
  struct stat st;
  if (stat(path, &st) != 0) return;
  char line[64];
  std::snprintf(line, sizeof(line), "census_bytes %lld\n",
                (long long)st.st_size);
  note(line);
}

const char kStartLine[] = "[guessed-cutoff] start at work ";
constexpr size_t kStartLength = sizeof(kStartLine) - 1;

// The calling thread has printed a call's start line.
void atStart() {
  int expected = kIdle;
  if (!state.compare_exchange_strong(expected, kArmed)) return;
  caller.store(pthread_self());
  if (at_probe) return;
  state.store(kPlacing);
  placeBallast("start");
  const char* hold_env = std::getenv("FLOOR_HOLD_SECONDS");
  const double hold_s = hold_env ? std::atof(hold_env) : 0.5;
  timespec t0, t1;
  clock_gettime(CLOCK_MONOTONIC, &t0);
  sleepSeconds(hold_s);
  clock_gettime(CLOCK_MONOTONIC, &t1);
  char line[64];
  std::snprintf(line, sizeof(line), "held %.3f s\n",
                double(t1.tv_sec - t0.tv_sec) +
                    1e-9 * double(t1.tv_nsec - t0.tv_nsec));
  note(line);
  state.store(kPlaced);
}

// A formatted line the library is about to print.
void seen(const char* format) {
  if (format == nullptr) return;
  if (pause_at_census && state.load() == kArmed && isCaller() &&
      std::strncmp(format, "PROBELP pass=", 13) == 0 &&
      !census_paused.exchange(true)) {
    note("paused at census\n");
    sleepSeconds(0.5);
    return;
  }
  if (state.load() != kIdle) return;
  if (std::strncmp(format, kStartLine, kStartLength) == 0) atStart();
}

// Text the library has written, `length` bytes (no terminating zero).
void seenText(const char* text, size_t length) {
  if (text == nullptr || length < kStartLength || state.load() != kIdle)
    return;
  if (std::memcmp(text, kStartLine, kStartLength) == 0) atStart();
}

__attribute__((constructor)) void start() {
  const char* at = std::getenv("FLOOR_HOLD_AT");
  pause_at_census = at && std::strcmp(at, "sweep") == 0;
  at_probe = pause_at_census || (at && std::strcmp(at, "probe") == 0);
  const char* path = std::getenv("FLOOR_HOLD_REPORT");
  if (path && *path) report = fopen64(path, "w");
  // The first backtrace loads the unwinder; do it before any solver thread
  // runs.
  void* frames[4];
  backtrace(frames, 4);
}

}  // namespace

extern "C" {

FILE* fopen(const char* path, const char* mode) {
  if (path && std::strcmp(path, "/proc/self/statm") == 0) {
    const int s = state.load();
    if (s == kArmed && inProbePass()) {
      int expected = kArmed;
      if (state.compare_exchange_strong(expected, kPlacing)) {
        placeBallast("probe");
        censusMark();
        state.store(kPlaced);
      }
    } else if (s == kPlaced) {
      note(isCaller() ? "reading caller\n" : "reading other\n");
    }
  }
  return fopen64(path, mode);
}

size_t fwrite(const void* ptr, size_t size, size_t count, FILE* stream) {
  const size_t n = _IO_fwrite(ptr, size, count, stream);
  seenText(static_cast<const char*>(ptr), size * count);
  return n;
}

int printf(const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = std::vprintf(format, ap);
  va_end(ap);
  seen(format);
  return n;
}

int __printf_chk(int flag, const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = __vprintf_chk(flag, format, ap);
  va_end(ap);
  seen(format);
  return n;
}

int fprintf(FILE* stream, const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = std::vfprintf(stream, format, ap);
  va_end(ap);
  seen(format);
  return n;
}

int __fprintf_chk(FILE* stream, int flag, const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = __vfprintf_chk(stream, flag, format, ap);
  va_end(ap);
  seen(format);
  return n;
}

}  // extern "C"
