/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/check/rss_ballast.cpp
 * @brief Test helper, loaded with LD_PRELOAD: trips the free-memory floor
 * at a chosen point of a guessed-cutoff sub-MIP call, and holds the call
 * there until the floor has tripped.
 *
 * The free-memory floor (bilevel_min_free_memory) stops a solve only while
 * the process holds at least 1 GB, and the asynchronous tree's workers read
 * it once per 0.25 s of solve time.  check_floor_during_submip.py runs the
 * solver with the floor above any machine's memory and with
 * RSS_BALLAST_AT=<point>, where <point> is
 *
 *   call   the call's start line ("[guessed-cutoff] start at work ...",
 *          printed by the thread that runs the call), or
 *   probe  the first complementarity probe pass that thread enters after
 *          the start line ("[probe-enter] ..." under BEERS_PROBE_TRACE):
 *          the sub-MIP's root probe.
 *
 * At that point, in the calling thread, the helper allocates and touches as
 * many bytes as bring the resident set to RSS_BALLAST_MB (default 1200), so
 * the next floor reading trips the floor.  It then holds the thread until
 * another thread has read /proc/self/statm (the last file of a floor
 * reading, memory_probe::read) and has afterwards locked a mutex: in the
 * worker loop that reader then has latched the floor and set the tree's
 * stop flag (the stop comes before the worker leaves its loop, and leaving
 * takes the tree's mutex).  The call therefore resumes with the stop set,
 * whatever the speed of the machine, and the solver's own polls decide how
 * soon it ends.  Without a reading within RSS_BALLAST_WAIT seconds
 * (default 120) the thread resumes anyway and the report says so.
 *
 * The helper writes what it saw to RSS_BALLAST_REPORT, one line each:
 * "placed <point> rss_before_mb <x> rss_after_mb <y>", then "latched" or
 * "timeout", and, under BEERS_PROBE_TRACE, the calling thread's
 * "[probe] pass done: ..." lines after the point.
 *
 * It sees the lines by interposing the formatted-output functions the
 * library calls (printf and fprintf, and their _FORTIFY_SOURCE forms), and
 * the reading and the lock by interposing fopen and pthread_mutex_lock.
 * Linux and glibc only.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <sys/mman.h>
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
extern "C" int __pthread_mutex_lock(pthread_mutex_t* mutex);
extern "C" FILE* fopen64(const char* path, const char* mode);

namespace {

enum Point { kNone, kCall, kProbe };

// kIdle -> kCalled (start line seen; kProbe only) -> kWaiting (ballast in
// place, calling thread held) -> kRead (another thread read statm) ->
// kLatched (that thread locked a mutex) -> kDone (calling thread resumed).
enum State { kIdle, kCalled, kWaiting, kRead, kLatched, kDone };

Point point = kNone;
std::atomic<int> state{kIdle};
std::atomic<pthread_t> caller{};
std::atomic<pthread_t> reader{};
void* volatile ballast = nullptr;
FILE* report = nullptr;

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
  std::fputs(line, report);
  std::fflush(report);
}

// In the calling thread: put the ballast in place and hold the thread until
// another thread has tripped the floor.
void tripAndHold() {
  const char* mb_env = std::getenv("RSS_BALLAST_MB");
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
                "placed %s rss_before_mb %.0f rss_after_mb %.0f\n",
                point == kCall ? "call" : "probe", before_mb, residentMb());
  note(line);
  state.store(kWaiting);
  const char* wait_env = std::getenv("RSS_BALLAST_WAIT");
  const double wait_s = wait_env ? std::atof(wait_env) : 120.0;
  timespec t0;
  clock_gettime(CLOCK_MONOTONIC, &t0);
  for (;;) {
    if (state.load() == kLatched) {
      note("latched\n");
      break;
    }
    timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    if (double(t.tv_sec - t0.tv_sec) + 1e-9 * double(t.tv_nsec - t0.tv_nsec) >
        wait_s) {
      note("timeout\n");
      break;
    }
    usleep(1000);
  }
  state.store(kDone);
}

bool isCaller() {
  return state.load() != kIdle && pthread_equal(caller.load(), pthread_self());
}

// A formatted line the library is about to print.
void seen(const char* format, va_list ap) {
  if (point == kNone || format == nullptr) return;
  if (state.load() == kIdle &&
      std::strncmp(format, "[guessed-cutoff] start at work ", 31) == 0) {
    caller.store(pthread_self());
    if (point == kCall) {
      tripAndHold();
    } else {
      state.store(kCalled);
    }
    return;
  }
  if (point == kProbe && state.load() == kCalled && isCaller() &&
      std::strncmp(format, "[probe-enter] ", 14) == 0) {
    tripAndHold();
    return;
  }
  if (state.load() == kDone && isCaller() &&
      std::strncmp(format, "[probe] pass done: ", 19) == 0) {
    char line[1024];
    std::vsnprintf(line, sizeof(line), format, ap);
    note(line);
  }
}

__attribute__((constructor)) void start() {
  const char* at = std::getenv("RSS_BALLAST_AT");
  if (!at) return;
  if (std::strcmp(at, "call") == 0) point = kCall;
  if (std::strcmp(at, "probe") == 0) point = kProbe;
  const char* path = std::getenv("RSS_BALLAST_REPORT");
  if (path && *path) report = fopen64(path, "w");
}

}  // namespace

extern "C" {

FILE* fopen(const char* path, const char* mode) {
  if (state.load() == kWaiting && path &&
      std::strcmp(path, "/proc/self/statm") == 0 &&
      !pthread_equal(caller.load(), pthread_self())) {
    reader.store(pthread_self());
    int expected = kWaiting;
    state.compare_exchange_strong(expected, kRead);
  }
  return fopen64(path, mode);
}

int pthread_mutex_lock(pthread_mutex_t* mutex) {
  if (state.load(std::memory_order_relaxed) == kRead &&
      pthread_equal(reader.load(), pthread_self())) {
    int expected = kRead;
    state.compare_exchange_strong(expected, kLatched);
  }
  return __pthread_mutex_lock(mutex);
}

int printf(const char* format, ...) {
  va_list ap, copy;
  va_start(ap, format);
  va_copy(copy, ap);
  const int n = std::vprintf(format, ap);
  seen(format, copy);
  va_end(copy);
  va_end(ap);
  return n;
}

int __printf_chk(int flag, const char* format, ...) {
  va_list ap, copy;
  va_start(ap, format);
  va_copy(copy, ap);
  const int n = __vprintf_chk(flag, format, ap);
  seen(format, copy);
  va_end(copy);
  va_end(ap);
  return n;
}

int fprintf(FILE* stream, const char* format, ...) {
  va_list ap, copy;
  va_start(ap, format);
  va_copy(copy, ap);
  const int n = std::vfprintf(stream, format, ap);
  seen(format, copy);
  va_end(copy);
  va_end(ap);
  return n;
}

int __fprintf_chk(FILE* stream, int flag, const char* format, ...) {
  va_list ap, copy;
  va_start(ap, format);
  va_copy(copy, ap);
  const int n = __vfprintf_chk(stream, flag, format, ap);
  seen(format, copy);
  va_end(copy);
  va_end(ap);
  return n;
}

}  // extern "C"
