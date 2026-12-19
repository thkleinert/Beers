/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/check/floor_hold.cpp
 * @brief Test helper, loaded with LD_PRELOAD: makes the memory probe read a
 * resident set past the free-memory floor's 1 GB gate while the main tree
 * runs, for check_free_memory_floor.py.
 *
 * The free-memory floor (bilevel_min_free_memory) stops a solve only while
 * the process holds at least 1 GB, and it is read at most once per 0.25 s of
 * solve time over all the threads that test it (memory_probe::read, whose
 * last file is /proc/self/statm).  Once the solve has written text that
 * holds FLOOR_HOLD_LINE (default "[root-timing]", the -V report the root
 * prints just before the tree starts), the helper starts a thread of its
 * own that waits FLOOR_HOLD_DELAY seconds of wall time (default 2), writes
 * to FLOOR_HOLD_REPORT one line "armed rss_mb <x> below_mb <b> held_mb <h>"
 * (x the process's real resident set) and then arms the reading.  From then
 * on every open of /proc/self/statm (fopen and fopen64 are interposed)
 * returns a resident set the helper sets: FLOOR_HOLD_BELOW_MB (default
 * 1000, under the gate) for the first FLOOR_HOLD_BELOW_READS opens (default
 * 3), FLOOR_HOLD_MB (default 1200) after them.  The tree's own floor tests
 * then see the set value: the serial tree's limit check at one thread, the
 * asynchronous tree's workers at each pass of their loop at two or more.
 *
 * No memory is allocated: the verdict does not depend on how fast, or
 * whether, the machine makes a large block resident (an earlier version
 * touched 1 GB and wrote its report afterwards; on a slow runner the floor
 * saw the block half touched, the solve stopped and exited, and the report
 * was never written).  At exit the helper appends "reads below <n> held <m>",
 * the number of statm opens it answered with each value.
 *
 * It sees the line through the output functions the library calls: fwrite,
 * which the run log (beers::util::log_out(), std::cout) reaches stdout
 * through, and printf and fprintf with their _FORTIFY_SOURCE forms, all
 * interposed.  Linux and glibc only.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dlfcn.h>
#include <pthread.h>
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
// glibc's own name of fwrite, which this helper calls under the interposed
// name (the same implementation).
extern "C" size_t _IO_fwrite(const void* ptr, size_t size, size_t count,
                             FILE* stream);

namespace {

using FopenFn = FILE* (*)(const char*, const char*);

std::atomic<bool> armed{false};    // the trigger line was seen
std::atomic<bool> holding{false};  // statm opens answer the set value
std::atomic<long> statm_opens{0};  // answered since the arming
const char* trigger = "[root-timing]";
size_t trigger_length = 0;
double below_mb = 1000.0;
long below_reads = 3;
double held_mb = 1200.0;
const char* report_path = nullptr;

// glibc's fopen and fopen64, behind the interposed names.
FILE* realFopen(const char* path, const char* mode, bool large) {
  static FopenFn real = reinterpret_cast<FopenFn>(dlsym(RTLD_NEXT, "fopen"));
  static FopenFn real64 =
      reinterpret_cast<FopenFn>(dlsym(RTLD_NEXT, "fopen64"));
  return (large ? real64 : real)(path, mode);
}

double residentMb() {
  long long size_pages = 0, rss_pages = 0;
  FILE* f = realFopen("/proc/self/statm", "r", true);
  if (!f) return 0.0;
  const int n = std::fscanf(f, "%lld %lld", &size_pages, &rss_pages);
  std::fclose(f);
  if (n != 2) return 0.0;
  return double(rss_pages) * double(sysconf(_SC_PAGESIZE)) / 1048576.0;
}

// A statm stream whose size and resident fields say `mb`.
FILE* statmHolding(double mb) {
  const long long pages =
      (long long)(mb * 1048576.0 / double(sysconf(_SC_PAGESIZE)));
  FILE* f = fmemopen(nullptr, 128, "w+");
  if (!f) return nullptr;
  // The size field differs from the resident field, so a probe that read
  // the wrong field would name another value in the floor warning.
  std::fprintf(f, "%lld %lld 0 0 0 0 0\n", 4 * pages, pages);
  std::rewind(f);
  return f;
}

FILE* interposedFopen(const char* path, const char* mode, bool large) {
  if (holding.load(std::memory_order_acquire) && path != nullptr &&
      std::strcmp(path, "/proc/self/statm") == 0) {
    const long n = statm_opens.fetch_add(1, std::memory_order_relaxed);
    return statmHolding(n < below_reads ? below_mb : held_mb);
  }
  return realFopen(path, mode, large);
}

void sleepSeconds(double s) {
  timespec t;
  t.tv_sec = time_t(s);
  t.tv_nsec = long((s - double(t.tv_sec)) * 1e9);
  while (nanosleep(&t, &t) != 0) {
  }
}

// After the delay, writes the report line and then arms the reading, so a
// stop the reading causes always finds the report written.
void* place(void*) {
  const char* delay_env = std::getenv("FLOOR_HOLD_DELAY");
  sleepSeconds(delay_env ? std::atof(delay_env) : 2.0);
  if (report_path) {
    FILE* report = realFopen(report_path, "w", true);
    if (report) {
      std::fprintf(report, "armed rss_mb %.0f below_mb %.0f held_mb %.0f\n",
                   residentMb(), below_mb, held_mb);
      std::fclose(report);
    }
  }
  holding.store(true, std::memory_order_release);
  return nullptr;
}

void arm() {
  if (armed.exchange(true)) return;
  pthread_t t;
  if (pthread_create(&t, nullptr, place, nullptr) == 0) pthread_detach(t);
}

// Text the library has written, `length` bytes (no terminating zero).
void seenText(const char* text, size_t length) {
  if (text == nullptr || armed.load() || length < trigger_length) return;
  if (memmem(text, length, trigger, trigger_length) != nullptr) arm();
}

// A formatted line the library is about to print.
void seen(const char* format) {
  if (format == nullptr || armed.load()) return;
  if (std::strstr(format, trigger) != nullptr) arm();
}

__attribute__((constructor)) void start() {
  const char* line = std::getenv("FLOOR_HOLD_LINE");
  if (line && *line) trigger = line;
  trigger_length = std::strlen(trigger);
  if (const char* v = std::getenv("FLOOR_HOLD_BELOW_MB"))
    below_mb = std::atof(v);
  if (const char* v = std::getenv("FLOOR_HOLD_BELOW_READS"))
    below_reads = std::atol(v);
  if (const char* v = std::getenv("FLOOR_HOLD_MB")) held_mb = std::atof(v);
  const char* path = std::getenv("FLOOR_HOLD_REPORT");
  if (path && *path) report_path = path;
}

// The statm opens answered, appended to the report (after the solve's
// report, at normal exit).
__attribute__((destructor)) void finish() {
  if (!report_path || !holding.load()) return;
  FILE* report = realFopen(report_path, "a", true);
  if (!report) return;
  const long n = statm_opens.load();
  const long below = n < below_reads ? n : below_reads;
  std::fprintf(report, "reads below %ld held %ld\n", below, n - below);
  std::fclose(report);
}

}  // namespace

extern "C" {

FILE* fopen(const char* path, const char* mode) {
  return interposedFopen(path, mode, false);
}

FILE* fopen64(const char* path, const char* mode) {
  return interposedFopen(path, mode, true);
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
