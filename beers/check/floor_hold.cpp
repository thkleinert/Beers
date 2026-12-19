/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/check/floor_hold.cpp
 * @brief Test helper, loaded with LD_PRELOAD: raises the resident set while
 * the main tree runs, for check_free_memory_floor.py.
 *
 * The free-memory floor (bilevel_min_free_memory) stops a solve only while
 * the process holds at least 1 GB, and it is read at most once per 0.25 s of
 * solve time over all the threads that test it (memory_probe::read, whose
 * last file is /proc/self/statm).  Once the solve has written text that
 * holds FLOOR_HOLD_LINE (default "[root-timing]", the -V report the root
 * prints just before the tree starts), the helper starts a thread of its
 * own that waits
 * FLOOR_HOLD_DELAY seconds of wall time (default 2) and then allocates and
 * touches as many bytes as bring the resident set to FLOOR_HOLD_MB (default
 * 1200).  The tree's own floor tests then see the raised resident set: the
 * serial tree's limit check at one thread, the asynchronous tree's workers
 * at each pass of their loop at two or more.
 *
 * It writes to FLOOR_HOLD_REPORT one line "placed rss_before_mb <x>
 * rss_after_mb <y>".  It sees the line through the output functions the
 * library calls: fwrite, which the run log (beers::util::log_out(),
 * std::cout) reaches stdout through, and printf and fprintf with their
 * _FORTIFY_SOURCE forms, all interposed.  Linux and glibc only.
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
// glibc's own names of the functions this helper calls under an
// interposed name (the same implementations).
extern "C" FILE* fopen64(const char* path, const char* mode);
extern "C" size_t _IO_fwrite(const void* ptr, size_t size, size_t count,
                             FILE* stream);

namespace {

std::atomic<bool> armed{false};
const char* trigger = "[root-timing]";
size_t trigger_length = 0;
void* volatile ballast = nullptr;

double residentMb() {
  long long size_pages = 0, rss_pages = 0;
  FILE* f = fopen64("/proc/self/statm", "r");
  if (!f) return 0.0;
  const int n = std::fscanf(f, "%lld %lld", &size_pages, &rss_pages);
  std::fclose(f);
  if (n != 2) return 0.0;
  return double(rss_pages) * double(sysconf(_SC_PAGESIZE)) / 1048576.0;
}

void sleepSeconds(double s) {
  timespec t;
  t.tv_sec = time_t(s);
  t.tv_nsec = long((s - double(t.tv_sec)) * 1e9);
  while (nanosleep(&t, &t) != 0) {
  }
}

// After the delay, allocates and touches the bytes that bring the resident
// set to FLOOR_HOLD_MB, and reports it.
void* place(void*) {
  const char* delay_env = std::getenv("FLOOR_HOLD_DELAY");
  sleepSeconds(delay_env ? std::atof(delay_env) : 2.0);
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
  const char* path = std::getenv("FLOOR_HOLD_REPORT");
  if (path && *path) {
    FILE* report = fopen64(path, "w");
    if (report) {
      std::fprintf(report, "placed rss_before_mb %.0f rss_after_mb %.0f\n",
                   before_mb, residentMb());
      std::fclose(report);
    }
  }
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
}

}  // namespace

extern "C" {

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
