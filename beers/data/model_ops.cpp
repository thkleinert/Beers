// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the two non-trivial MPS roundtrip helpers
///         declared in model_ops.h (hgs_read -- the gunzip/temp-file
///         fallback for .mps.gz -- and its hgs_shell_quote helper).  Every
///         other hgs_* operation is a small inline util and stays in the
///         header (plain util-header style).
// -----------------------------------------------------------------------------

#include <beers/data/model_ops.h>

#include <memory>

namespace beers
{
  namespace util
  {
std::string
hgs_shell_quote(const std::string& s)
    {
      std::string q;
      q.reserve(s.size() + 2);
      q += '\'';
      for (char c : s)
        {
          if (c == '\'') q += "'\\''";
          else q += c;
        }
      q += '\'';
      return q;
    }

namespace
{
// While an object lives, the error messages logged by m reach errors through
// m's logging callback, with m's console output unchanged.  The destructor,
// on every path out of a read, restores m's output setting and clears the
// callback (m is the loader's own model, which has no callback of its own).
class ReadErrorCollector
{
public:
  ReadErrorCollector(Highs& m)
    : m_(m), collected_(std::make_shared<std::string>())
  {
    (void)m_.getOptionValue("output_flag", output_flag_);
    auto collected = collected_;
    (void)m_.setCallback(
      [collected](int callback_type, const std::string& message,
                  const HighsCallbackOutput* data_out, HighsCallbackInput*,
                  void*)
        {
          if (callback_type != kCallbackLogging || data_out == nullptr
              || data_out->log_type != HighsLogType::kError)
            return;
          std::string text = message;
          const std::size_t begin =
            text.find_first_not_of(' ', text.find(':') + 1);
          if (text.compare(0, 6, "ERROR:") == 0 && begin != std::string::npos)
            text = text.substr(begin);
          while (!text.empty() && (text.back() == '\n' || text.back() == ' '))
            text.pop_back();
          if (!collected->empty()) *collected += "; ";
          *collected += text;
        },
      nullptr);
    (void)m_.startCallback(kCallbackLogging);
    (void)m_.setOptionValue("output_flag", true);
  }
  ~ReadErrorCollector()
  {
    (void)m_.setOptionValue("output_flag", output_flag_);
    (void)m_.stopCallback(kCallbackLogging);
    (void)m_.setCallback(HighsCallbackFunctionType(), nullptr);
  }
  ReadErrorCollector(const ReadErrorCollector&) = delete;
  ReadErrorCollector& operator=(const ReadErrorCollector&) = delete;
  const std::string& errors() const { return *collected_; }

private:
  Highs& m_;
  std::shared_ptr<std::string> collected_;
  bool output_flag_ = false;
};

// Reads filename into m: the status, and in errors the error messages of
// the read (a malformed number names its line, section and text there).
HighsStatus
read_model(Highs& m, const std::string& filename, std::string& errors)
    {
      ReadErrorCollector collector(m);
      const HighsStatus status = m.readModel(filename);
      errors = collector.errors();
      return status;
    }

// Throws the read's error, with the reader's messages when there are any.
void
check_read(HighsStatus status, const std::string& errors)
    {
      if (status != HighsStatus::kError) return;
      if (errors.empty()) hgs_check(status, "read");
      throw beers::util::DefaultException("HGS_MODEL_OPS::read", errors);
    }

// errors with every occurrence of from replaced by to
std::string
replace_all(std::string errors, const std::string& from, const std::string& to)
    {
      for (std::size_t at = errors.find(from); at != std::string::npos;
           at = errors.find(from, at + to.size()))
        errors.replace(at, from.size(), to);
      return errors;
    }
} // namespace

void
hgs_read(Highs& m, std::string filename)
    {
      std::string errors;
      if (filename.size() >= 3 && filename.substr(filename.size() - 3) == ".gz")
        {
          // The MPS reader reads .mps.gz itself when built with zlib; only fall
          // back to an external gunzip when that fails.
          const HighsStatus status = read_model(m, filename, errors);
          if (status == HighsStatus::kOk) return;
          char tmp_base[] = "/tmp/beers_mps_XXXXXX";
          int fd = mkstemp(tmp_base);
          if (fd == -1)
            throw beers::util::DefaultException("HGS_MODEL_OPS::read", "mkstemp failed");
          ::close(fd);
          std::string tmp_file = std::string(tmp_base) + ".mps";
          std::string cmd = "gunzip -c " + hgs_shell_quote(filename) + " > " +
                            hgs_shell_quote(tmp_file);
          int rc = std::system(cmd.c_str());
          if (rc != 0)
            {
              std::remove(tmp_base);
              throw beers::util::DefaultException(
                "HGS_MODEL_OPS::read", "gunzip failed for " + filename);
            }
          const HighsStatus gunzipped_status = read_model(m, tmp_file, errors);
          std::remove(tmp_base);
          std::remove(tmp_file.c_str());
          // The messages name the file the user gave, not the copy
          check_read(gunzipped_status, replace_all(errors, tmp_file, filename));
        }
      else
        {
          check_read(read_model(m, filename, errors), errors);
        }
    }

  } // namespace util
} // namespace beers
