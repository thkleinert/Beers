// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the two non-trivial MPS roundtrip helpers
///         declared in model_ops.h (hgs_read -- the gunzip/temp-file
///         fallback for .mps.gz -- and its hgs_shell_quote helper).  Every
///         other hgs_* operation is a small inline util and stays in the
///         header (vanilla util-header style).
///
/// @author  Thomas Kleinert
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
// Reads filename into m: the status, and in errors the error messages of
// the read (a malformed number names its line, section and text there).
// The messages reach a logging callback only; m's output settings are
// restored after the read.
HighsStatus
read_model(Highs& m, const std::string& filename, std::string& errors)
    {
      bool output_flag = false;
      bool log_to_console = false;
      (void)m.getOptionValue("output_flag", output_flag);
      (void)m.getOptionValue("log_to_console", log_to_console);
      auto collected = std::make_shared<std::string>();
      (void)m.setCallback(
        [collected](int callback_type, const std::string& message,
                    const HighsCallbackOutput* data_out, HighsCallbackInput*,
                    void*)
          {
            if (callback_type != kCallbackLogging || data_out == nullptr
                || data_out->log_type != int(HighsLogType::kError))
              return;
            std::string text = message;
            const std::size_t begin = text.find_first_not_of(' ', text.find(':') + 1);
            if (text.compare(0, 6, "ERROR:") == 0 && begin != std::string::npos)
              text = text.substr(begin);
            while (!text.empty() && (text.back() == '\n' || text.back() == ' '))
              text.pop_back();
            if (!collected->empty()) *collected += "; ";
            *collected += text;
          },
        nullptr);
      (void)m.startCallback(kCallbackLogging);
      (void)m.setOptionValue("log_to_console", log_to_console);
      (void)m.setOptionValue("output_flag", true);
      const HighsStatus status = m.readModel(filename);
      (void)m.setOptionValue("output_flag", output_flag);
      (void)m.stopCallback(kCallbackLogging);
      errors = *collected;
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
} // namespace

void
hgs_read(Highs& m, std::string filename)
    {
      std::string errors;
      if (filename.size() >= 3 && filename.substr(filename.size() - 3) == ".gz")
        {
          // HiGHS reads .mps.gz natively when built with zlib; only fall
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
          check_read(gunzipped_status, errors);
        }
      else
        {
          check_read(read_model(m, filename, errors), errors);
        }
    }

  } // namespace util
} // namespace beers
