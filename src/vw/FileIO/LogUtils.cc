// __BEGIN_LICENSE__
//  Copyright (c) 2006-2026, United States Government as represented by the
//  Administrator of the National Aeronautics and Space Administration. All
//  rights reserved.
//
//  The NASA Vision Workbench is licensed under the Apache License,
//  Version 2.0 (the "License"); you may not use this file except in
//  compliance with the License. You may obtain a copy of the License at
//  http://www.apache.org/licenses/LICENSE-2.0
//
//  Unless required by applicable law or agreed to in writing, software
//  distributed under the License is distributed on an "AS IS" BASIS,
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
//  See the License for the specific language governing permissions and
//  limitations under the License.
// __END_LICENSE__

#include <vw/FileIO/LogUtils.h>
#include <vw/FileIO/FileUtils.h>
#include <vw/Core/Exception.h>
#include <vw/Core/Log.h>

#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/filesystem.hpp>
#include <boost/shared_ptr.hpp>

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <unistd.h>

namespace fs = boost::filesystem;

namespace {

// A path component is limited to 255 bytes on most file systems. If the prefix
// basename plus the suffix would exceed that, shorten the basename. The suffix
// has a time and pid, so the name stays unique.
std::string capPrefixForSuffix(std::string const& out_prefix, size_t suffix_len) {
  const size_t budget = 250; // a margin below the 255-byte limit
  fs::path p(out_prefix);
  std::string base = p.filename().string();
  size_t max_base = (budget > suffix_len) ? (budget - suffix_len) : 0;
  if (base.size() <= max_base)
    return out_prefix;
  base = base.substr(0, max_base);
  fs::path dir = p.parent_path();
  return dir.empty() ? base : (dir / base).string();
}

}

namespace vw {

void runCmdAppToFile(std::string const& cmd, std::string const& file) {
  std::string full_cmd = "echo '" + cmd + "' >> " + file;
  int code = system(full_cmd.c_str());
  full_cmd = cmd + " >> " + file + " 2>&1";
  code = system(full_cmd.c_str());
  full_cmd = "echo '' >> " + file;
  code = system(full_cmd.c_str());
  (void)code;
}

std::string extractProgName(std::string const& prog_str) {
  std::string prog_name = fs::path(prog_str).stem().string();
  std::string pref = "lt-";
  size_t lp = pref.size();
  if (prog_name.size() >= lp && prog_name.substr(0, lp) == pref)
    prog_name = prog_name.substr(lp, prog_name.size() - lp);
  return prog_name;
}

void logToFile(int argc, char *argv[], std::string const& out_prefix,
               std::string const& version_text,
               std::vector<std::string> const& extra_files) {

  if (out_prefix.empty())
    vw::vw_throw(vw::ArgumentErr() << "Output prefix was not set.\n");

  vw::create_out_dir(out_prefix);

  // The name has the program, the time without the year, and the process id
  std::string prog_name = extractProgName(argv[0]);
  std::string timestamp
    = boost::posix_time::to_iso_string(boost::posix_time::second_clock::local_time());
  std::string clean_timestamp = timestamp.substr(4, 9); // trim off the year
  clean_timestamp.replace(4, 1, 1, '-'); // replace T with -
  clean_timestamp.insert(2, 1, '-');     // insert - between month and day
  std::ostringstream os;
  os << "-log-" << prog_name << "-" << clean_timestamp << "-" << getpid() << ".txt";
  std::string suffix = os.str();
  std::string log_file = capPrefixForSuffix(out_prefix, suffix.size()) + suffix;
  vw::vw_out() << "Writing log: " << log_file << "\n";

  std::ofstream lg(log_file.c_str());
  lg << version_text << "\n";

  // The command, with quotes around tokens having spaces
  for (int s = 0; s < argc; s++) {
    std::string token = std::string(argv[s]);
    if (token == " ")
      continue;
    if (token.find(" ") != std::string::npos || token.find("\t") != std::string::npos)
      token = '"' + token + '"';
    lg << token + " ";
  }
  lg << "\n\n";
  lg.close(); // close before appending below

  // System info
  runCmdAppToFile("uname -a", log_file);
  if (fs::exists("/proc/meminfo"))
    runCmdAppToFile("cat /proc/meminfo 2>/dev/null | grep MemTotal", log_file);
  if (fs::exists("/proc/cpuinfo"))
    runCmdAppToFile("cat /proc/cpuinfo 2>/dev/null | tail -n 25", log_file);
  runCmdAppToFile("sysctl -a hw 2>/dev/null | grep -E \"ncpu|byteorder|memsize|"
                  "cpufamily|cachesize|mmx|sse|machine|model\" | grep -v ipv6",
                  log_file);

  for (auto const& f: extra_files) {
    if (!f.empty() && fs::exists(f))
      runCmdAppToFile("cat " + f + " 2>/dev/null", log_file);
  }

  // Save the current .vwrc
  char * home_ptr = getenv("HOME");
  if (home_ptr) {
    std::string vwrc = std::string(home_ptr) + "/.vwrc";
    if (fs::exists(vwrc))
      runCmdAppToFile("cat " + vwrc + " 2>/dev/null", log_file);
  }

  // Copy the console output to the log file, except the progress bar
  boost::shared_ptr<vw::LogInstance> current_log(new vw::LogInstance(log_file));
  current_log->rule_set() = vw::vw_log().console_log().rule_set();
  current_log->rule_set().add_rule(0, "*.progress");
  vw::vw_log().add(current_log);
}

} // namespace vw
