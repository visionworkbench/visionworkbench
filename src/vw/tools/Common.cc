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

#include <vw/tools/Common.h>
#include <vw/Core/Exception.h>
#include <vw/Core/Log.h>
#include <vw/FileIO/FileUtils.h>
#include <vw/vw_config.h>
#include <vw/vw_date_config.h>

#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/dll.hpp>
#include <boost/filesystem.hpp>
#include <boost/shared_ptr.hpp>
#include <boost/version.hpp>
#include <gdal_version.h>
#include <omp.h>

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <unistd.h>

namespace po = boost::program_options;
namespace fs = boost::filesystem;

namespace vw {
namespace tools {

// Set an env var, or fail
void setEnvVar(std::string const& var, std::string const& val) {
  bool overwrite = true;
  if (setenv(var.c_str(), val.c_str(), overwrite) != 0)
    vw::vw_throw(vw::ArgumentErr() << "Failed to set environment variable: " << var
                 << " to value: " << val << ".\n");
}

void setVwEnvVars() {

  // The base of the install, as the program is in bin/ or libexec/. If it has
  // no GDAL data, as for a dev build, use the dependencies directory.
  std::string base_dir
    = boost::dll::program_location().parent_path().parent_path().string();
  if (!fs::exists(base_dir + "/share/gdal"))
    base_dir = VW_DEPS_DIR;

  // A missing dir is not an error, as GDAL and PROJ may find their data on
  // their own. The GDAL plugins may be in lib/gdalplugins or lib.
  if (fs::exists(base_dir + "/share/gdal")) {
    setEnvVar("GDAL_DATA", base_dir + "/share/gdal");
    setEnvVar("GDAL_DRIVER_PATH", base_dir + "/lib/gdalplugins:" + base_dir + "/lib");
  }

  if (fs::exists(base_dir + "/share/proj")) {
    setEnvVar("PROJ_LIB", base_dir + "/share/proj");
    setEnvVar("PROJ_DATA", base_dir + "/share/proj");
  }

  // Use the US English locale, as ASP does
  setEnvVar("LC_ALL", "en_US.UTF-8");
  setEnvVar("LANG", "en_US.UTF-8");
}

po::variables_map
checkCommandLine(int argc, char *argv[], vw::GdalWriteOptions& opt,
                 po::options_description const& public_options,
                 po::options_description const& all_public_options,
                 po::options_description const& positional_options,
                 po::positional_options_description const& positional_desc,
                 std::string & usage_comment,
                 bool allow_unregistered,
                 std::vector<std::string> & unregistered) {

  unregistered.clear();

  std::ostringstream ostr;
  ostr << "Usage: " << argv[0] << " " << usage_comment << "\n\n";
  ostr << "  [" << VW_PACKAGE_STRING << "]\n\n";
  usage_comment = ostr.str();

  setVwEnvVars();

  // OpenCV turns on OpenMP dynamic adjustment when it loads, and then a loop on a
  // busy machine may get fewer threads than requested. Turn it off.
  omp_set_dynamic(0);

  po::variables_map vm;
  try {
    po::options_description all_options;
    all_options.add(all_public_options).add(positional_options);

    if (allow_unregistered) {
      po::parsed_options parsed =
        po::command_line_parser(argc, argv).options(all_options).allow_unregistered()
         .style(po::command_line_style::unix_style).run();
      unregistered = po::collect_unrecognized(parsed.options, po::include_positional);
      po::store(parsed, vm);
    } else {
      po::parsed_options parsed =
        po::command_line_parser(argc, argv).options(all_options)
         .positional(positional_desc).style(po::command_line_style::unix_style).run();
      po::store(parsed, vm);
    }

    po::notify(vm);
  } catch (po::error const& e) {
    vw::vw_throw(vw::ArgumentErr() << "Error parsing input:\n"
                 << e.what() << "\n\n" << usage_comment << public_options);
  }

  if (vm.count("help")) {
    vw::vw_out() << usage_comment << public_options << "\n";
    exit(0);
  }

  if (vm.count("version")) {
    std::ostringstream vstr;
    vstr << VW_PACKAGE_STRING << "\n";
    vstr << "  Build ID: " << VW_COMMIT_ID << "\n";
    vstr << "\nBuilt against:\n";
    vstr << "  Boost C++ Libraries " << BOOST_LIB_VERSION << "\n";
    vstr << "  GDAL " << GDAL_RELEASE_NAME << " | " << GDAL_RELEASE_DATE << "\n";
    vw::vw_out() << vstr.str() << "\n";
    exit(0);
  }

  opt.setVwSettingsFromOpt();

  return vm;
}

// Append the output of a command to a file
void runCmdAppToFile(std::string const& cmd, std::string const& file) {
  std::string full_cmd = "echo '" + cmd + "' >> " + file;
  int code = system(full_cmd.c_str());
  full_cmd = cmd + " >> " + file + " 2>&1";
  code = system(full_cmd.c_str());
  full_cmd = "echo '' >> " + file;
  code = system(full_cmd.c_str());
  (void)code; // not all commands work on all machines
}

void logToFile(int argc, char *argv[], std::string const& out_prefix) {

  if (out_prefix.empty())
    vw::vw_throw(vw::ArgumentErr() << "Output prefix was not set.\n");

  vw::create_out_dir(out_prefix);

  // The name has the program, the time without the year, and the process id
  std::string prog_name = fs::path(argv[0]).stem().string();
  std::string timestamp
    = boost::posix_time::to_iso_string(boost::posix_time::second_clock::local_time());
  std::string clean_timestamp = timestamp.substr(4, 9);
  clean_timestamp.replace(4, 1, 1, '-');
  clean_timestamp.insert(2, 1, '-');
  std::ostringstream os;
  os << out_prefix << "-log-" << prog_name << "-" << clean_timestamp << "-"
     << getpid() << ".txt";
  std::string log_file = os.str();
  vw::vw_out() << "Writing log: " << log_file << "\n";

  std::ofstream lg(log_file.c_str());
  lg << VW_PACKAGE_STRING << "\n";
  lg << "Build ID: " << VW_COMMIT_ID << "\n\n";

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
  lg.close();

  // System info. Not all commands work on all machines.
  runCmdAppToFile("uname -a", log_file);
  if (fs::exists("/proc/meminfo"))
    runCmdAppToFile("cat /proc/meminfo 2>/dev/null | grep MemTotal", log_file);
  if (fs::exists("/proc/cpuinfo"))
    runCmdAppToFile("cat /proc/cpuinfo 2>/dev/null | tail -n 25", log_file);
  runCmdAppToFile("sysctl -a hw 2>/dev/null | grep -E \"ncpu|byteorder|memsize|"
                  "cpufamily|cachesize|mmx|sse|machine|model\" | grep -v ipv6",
                  log_file);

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

}} // namespace vw::tools
