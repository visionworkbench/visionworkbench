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

#include <vw/tools/ProgramOptions.h>
#include <vw/FileIO/EnvUtils.h>
#include <vw/FileIO/LogUtils.h>
#include <vw/vw_config.h>
#include <vw/vw_date_config.h>

#include <boost/version.hpp>
#include <gdal_version.h>
#include <omp.h>

#include <sstream>

namespace po = boost::program_options;

namespace vw {
namespace tools {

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

  vw::setVwEnvVars();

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

void logToFile(int argc, char *argv[], std::string const& out_prefix) {
  std::ostringstream os;
  os << VW_PACKAGE_STRING << "\n" << "Build ID: " << VW_COMMIT_ID << "\n";
  std::vector<std::string> extra_files;
  vw::logToFile(argc, argv, out_prefix, os.str(), extra_files);
}

}} // namespace vw::tools
