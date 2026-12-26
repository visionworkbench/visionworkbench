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

// Command-line parsing, error handling, and the log file of the VW tools

#ifndef __VW_TOOLS_PROGRAM_OPTIONS_H__
#define __VW_TOOLS_PROGRAM_OPTIONS_H__

#include <vw/Core/Exception.h>
#include <vw/Core/Log.h>
#include <vw/FileIO/GdalWriteOptions.h>

#include <boost/program_options.hpp>

#include <exception>
#include <iostream>
#include <new>
#include <string>
#include <vector>

// The catch blocks at the end of main() in the VW tools. Each prints the error
// and returns 1.
#define VW_STANDARD_CATCHES                                    \
  catch (const vw::ArgumentErr& e) {                           \
    vw::vw_out() << "\n\nERROR: " << e.what() << "\n\n";       \
    return 1;                                                  \
  } catch (const vw::Exception& e) {                           \
    std::cerr << "\n\nERROR: " << e.what() << "\n\n";          \
    return 1;                                                  \
  } catch (const std::bad_alloc& e) {                          \
    std::cerr << "\n\nERROR: Ran out of memory!\n\n";          \
    return 1;                                                  \
  } catch (const std::exception& e) {                          \
    std::cerr << "\n\nERROR: " << e.what() << "\n\n";          \
    return 1;                                                  \
  }

namespace vw {
namespace tools {

  // Parse the command line, as in ASP. The options in public_options are shown
  // with --help. The options in all_public_options and positional_options are
  // parsed. Sets the environment variables, handles --help and --version, and
  // applies the write options.
  boost::program_options::variables_map
  checkCommandLine(int argc, char *argv[], vw::GdalWriteOptions& opt,
                   boost::program_options::options_description const& public_options,
                   boost::program_options::options_description const& all_public_options,
                   boost::program_options::options_description const& positional_options,
                   boost::program_options::positional_options_description const&
                   positional_desc,
                   std::string & usage_comment,
                   bool allow_unregistered,
                   std::vector<std::string> & unregistered);

  // Write a log file with the VW version, the command, and the system info, named
  // from the output prefix, and copy the console output to it
  void logToFile(int argc, char *argv[], std::string const& out_prefix);

}} // namespace vw::tools

#endif // __VW_TOOLS_PROGRAM_OPTIONS_H__
