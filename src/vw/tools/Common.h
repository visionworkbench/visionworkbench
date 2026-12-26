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


#ifndef __VW_TOOLS_COMMON_H__
#define __VW_TOOLS_COMMON_H__

#include <vw/Image/ImageResource.h>
#include <vw/Core/Exception.h>
#include <vw/Core/Log.h>
#include <vw/FileIO/GdalWriteOptions.h>

#include <boost/program_options.hpp>
#include <boost/preprocessor.hpp>
#include <boost/assign/list_of.hpp>
#include <boost/algorithm/string/case_conv.hpp>
#include <exception>
#include <iostream>
#include <map>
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

//#define VW_PP_ELEM_TO_ELEM_STRING(s, data, elem) elem, BOOST_PP_STRINGIZE(elem)
//#define VW_PP_ELEM_TO_STRING_ELEM(s, data, elem) BOOST_PP_STRINGIZE(elem), elem

namespace vw {
namespace tools {

  VW_DEFINE_EXCEPTION(Usage, Exception);

  // Set GDAL_DATA, GDAL_DRIVER_PATH, PROJ_LIB, and PROJ_DATA from the location
  // of the program, or else from the dependencies directory set at build time
  void setVwEnvVars();

  // Parse the command line, as in ASP. The options in public_options are shown
  // with --help. The options in all_public_options and positional_options are
  // parsed. Handles --help and --version, and applies the write options.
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

  // Write a log file with the version, the command, and the system info, named
  // from the output prefix, and copy the console output to it
  void logToFile(int argc, char *argv[], std::string const& out_prefix);

/*
namespace detail {

template <typename T>
static const typename T::mapped_type& get(const T& m, const typename T::key_type& k) {
  typename T::const_iterator i = m.find(k);
  VW_ASSERT(i != m.end(), Usage() << "Unknown key: " << k);
  return i->second;
}
} // namespace detail
*/
/*
template <typename T>
class Tristate {
    T m_value;
    bool m_req;
    bool m_set;
  public:
    bool set() const {return m_set;}
    Tristate(const T& val = T(), bool required = false, bool is_set = false)
      : m_value(val), m_req(required), m_set(is_set) {}
    friend std::istream& operator>>(std::istream& in, Tristate& val) {
      T v;
      in >> v;
      val = v;
      return in;
    }
    Tristate& operator= (const T& value) {
      m_set = true;
      m_value = value;
      return *this;
    }
    operator const T&() const {
      VW_ASSERT(m_set || !m_req, LogicErr() << "Tried to access an unset required value");
      return m_value;
    }
    const T& value() const {
      VW_ASSERT(m_set || !m_req, LogicErr() << "Tried to access an unset required value");
      return m_value;
    }
};
*/
}} // namespace vw::tools
/*
// For situations when you need to define the channel in a header
#define VW_DEFINE_ENUM_PROTO(name, len, tuple)  \
  class name {                                  \
  public:                                       \
    enum Value {BOOST_PP_TUPLE_REM(len)tuple};  \
    static const Value elems[len];              \
    static size_t count() {return len;}         \
  private:                                      \
    typedef std::map<Value, std::string> s_t;   \
    typedef std::map<std::string, Value> v_t;   \
    static const s_t m_sm;                      \
    static const v_t m_vm;                      \
    Value m_val;                                \
  public:                                       \
    name() {}                                   \
  name(Value v) : m_val(v) {}                                           \
  name(const std::string& v) : m_val(vw::tools::detail::get(m_vm, boost::to_upper_copy(v))) {} \
    const std::string& string() const {                                 \
      return vw::tools::detail::get(m_sm, m_val);                       \
    }                                                                   \
    operator Value() const {return value();}                            \
    Value value() const {                                               \
      return m_val;                                                     \
    }                                                                   \
    friend std::istream& operator>>(std::istream& in, name& val) {      \
      std::string str;                                                  \
      in >> str;                                                        \
      val = name(str);                                                  \
      return in;                                                        \
    }                                                                   \
    friend std::ostream& operator<<(std::ostream& out, const name& val) { \
      out << val.string();                                              \
      return out;                                                       \
    }                                                                   \
    static std::string list(const std::string& delim = ", ") {          \
      std::string ret;                                                  \
      for (const Value& v : elems) {                                    \
        if (v != elems[0])                                              \
          ret += delim;                                                 \
        ret += name(v).string();                                        \
      }                                                                 \
      return ret;                                                       \
    }                                                                   \
  };

#define VW_DEFINE_ENUM_DEF(name, len, tuple)                            \
  const name::Value name::elems[len] = {BOOST_PP_TUPLE_REM(len)tuple};  \
  const name::s_t name::m_sm = boost::assign::map_list_of BOOST_PP_SEQ_TRANSFORM(VW_PP_ELEM_TO_ELEM_STRING, 0, BOOST_PP_TUPLE_TO_SEQ(len, tuple)); \
  const name::v_t name::m_vm = boost::assign::map_list_of BOOST_PP_SEQ_TRANSFORM(VW_PP_ELEM_TO_STRING_ELEM, 0, BOOST_PP_TUPLE_TO_SEQ(len, tuple));

#define VW_DEFINE_ENUM(name, len, tuple)        \
  VW_DEFINE_ENUM_PROTO(name, len, tuple);       \
  VW_DEFINE_ENUM_DEF(name, len, tuple);
*/
#endif
