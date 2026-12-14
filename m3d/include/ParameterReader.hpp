#ifndef PARAMETERREADER_HPP
#define PARAMETERREADER_HPP

#include <string>
#include "GetPot.hpp"

/*!
  ParameterReader reads one parameter from two sources, with this precedence:
     command line  >  parameter (.par) file  >  built-in default
  The same key is used in both sources: "section/key". For example the .par
  entry
     [optimisation]
     exude_sliver_bound = 12
  is given on the command line as  optimisation/exude_sliver_bound=12
  A missing .par file is not an error: the defaults are used.
  ParameterReader only observes the two GetPot objects: it does not own them.
*/
class ParameterReader
{
  public:
    ParameterReader();
    ParameterReader(const GetPot * commandLine, const GetPot * parFile);
    ~ParameterReader();
    void set_sources(const GetPot * commandLine, const GetPot * parFile);
    int         getInt(const std::string & key, const int default_value) const;
    bool        getBool(const std::string & key, const bool default_value) const;
    double      getDouble(const std::string & key, const double default_value) const;
    std::string getString(const std::string & key, const std::string & default_value) const;
    inline bool isReady() const {return( (_commandLine!=NULL) && (_parFile!=NULL) );};

  private:
    const GetPot * _commandLine;
    const GetPot * _parFile;
};

#endif
