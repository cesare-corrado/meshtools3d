#include "../include/ParameterReader.hpp"
#include <iostream>
#include <cstdlib>


ParameterReader::ParameterReader()
:_commandLine(NULL),
_parFile(NULL)
{}

ParameterReader::ParameterReader(const GetPot * commandLine, const GetPot * parFile)
:_commandLine(NULL),
_parFile(NULL)
{
  set_sources(commandLine, parFile);
}

ParameterReader::~ParameterReader()
{
  // observing pointers: never deleted here
  _commandLine=NULL;
  _parFile=NULL;
}

void ParameterReader::set_sources(const GetPot * commandLine, const GetPot * parFile)
{
  _commandLine=commandLine;
  _parFile=parFile;
}

// the .par value (or the default) becomes the default of the command line
int ParameterReader::getInt(const std::string & key, const int default_value) const
{
  if(!isReady())
  {
    std::cerr<<"ParameterReader: ERROR: sources not set (key "<<key<<")"<<std::endl;
    exit(1);
  }
  const int fromFile = (*_parFile)(key.c_str(), default_value);
  return((*_commandLine)(key.c_str(), fromFile));
}

bool ParameterReader::getBool(const std::string & key, const bool default_value) const
{
  if(!isReady())
  {
    std::cerr<<"ParameterReader: ERROR: sources not set (key "<<key<<")"<<std::endl;
    exit(1);
  }
  const bool fromFile = (*_parFile)(key.c_str(), default_value);
  return((*_commandLine)(key.c_str(), fromFile));
}

double ParameterReader::getDouble(const std::string & key, const double default_value) const
{
  if(!isReady())
  {
    std::cerr<<"ParameterReader: ERROR: sources not set (key "<<key<<")"<<std::endl;
    exit(1);
  }
  const double fromFile = (*_parFile)(key.c_str(), default_value);
  return((*_commandLine)(key.c_str(), fromFile));
}

std::string ParameterReader::getString(const std::string & key, const std::string & default_value) const
{
  if(!isReady())
  {
    std::cerr<<"ParameterReader: ERROR: sources not set (key "<<key<<")"<<std::endl;
    exit(1);
  }
  // copy at once: GetPot returns a pointer into its own storage
  const std::string fromFile = (*_parFile)(key.c_str(), default_value.c_str());
  return(std::string((*_commandLine)(key.c_str(), fromFile.c_str())));
}
