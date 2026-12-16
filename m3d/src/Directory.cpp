//  -*- c++ -*-
//  Creation of output directories                           Dec/15/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#include "../include/Directory.hpp"

#if defined(__APPLE__)
#include <cerrno>
#include <cstring>
#include <sys/stat.h>
#include <sys/types.h>
#else
#include <filesystem>
#include <system_error>
#endif

bool Directory::create(const std::string & path, std::string & error)
{
  error.clear();
#if defined(__APPLE__)
  // each parent in turn, then the directory itself; an existing one is fine
  for(size_t i=1; i<=path.size(); i++)
  {
    if( (i<path.size()) && (path[i]!='/') )
    {
      continue;
    }
    const std::string part = path.substr(0,i);
    if( (mkdir(part.c_str(), 0777)!=0) && (errno!=EEXIST) )
    {
      error = std::strerror(errno);
      return(false);
    }
  }
  struct stat info;
  if( (stat(path.c_str(), &info)!=0) || !S_ISDIR(info.st_mode) )
  {
    error = "not a directory";
    return(false);
  }
  return(true);
#else
  // create_directories returns false also when the directory already
  // exists, which is not an error: check the error code
  std::error_code dirError;
  std::filesystem::create_directories(path, dirError);
  if(dirError)
  {
    error = dirError.message();
    return(false);
  }
  return(true);
#endif
}
