//  -*- c++ -*-
//  Creation of output directories                           Dec/15/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#ifndef DIRECTORY_HPP
#define DIRECTORY_HPP

#include <string>

/*!
  Directory creates a directory and its missing parents ("mkdir -p").
  std::filesystem is used everywhere but on macOS: there it needs macOS 10.15
  or newer, and POSIX mkdir keeps the program running on macOS 10.13.
*/
class Directory
{
  public:
    /// true if the directory exists at the end (also if it existed before);
    /// otherwise false, and error says why
    static bool create(const std::string & path, std::string & error);
};

#endif
