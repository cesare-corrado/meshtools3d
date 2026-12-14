//  -*- c++ -*-
//  TextFileWriter: fast output of large text files.
//
//  The text is collected in a memory buffer and written in large blocks;
//  std::endl on every line writes to the disk each time, and is slow.
//  A failed write (e.g. disk full) stops the program with an error.
//==========================================================================

#ifndef TEXTFILEWRITER_HPP
#define TEXTFILEWRITER_HPP

#include <cstddef>
#include <fstream>
#include <string>

class TextFileWriter
{
  public:
    explicit TextFileWriter(const std::string & fileName);
    // writes what is left; call close() to check the errors
    ~TextFileWriter();

    void append(const std::string & text);
    void append(const char character);
    void appendInteger(const size_t value);
    void appendInteger(const int value);
    // same text as stream<<std::setw(width)<<std::setprecision(precision)<<value
    void appendReal(const double value, const int width, const int precision);
    void close();

  private:
    // not implemented: a file has one writer
    TextFileWriter(const TextFileWriter &);
    TextFileWriter & operator=(const TextFileWriter &);

    void flushIfFull();
    void flush();

    std::string _fileName;
    std::ofstream _file;
    std::string _buffer;
};

#endif
