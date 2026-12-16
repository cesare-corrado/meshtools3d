//  -*- c++ -*-
//  Implementation of the TextFileWriter class
//==========================================================================

#include "../include/TextFileWriter.hpp"
#include <cstdlib>
#include <iostream>
#include <stdio.h>

namespace
{
  // bytes collected before a write
  const size_t BLOCK_SIZE = 1048576;
}

TextFileWriter::TextFileWriter(const std::string & fileName)
:_fileName(fileName),
_file(fileName.c_str(), std::ios::out | std::ios::binary),  // binary: "\n" also on Windows
_buffer()
{
  if(!_file)
  {
    std::cerr<<"ERROR: cannot open the file "<<_fileName<<std::endl;
    exit(1);
  }
  // room for the line that goes over the block size
  _buffer.reserve(BLOCK_SIZE+1024);
}

TextFileWriter::~TextFileWriter()
{
  if(_file.is_open())
  {
    _file<<_buffer;
  }
}

void TextFileWriter::append(const std::string & text)
{
  _buffer.append(text);
  flushIfFull();
}

void TextFileWriter::append(const char character)
{
  _buffer.push_back(character);
  flushIfFull();
}

void TextFileWriter::appendInteger(const size_t value)
{
  // written from the last digit; 20 digits are enough for 64 bits
  char digits[24];
  size_t first = sizeof(digits);
  size_t rest = value;
  do
  {
    first--;
    digits[first] = static_cast<char>('0'+rest%10);
    rest = rest/10;
  } while(rest>0);
  _buffer.append(digits+first, sizeof(digits)-first);
  flushIfFull();
}

void TextFileWriter::appendInteger(const int value)
{
  if(value<0)
  {
    _buffer.push_back('-');
    // through long int: -INT_MIN does not fit in an int
    appendInteger(static_cast<size_t>(-static_cast<long int>(value)));
  }
  else
  {
    appendInteger(static_cast<size_t>(value));
  }
}

void TextFileWriter::appendReal(const double value, const int width, const int precision)
{
  char text[64];
  const int length = snprintf(text, sizeof(text), "%*.*g", width, precision, value);
  if((length<0) || (static_cast<size_t>(length)>=sizeof(text)))
  {
    std::cerr<<"ERROR: number format not supported in "<<_fileName<<std::endl;
    exit(1);
  }
  _buffer.append(text, static_cast<size_t>(length));
  flushIfFull();
}

void TextFileWriter::close()
{
  flush();
  _file.close();
  if(!_file)
  {
    std::cerr<<"ERROR: the file "<<_fileName<<" was not written completely (disk full?)"<<std::endl;
    exit(1);
  }
}

void TextFileWriter::flushIfFull()
{
  if(_buffer.size()>=BLOCK_SIZE)
  {
    flush();
  }
}

void TextFileWriter::flush()
{
  _file<<_buffer;
  _buffer.clear();
  if(!_file)
  {
    std::cerr<<"ERROR: cannot write the file "<<_fileName<<" (disk full?)"<<std::endl;
    exit(1);
  }
}
