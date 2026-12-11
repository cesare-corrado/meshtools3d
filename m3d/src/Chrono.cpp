#include"../include/Chrono.hpp"
#include <iostream>
#include <string>

#if defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#else
#include <time.h>
#endif

// prints the time as h:mm:ss.mmm
std::ostream& operator << (std::ostream& c,const Chrono& cht)
{
  if(cht._counting)
  {
    c<<"(running)";
    return(c);
  }
  // work in integer milliseconds to avoid rounding 59.9996 s to "60"
  const unsigned long long total_ms = static_cast<unsigned long long>(cht._elapsed*1000.0 + 0.5);
  const unsigned long long hours    = total_ms/3600000ULL;
  const unsigned long long minutes  = (total_ms/60000ULL)%60ULL;
  const unsigned long long seconds  = (total_ms/1000ULL)%60ULL;
  const unsigned long long millisec = total_ms%1000ULL;
  const char oldfill = c.fill();
  c<<hours<<":"<<std::setw(2)<<std::right<<std::setfill('0')<<minutes
   <<":"<<std::setw(2)<<std::right<<std::setfill('0')<<seconds
   <<"."<<std::setw(3)<<std::right<<std::setfill('0')<<millisec;
  c.fill(oldfill);
  return(c);
}


Chrono::Chrono()
:_counting(false),
_t_start(0.0),
_elapsed(0.0)
{}

Chrono::~Chrono()
{
  reset();
}

// Wall-clock time in seconds from a monotonic clock. The origin is arbitrary:
// only differences are meaningful. CLOCK_MONOTONIC is used instead of time()
// (1 s resolution, can jump) and instead of clock() (CPU time, which is not
// the elapsed time, and sums over threads when TBB is used).
double Chrono::wallTimeNow()
{
#if defined(_WIN32) || defined(_WIN64)
  LARGE_INTEGER freq, count;
  QueryPerformanceFrequency(&freq);
  QueryPerformanceCounter(&count);
  return(static_cast<double>(count.QuadPart)/static_cast<double>(freq.QuadPart));
#else
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return(static_cast<double>(ts.tv_sec) + 1.0e-9*static_cast<double>(ts.tv_nsec));
#endif
}

void Chrono::start()
{
  if(!_counting)
  {
    _t_start=wallTimeNow();
    _counting=true;
  }
  else
  {
    std::cout<<"CHRONO: WARNING: NO START SINCE COUNTER WAS PREVIOUSLY STARTED"<<std::endl;
  }
}

void Chrono::stop()
{
  if(_counting)
  {
    _elapsed=_elapsed+(wallTimeNow()-_t_start);
    _counting=false;
  }
}

void Chrono::reset()
{
  _counting=false;
  _t_start=0.0;
  _elapsed=0.0;
}

void Chrono::printElapsedTime()
{
  if(_counting)
  {
    std::cout<<"CHRONO: WARNING: YOU HAVE TO STOP CHRONOMETER BEFORE EVALUATING ELAPSED TIME"<<std::endl;
  }
  else
  {
    std::cout<<(*this);
  }
}
