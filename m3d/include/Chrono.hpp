#ifndef _CHRONO_HPP
#define _CHRONO_HPP

#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <string>

/*!
  Chrono measures elapsed WALL-CLOCK time (not CPU time).
  It uses a monotonic clock, so it does not jump when the system clock is
  changed (e.g. by NTP), and it has sub-millisecond resolution.
  Successive start()/stop() pairs accumulate; reset() sets the time to zero.
*/
class Chrono
{
  public:
    Chrono();
    ~Chrono();
    void start();
    void stop();
    void reset();
    void printElapsedTime();
    // accumulated wall time in seconds (only valid when stopped)
    inline double elapsedSeconds() const {return(_elapsed);};
    inline bool isCounting() const {return(_counting);};
    friend std::ostream& operator << (std::ostream& c,const Chrono& cht);
  private:
    static double wallTimeNow();
    bool   _counting;
    double _t_start;
    double _elapsed;
};

#endif
