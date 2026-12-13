#ifndef MESHOPTIMISATIONOPTIONS_HPP
#define MESHOPTIMISATIONOPTIONS_HPP

#include <iostream>
#include <string>
#include "ParameterReader.hpp"

/*!
  Options of the four CGAL mesh optimisers run after the refinement, in the
  order used by CGAL::make_mesh_3: odt, lloyd, perturb, exude.
  Read from the [optimisation] section (command line > .par file > default).
  Defaults: all four optimisers on, no time limits, and:
   - odt_max_iterations = lloyd_max_iterations = 5: on three real hearts they
     converge after 16-17 iterations, but the first 5 give nearly the same final
     quality in 30-50% less total time;
   - exude_sliver_bound = 15: exude stops when all dihedral angles are above 15
     degrees. Without this bound exude takes about 1/3 of the total time (odt
     and lloyd to convergence), with nearly the same final quality.
  Limits:
   - max_iterations (odt, lloyd) and sliver_bound (perturb, exude, degrees)
     are deterministic: the same input gives the same mesh;
   - time_limit (seconds) is wall-clock time: when it is reached the mesh
     depends on machine speed and load, and a warning is printed.
  0 always means "no limit".
*/
class MeshOptimisationOptions
{
  public:
    MeshOptimisationOptions();
    MeshOptimisationOptions(const ParameterReader & params);
    ~MeshOptimisationOptions();
    void readFrom(const ParameterReader & params);
    void print(std::ostream & os) const;

    inline bool   odt() const {return(_odt);};
    inline int    odtMaxIterations() const {return(_odtMaxIterations);};
    inline double odtTimeLimit() const {return(_odtTimeLimit);};
    inline bool   lloyd() const {return(_lloyd);};
    inline int    lloydMaxIterations() const {return(_lloydMaxIterations);};
    inline double lloydTimeLimit() const {return(_lloydTimeLimit);};
    inline bool   perturb() const {return(_perturb);};
    inline double perturbSliverBound() const {return(_perturbSliverBound);};
    inline double perturbTimeLimit() const {return(_perturbTimeLimit);};
    inline bool   exude() const {return(_exude);};
    inline double exudeSliverBound() const {return(_exudeSliverBound);};
    inline double exudeTimeLimit() const {return(_exudeTimeLimit);};

  private:
    void checkNonNegative(const std::string & key, double & value) const;
    bool   _odt;
    int    _odtMaxIterations;
    double _odtTimeLimit;
    bool   _lloyd;
    int    _lloydMaxIterations;
    double _lloydTimeLimit;
    bool   _perturb;
    double _perturbSliverBound;
    double _perturbTimeLimit;
    bool   _exude;
    double _exudeSliverBound;
    double _exudeTimeLimit;
};

#endif
