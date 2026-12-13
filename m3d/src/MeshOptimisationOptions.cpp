#include "../include/MeshOptimisationOptions.hpp"
#include <iostream>
#include <string>

// default limits, see MeshOptimisationOptions.hpp
static const int    defaultOdtMaxIterations   = 5;
static const int    defaultLloydMaxIterations = 5;
static const double defaultExudeSliverBound   = 15.0; // degrees

// defaults: all optimisers on, deterministic limits only (same mesh as
// CGAL::make_mesh_3 with lloyd(max_iteration_number=5),
// odt(max_iteration_number=5), perturb(time_limit=0),
// exude(time_limit=0, sliver_bound=15))
MeshOptimisationOptions::MeshOptimisationOptions()
:_odt(true),
_odtMaxIterations(defaultOdtMaxIterations),
_odtTimeLimit(0.0),
_lloyd(true),
_lloydMaxIterations(defaultLloydMaxIterations),
_lloydTimeLimit(0.0),
_perturb(true),
_perturbSliverBound(0.0),
_perturbTimeLimit(0.0),
_exude(true),
_exudeSliverBound(defaultExudeSliverBound),
_exudeTimeLimit(0.0)
{}

MeshOptimisationOptions::MeshOptimisationOptions(const ParameterReader & params)
:_odt(true),
_odtMaxIterations(defaultOdtMaxIterations),
_odtTimeLimit(0.0),
_lloyd(true),
_lloydMaxIterations(defaultLloydMaxIterations),
_lloydTimeLimit(0.0),
_perturb(true),
_perturbSliverBound(0.0),
_perturbTimeLimit(0.0),
_exude(true),
_exudeSliverBound(defaultExudeSliverBound),
_exudeTimeLimit(0.0)
{
  readFrom(params);
}

MeshOptimisationOptions::~MeshOptimisationOptions()
{}

void MeshOptimisationOptions::readFrom(const ParameterReader & params)
{
  _odt                = (params.getInt("optimisation/odt", 1)!=0);
  _odtMaxIterations   = params.getInt("optimisation/odt_max_iterations", defaultOdtMaxIterations);
  _odtTimeLimit       = params.getDouble("optimisation/odt_time_limit", 0.0);
  _lloyd              = (params.getInt("optimisation/lloyd", 1)!=0);
  _lloydMaxIterations = params.getInt("optimisation/lloyd_max_iterations", defaultLloydMaxIterations);
  _lloydTimeLimit     = params.getDouble("optimisation/lloyd_time_limit", 0.0);
  _perturb            = (params.getInt("optimisation/perturb", 1)!=0);
  _perturbSliverBound = params.getDouble("optimisation/perturb_sliver_bound", 0.0);
  _perturbTimeLimit   = params.getDouble("optimisation/perturb_time_limit", 0.0);
  _exude              = (params.getInt("optimisation/exude", 1)!=0);
  _exudeSliverBound   = params.getDouble("optimisation/exude_sliver_bound", defaultExudeSliverBound);
  _exudeTimeLimit     = params.getDouble("optimisation/exude_time_limit", 0.0);

  // negative values have no meaning here: CGAL would treat them as "no limit"
  // or reject them, so they are set to 0 (no limit) with a warning
  if(_odtMaxIterations<0)
  {
    std::cerr<<"MeshOptimisationOptions: WARNING: optimisation/odt_max_iterations < 0, set to 0 (no limit)"<<std::endl;
    _odtMaxIterations=0;
  }
  if(_lloydMaxIterations<0)
  {
    std::cerr<<"MeshOptimisationOptions: WARNING: optimisation/lloyd_max_iterations < 0, set to 0 (no limit)"<<std::endl;
    _lloydMaxIterations=0;
  }
  checkNonNegative("optimisation/odt_time_limit", _odtTimeLimit);
  checkNonNegative("optimisation/lloyd_time_limit", _lloydTimeLimit);
  checkNonNegative("optimisation/perturb_sliver_bound", _perturbSliverBound);
  checkNonNegative("optimisation/perturb_time_limit", _perturbTimeLimit);
  checkNonNegative("optimisation/exude_sliver_bound", _exudeSliverBound);
  checkNonNegative("optimisation/exude_time_limit", _exudeTimeLimit);
}

void MeshOptimisationOptions::checkNonNegative(const std::string & key, double & value) const
{
  if(value<0.0)
  {
    std::cerr<<"MeshOptimisationOptions: WARNING: "<<key<<" < 0, set to 0 (no limit)"<<std::endl;
    value=0.0;
  }
}

void MeshOptimisationOptions::print(std::ostream & os) const
{
  os<<"Mesh optimisation options (0 = no limit):"<<std::endl;
  os<<"  odt     = "<<_odt    <<"  max_iterations = "<<_odtMaxIterations  <<"  time_limit = "<<_odtTimeLimit<<" s"<<std::endl;
  os<<"  lloyd   = "<<_lloyd  <<"  max_iterations = "<<_lloydMaxIterations<<"  time_limit = "<<_lloydTimeLimit<<" s"<<std::endl;
  os<<"  perturb = "<<_perturb<<"  sliver_bound = "<<_perturbSliverBound<<" deg  time_limit = "<<_perturbTimeLimit<<" s"<<std::endl;
  os<<"  exude   = "<<_exude  <<"  sliver_bound = "<<_exudeSliverBound  <<" deg  time_limit = "<<_exudeTimeLimit<<" s"<<std::endl;
}
