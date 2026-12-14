#ifndef _LAPLACESOLVER_HPP
#define _LAPLACESOLVER_HPP

#include <fstream>
#include<iostream>
#include <string>
#include <vector>
#include<map>
#include "Mesh.hpp"
#include "ParameterReader.hpp"



struct CSR_pattern
{
  std::vector<long int> I;
  std::vector<long int> J;
  size_t n_zero;
  CSR_pattern()
  :I(0,0),
  J(0,0),
  n_zero(0)
  {};
  CSR_pattern(CSR_pattern & srcpattern)
  :I(0,0),
  J(0,0),
  n_zero(0)
  {
    I=srcpattern.I;
    J=srcpattern.J;
    n_zero=srcpattern.n_zero;
  }
  void clear()
  {
    I.clear();
    J.clear();
    n_zero=0;
  }
};

struct CSR_matrix
{
  CSR_pattern _pattern;
  std::vector<double> K;
  CSR_matrix()
  :K(0,0)
  {}
  void clear(bool clearpattern=0)
  {
    K.clear();
    if(clearpattern)
    {
      _pattern.clear();
    }
    else
    {
      K.resize(_pattern.n_zero,0);
    }
  }
  void outputMatlab(std::string mfileName)
  {
    std::ofstream mfile(mfileName.c_str());
    if(!mfile)
    {
      std::cerr<<"WARNING: FILE "<<mfileName<<"NOT OPENED"<<std::endl;
    }
    else
    {
      long int nrow = _pattern.I.size()-1;
      for(long int irow=0; irow<nrow; irow++)
      {
        long int start=_pattern.I[irow];
        long int end=_pattern.I[irow+1];
        for(long int icol=start; icol<end; icol++)
        {
          mfile<<1+irow<<" "<<1+_pattern.J[icol]<<" "<<K[icol]<<std::endl;
        }
      }
      mfile.close();
    }
  }
};


class LaplaceSolver
{

 typedef std::map<long int, double> BCContainerType;
 typedef BCContainerType::iterator BCContainerTypeIterator;
 public:
  LaplaceSolver();
  LaplaceSolver(const Mesh * _mesh);
  LaplaceSolver(const ParameterReader & params, const Mesh * _mesh);
  void initialize(const ParameterReader & params);
  void solve();
  ~LaplaceSolver();
  void setMesh(const Mesh * _mesh);
  // set functions
  inline void setBCValue(long int node, double value){DirichletBC.insert(std::pair<long int, double>(node,value));};
  void setBCValue(std::set<long int> region, double value);
  void setBCValue(BCContainerType BCS);
  inline void set_abs_toll(double toll){ if(toll>0.0){abs_toll=toll;} };
  inline void set_rel_toll(double toll){ if(toll>0.0){rel_toll=toll;} };
  inline void set_max_it(int maxit){ if(maxit>0){itr_max=maxit;} };
  inline void set_Krilov_dim(long int Kdim){ if(Kdim>0){dimKrilovSp=Kdim;} };
  inline void set_verbosity(short int verb) {  verbose=verb; };
  inline std::vector<double> & sol(){return _sol;};
  inline double & sol(size_t iP){return (_sol[iP]);};
  inline const std::vector<double> & sol() const {return _sol;};
  inline const double & sol(size_t iP) const {return _sol[iP];};
  void writeMatrixAndRHS(std::string filename);
  void writeSolution(std::string filename);
  void writeVTKSolution(std::string filename, bool binary=false, double rescaling=1.0);
  void writeElementGradient(std::string filename);
  std::vector<double> ElementTetraGradient(size_t iEl, bool normalize=true) const;
 
 protected:
  bool isLittleEndian();
  void SwapBytes(void *pv, size_t n);
  const Mesh *  _ptrmesh;
  std::vector<double> _sol;   
 private: 
  //functions
  void eval_pattern();
  void evaldphi0();
  void matrixAssembly(bool build_pattern=true);
  std::vector<double> localStiff(size_t iTet, double k=1.0);
  short int RMIndex(short int irow, short int jcol, short int rank=4) const;
   
  //variables
  bool _consistentState;
  double abs_toll;
  double rel_toll;
  int itr_max;
  long int dimKrilovSp;
  short int verbose;
  CSR_matrix _Matrix;
  std::vector<std::vector<double> > dphi0;
  std::vector<double> _RHS;
  BCContainerType DirichletBC;
  

};
#endif
