#ifndef MESHQUALITY_HPP
#define MESHQUALITY_HPP

#include <iostream>
#include <string>
#include <cmath>
#include <cfloat>
#include <CGAL/Mesh_3/dihedral_angle_3.h>

/*!
  Dihedral-angle quality of the tetrahedra in a CGAL mesh complex (C3T3).
  Slivers (nearly flat tetrahedra) have a small minimum dihedral angle; this
  is the measure that the CGAL perturb and exude optimisers improve, and the
  unit (degrees) of their sliver_bound parameter.
  Header-only template: it works for both triangulation types of meshtools3d.
*/
template<class C3T3>
class MeshQuality
{
  public:
    MeshQuality()
    :_nbTets(0),
    _minAngle(0.0),
    _maxAngle(0.0),
    _below5(0),
    _below10(0),
    _below15(0)
    {}
    ~MeshQuality() {}

    // evaluates the six dihedral angles of every tetrahedron in the complex
    void evaluate(const C3T3 & c3t3)
    {
      typedef typename C3T3::Triangulation::Geom_traits::Point_3 PointType;
      _nbTets=0;
      _minAngle=DBL_MAX;
      _maxAngle=0.0;
      _below5=0;
      _below10=0;
      _below15=0;
      // the six edges (a,b) of a tetrahedron and the two opposite vertices (c,d)
      static const int edges[6][4] = { {0,1,2,3}, {0,2,1,3}, {0,3,1,2},
                                       {1,2,0,3}, {1,3,0,2}, {2,3,0,1} };
      for(typename C3T3::Cells_in_complex_iterator itc = c3t3.cells_in_complex_begin();
          itc != c3t3.cells_in_complex_end(); ++itc)
      {
        PointType p[4];
        for(int iv=0; iv<4; iv++)
        {
          // the vertex point may be weighted: keep only its position
          p[iv]=PointType(itc->vertex(iv)->point().x(),
                          itc->vertex(iv)->point().y(),
                          itc->vertex(iv)->point().z());
        }
        double tetMin=DBL_MAX;
        double tetMax=0.0;
        for(int ie=0; ie<6; ie++)
        {
          // CGAL returns a signed angle: the quality uses its magnitude
          const double angle = std::fabs(CGAL::to_double(
              CGAL::Mesh_3::dihedral_angle(p[edges[ie][0]], p[edges[ie][1]],
                                           p[edges[ie][2]], p[edges[ie][3]])));
          if(angle<tetMin)
          {
            tetMin=angle;
          }
          if(angle>tetMax)
          {
            tetMax=angle;
          }
        }
        if(tetMin<_minAngle)
        {
          _minAngle=tetMin;
        }
        if(tetMax>_maxAngle)
        {
          _maxAngle=tetMax;
        }
        if(tetMin<5.0)
        {
          _below5++;
        }
        if(tetMin<10.0)
        {
          _below10++;
        }
        if(tetMin<15.0)
        {
          _below15++;
        }
        _nbTets++;
      }
      if(_nbTets==0)
      {
        _minAngle=0.0;
      }
    }

    void print(const std::string & stage, std::ostream & os) const
    {
      os<<"[QUALITY] after "<<stage<<": tets "<<_nbTets
        <<", min dihedral "<<_minAngle<<" deg, max dihedral "<<_maxAngle<<" deg"
        <<", tets with min angle <5 deg: "<<_below5
        <<", <10 deg: "<<_below10<<", <15 deg: "<<_below15<<std::endl;
    }

    inline size_t nbTets() const {return(_nbTets);};
    inline double minAngle() const {return(_minAngle);};
    inline double maxAngle() const {return(_maxAngle);};
    inline size_t below5() const {return(_below5);};
    inline size_t below10() const {return(_below10);};
    inline size_t below15() const {return(_below15);};

  private:
    size_t _nbTets;
    double _minAngle;
    double _maxAngle;
    size_t _below5;
    size_t _below10;
    size_t _below15;
};

#endif
