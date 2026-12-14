//  -*- c++ -*-
//  CGAL sizing field: smaller elements where the wall is thin   Dec/14/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#ifndef THINWALLSIZINGFIELD_HPP
#define THINWALLSIZINGFIELD_HPP

#include "ThinWallMap.hpp"

/*!
  Sizing field for the facet and cell criteria of CGAL Mesh_3 (model of the
  concept MeshDomainField_3): thinSize where the wall is thin, normalSize
  elsewhere. It only observes the map, which must live as long as the criteria.
*/
template<class Triangulation>
class ThinWallSizingField
{
  public:
    typedef typename Triangulation::Geom_traits             GeomTraits;
    typedef typename GeomTraits::FT                         FT;
    typedef typename GeomTraits::Point_3                    Point_3;
    typedef typename Triangulation::Vertex::Index           Index;

    ThinWallSizingField(const ThinWallMap & thinWalls, const double normalSize, const double thinSize)
    :_thinWalls(&thinWalls),
    _normalSize(normalSize),
    _thinSize(thinSize)
    {}

    FT operator()(const Point_3 & p, const int, const Index &) const
    {
      return( _thinWalls->isThin(CGAL::to_double(p.x()),CGAL::to_double(p.y()),CGAL::to_double(p.z())) ?
              _thinSize : _normalSize );
    }

  private:
    const ThinWallMap * _thinWalls;
    FT _normalSize;
    FT _thinSize;
};

#endif
