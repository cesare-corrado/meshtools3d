//  -*- c++ -*-
//  Topology check of a tetrahedral mesh                     Dec/15/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#ifndef MESHTOPOLOGY_HPP
#define MESHTOPOLOGY_HPP

#include <cstddef>
#include <utility>
#include <vector>

class Mesh;

/*!
  MeshTopology finds topological defects of the solid made of the tetrahedra
  whose label is in a given list (all the tetrahedra if the list is empty);
  the labels inside the solid are not used:
   - pinch vertices: the tetrahedra around a vertex make more than one group
     connected through faces (the solid touches itself at a point or an edge);
   - non-manifold edges: more than two boundary triangles on one edge;
   - open edges: one boundary triangle only on an edge (a gap in the surface);
   - the number of separate closed surfaces and of face-connected solids.
  CGAL can make such defects, more often with parallel meshing. A hole in a
  thin wall is not a defect here: it only changes the number of surfaces,
  which the user must compare with the segmentation.
  Example: with the solid labels of a heart only (blood pools left out), a
  pinch is also where the myocardium touches itself with blood pool around.
*/
class MeshTopology
{
  public:
    MeshTopology();
    ~MeshTopology();
    void evaluate(const Mesh & mesh, const std::vector<int> & tags);
    /// true if there are no pinches, non-manifold edges or open edges
    inline bool clean() const {return( (_nbPinches==0) && (_nbNonManifoldEdges==0) && (_nbOpenEdges==0) );};
    inline size_t nbPinches() const {return(_nbPinches);};
    inline size_t nbNonManifoldEdges() const {return(_nbNonManifoldEdges);};
    inline size_t nbOpenEdges() const {return(_nbOpenEdges);};
    inline size_t nbSurfaces() const {return(_nbSurfaces);};
    inline size_t nbSolids() const {return(_nbSolids);};
    /*!
      Euler characteristic chi = V - E + F of each closed surface, largest
      surface (most triangles) first. For a surface without defects the genus
      is (2 - chi)/2: 0 for a sphere, 1 for a torus (one tunnel).
    */
    inline const std::vector<long> & surfaceEuler() const {return(_surfaceEuler);};
    /// largest genus of the surfaces, -1 if there is no surface
    long maxGenus() const;
    /*!
      Changes that open the pinches: at each pinch vertex, all the groups of
      tetrahedra but the largest one. Each pair is (index in mesh.Tet(), new
      label): a group that touches tetrahedra not in the solid (e.g. blood
      pool) gets their most common label; a group on the outer surface is
      removed (new label 0). The changes can make new pinches: evaluate again
      and repeat.
    */
    inline const std::vector<std::pair<size_t,int> > & tetsToChange() const {return(_tetsToChange);};
    void print() const;
  private:
    std::vector<std::pair<size_t,int> > _tetsToChange;
    size_t _nbPinches;
    size_t _nbNonManifoldEdges;
    size_t _nbOpenEdges;
    size_t _nbSurfaces;
    size_t _nbSolids;
    std::vector<long> _surfaceEuler;
};

#endif
