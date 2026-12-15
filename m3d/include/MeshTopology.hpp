//  -*- c++ -*-
//  Topology check of a tetrahedral mesh                     Dec/15/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#ifndef MESHTOPOLOGY_HPP
#define MESHTOPOLOGY_HPP

#include <cstddef>
#include <vector>

class Mesh;

/*!
  MeshTopology finds topological defects of the tetrahedral mesh as a whole
  (the region labels are not used):
   - pinch vertices: the tetrahedra around a vertex make more than one group
     connected through faces (the solid touches itself at a point or an edge);
   - non-manifold edges: more than two boundary triangles on one edge;
   - open edges: one boundary triangle only on an edge (a gap in the surface);
   - the number of separate closed surfaces and of face-connected solids.
  CGAL can make such defects, more often with parallel meshing. A hole in a
  thin wall is not a defect here: it only changes the number of surfaces,
  which the user must compare with the segmentation.
*/
class MeshTopology
{
  public:
    MeshTopology();
    ~MeshTopology();
    void evaluate(const Mesh & mesh);
    /// true if there are no pinches, non-manifold edges or open edges
    inline bool clean() const {return( (_nbPinches==0) && (_nbNonManifoldEdges==0) && (_nbOpenEdges==0) );};
    inline size_t nbPinches() const {return(_nbPinches);};
    inline size_t nbNonManifoldEdges() const {return(_nbNonManifoldEdges);};
    inline size_t nbOpenEdges() const {return(_nbOpenEdges);};
    inline size_t nbSurfaces() const {return(_nbSurfaces);};
    inline size_t nbSolids() const {return(_nbSolids);};
    /*!
      Tetrahedra (indices in mesh.Tet()) to remove to open the pinches: at each
      pinch vertex all groups but the largest one. Removing them can make new
      pinches: evaluate again and repeat.
    */
    inline const std::vector<size_t> & tetsToRemove() const {return(_tetsToRemove);};
    void print() const;
  private:
    std::vector<size_t> _tetsToRemove;
    size_t _nbPinches;
    size_t _nbNonManifoldEdges;
    size_t _nbOpenEdges;
    size_t _nbSurfaces;
    size_t _nbSolids;
};

#endif
