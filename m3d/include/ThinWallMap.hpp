//  -*- c++ -*-
//  Map of the thin walls of a segmentation                  Dec/14/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#ifndef THINWALLMAP_HPP
#define THINWALLMAP_HPP

#include <cstddef>
#include <vector>

/*!
  ThinWallMap finds where the wall of a segmentation is thinner than a given
  thickness T. A voxel is thin when no ball of diameter T that contains it fits
  inside the wall (morphological opening):
   1. keep the voxels at least T/2 away from the background (ball centres);
   2. the voxels of the wall farther than T/2 from these centres are thin;
   3. the thin zone is extended by a margin, so that the elements on its border
      and the points on the surface are included.
  The distances are exact Euclidean distances (P. F. Felzenszwalb and D. P.
  Huttenlocher, Distance Transforms of Sampled Functions, Theory of Computing 8,
  2012). They are computed between voxel centres, so the thickness is accurate
  to about one voxel; the error is on the safe side (a wall slightly thicker
  than T can be found thin, not the opposite).
  Sharp convex corners of the segmentation are also found thin.
*/
class ThinWallMap
{
  public:
    ThinWallMap();
    ~ThinWallMap();

    /*!
      isWall: one value per voxel, x index runs fastest, then y, then z.
      shape, voxelSize: number and size of the voxels along x, y, z.
      firstCentre: coordinates of the centre of the voxel (0,0,0).
    */
    void build(const std::vector<bool> & isWall, const std::vector<size_t> & shape,
               const std::vector<double> & voxelSize, const std::vector<double> & firstCentre,
               const double thickness, const double margin);
    bool isThin(const double x, const double y, const double z) const;
    inline bool empty() const {return(_isThin.empty());};
    /// part of the wall voxels that is thin, margin not included (0 to 1)
    inline double thinFraction() const {return(_thinFraction);};

  private:
    void squaredDistance(std::vector<float> & dist) const;
    void squaredDistanceLine(std::vector<double> & line, const double step) const;
    // the map covers only the box that contains the wall
    std::vector<size_t> _shape;
    std::vector<double> _voxelSize;
    std::vector<double> _firstCentre;
    std::vector<bool>   _isThin;
    double _thinFraction;
};

#endif
