//  -*- c++ -*-
//  Initial points in each region of a labeled image          Dec/15/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#ifndef REGIONINITIALPOINTS_HPP
#define REGIONINITIALPOINTS_HPP

#include <CGAL/Image_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <utility>
#include <vector>

/*!
  Initial points generator for make_mesh_3 (model of InitialPointsGenerator_3)
  on a labeled image with 8-bit labels.

  CGAL's default generator shoots segments from the centre of a large sphere:
  a region that the segments miss gets no points, and can be missing from the
  mesh (e.g. a bent pipe). CGAL's Construct_initial_points_labeled_image puts
  points in every 6-connected region, also in single voxels.

  This generator:
   1. finds the 6-connected regions with the same non-zero label;
   2. skips the regions with fewer than minVoxels voxels;
   3. from a few voxels of each region (chosen at random, fixed seed), shoots
      segments along the 6 axis directions to the faces of the region's box
      (enlarged by one voxel): the segments are short and start inside the
      region, so each one crosses its surface;
   4. puts the first crossing found on each segment, if not too close to a
      point already put.
  The points are repeatable: same image, same points.
*/
template<class C3T3, class MeshDomain>
class RegionInitialPoints
{
  public:
    RegionInitialPoints(const CGAL::Image_3 & image, const MeshDomain & domain,
                        const size_t minVoxels, const int nbStarts)
    :_image(&image),
    _domain(&domain),
    _minVoxels(minVoxels),
    _nbStarts(nbStarts)
    {}

    // n (requested points per region) is not used: the number of points
    // comes from nbStarts (at most 6 points per start)
    template<class OutputIterator>
    OutputIterator operator()(OutputIterator pts, const int n = 20) const
    {
      (void)n;
      typedef typename MeshDomain::Point_3        Point_3;
      typedef typename MeshDomain::Index          Index;
      typedef typename C3T3::Triangulation        Tr;
      typedef typename Tr::Weighted_point         Weighted_point;
      typedef typename Tr::Segment                Segment_3;
      typedef typename MeshDomain::Intersection   Intersection;

      if( (_image->image()->wdim!=1) || (_image->image()->wordKind!=CGAL::WK_FIXED) )
      {
        std::cerr<<"RegionInitialPoints: ERROR: the labels must be 8-bit integers"<<std::endl;
        exit(1);
      }
      const size_t nx = _image->xdim();
      const size_t ny = _image->ydim();
      const size_t nz = _image->zdim();
      const size_t nxy = nx*ny;
      const unsigned char * const label = static_cast<const unsigned char *>(_image->data());
      const double v[3] = {_image->vx(), _image->vy(), _image->vz()};
      const double t[3] = {_image->tx(), _image->ty(), _image->tz()};
      const double minSpacing = 0.5*std::min(v[0], std::min(v[1], v[2]));
      const typename MeshDomain::Construct_intersection intersection = _domain->construct_intersection_object();

      std::vector<bool> visited(nxy*nz, false);
      std::vector<size_t> queue;
      std::mt19937 random(0);
      size_t nbRegions = 0;
      size_t nbSkipped = 0;
      size_t nbPoints  = 0;
      for(size_t first=0; first<visited.size(); first++)
      {
        if( visited[first] || (label[first]==0) )
        {
          continue;
        }
        // breadth-first search of the region; starts chosen by reservoir sampling
        const unsigned char regionLabel = label[first];
        size_t lo[3] = {nx, ny, nz};
        size_t hi[3] = {0, 0, 0};
        std::vector<size_t> starts;
        size_t count = 0;
        queue.clear();
        queue.push_back(first);
        visited[first] = true;
        for(size_t q=0; q<queue.size(); q++)
        {
          const size_t iv = queue[q];
          const size_t ijk[3] = {iv%nx, (iv/nx)%ny, iv/nxy};
          for(int a=0; a<3; a++)
          {
            lo[a] = std::min(lo[a], ijk[a]);
            hi[a] = std::max(hi[a], ijk[a]);
          }
          count++;
          if(starts.size()<static_cast<size_t>(_nbStarts))
          {
            starts.push_back(iv);
          }
          else
          {
            const size_t r = std::uniform_int_distribution<size_t>(0, count-1)(random);
            if(r<starts.size())
            {
              starts[r] = iv;
            }
          }
          const size_t steps[3] = {1, nx, nxy};
          for(int a=0; a<3; a++)
          {
            if(ijk[a]>0)
            {
              visitNeighbour(iv-steps[a], regionLabel, label, visited, queue);
            }
            const size_t size = ( (a==0) ? nx : ((a==1) ? ny : nz) );
            if(ijk[a]+1<size)
            {
              visitNeighbour(iv+steps[a], regionLabel, label, visited, queue);
            }
          }
        }
        nbRegions++;
        if(count<_minVoxels)
        {
          nbSkipped++;
          continue;
        }

        // segments from each start to the faces of the enlarged box
        std::vector<Point_3> put;
        for(size_t is=0; is<starts.size(); is++)
        {
          const size_t iv = starts[is];
          const size_t ijk[3] = {iv%nx, (iv/nx)%ny, iv/nxy};
          double centre[3];
          for(int a=0; a<3; a++)
          {
            centre[a] = static_cast<double>(ijk[a])*v[a]+t[a];
          }
          const Point_3 source(centre[0], centre[1], centre[2]);
          for(int a=0; a<3; a++)
          {
            for(int side=0; side<2; side++)
            {
              double end[3] = {centre[0], centre[1], centre[2]};
              end[a] = ( (side==0) ? (static_cast<double>(lo[a])-1.0)*v[a]+t[a]
                                   : (static_cast<double>(hi[a])+1.0)*v[a]+t[a] );
              const Intersection hit = intersection(Segment_3(source, Point_3(end[0], end[1], end[2])));
              if(std::get<2>(hit)==0)
              {
                continue;
              }
              const Point_3 & p = std::get<0>(hit);
              bool tooClose = false;
              for(size_t k=0; (k<put.size()) && !tooClose; k++)
              {
                tooClose = ( CGAL::squared_distance(p, put[k]) < minSpacing*minSpacing );
              }
              if(tooClose)
              {
                continue;
              }
              put.push_back(p);
              const Index index = std::get<1>(hit);
              *pts++ = std::make_pair(Weighted_point(p), index);
              nbPoints++;
            }
          }
        }
      }
      std::cout<<"Initial points: "<<nbRegions<<" regions, "<<nbSkipped<<" skipped (fewer than "
               <<_minVoxels<<" voxels), "<<nbPoints<<" points"<<std::endl;
      return(pts);
    }

  private:
    static void visitNeighbour(const size_t iv, const unsigned char regionLabel, const unsigned char * const label,
                               std::vector<bool> & visited, std::vector<size_t> & queue)
    {
      if( !visited[iv] && (label[iv]==regionLabel) )
      {
        visited[iv] = true;
        queue.push_back(iv);
      }
    }

    const CGAL::Image_3 * _image;   // observed, not owned
    const MeshDomain *    _domain;  // observed, not owned
    size_t _minVoxels;
    int    _nbStarts;
};

#endif
