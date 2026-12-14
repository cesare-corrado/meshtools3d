//  -*- c++ -*-
//  Map of the thin walls of a segmentation                  Dec/14/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#include "../include/ThinWallMap.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

// squared distance of the voxels that have not reached any target yet
static const float farAway = 1.0e20f;

ThinWallMap::ThinWallMap()
:_shape(3,0),
_voxelSize(3,0.0),
_firstCentre(3,0.0),
_isThin(),
_thinFraction(0.0)
{}

ThinWallMap::~ThinWallMap()
{}

void ThinWallMap::build(const std::vector<bool> & isWall, const std::vector<size_t> & shape,
                        const std::vector<double> & voxelSize, const std::vector<double> & firstCentre,
                        const double thickness, const double margin)
{
  if( (shape.size()!=3) || (voxelSize.size()!=3) || (firstCentre.size()!=3) ||
      (isWall.size()!=shape[0]*shape[1]*shape[2]) )
  {
    std::cerr<<"ThinWallMap: ERROR: wrong size of the input"<<std::endl;
    exit(1);
  }
  _isThin.clear();
  _thinFraction=0.0;

  // box that contains the wall
  std::vector<size_t> first(shape);
  std::vector<size_t> last(3,0);
  size_t nbWall=0;
  for(size_t iz=0, iv=0; iz<shape[2]; iz++)
  {
    for(size_t iy=0; iy<shape[1]; iy++)
    {
      for(size_t ix=0; ix<shape[0]; ix++, iv++)
      {
        if(isWall[iv])
        {
          const size_t index[3]={ix,iy,iz};
          for(int j=0; j<3; j++)
          {
            first[j]=std::min(first[j],index[j]);
            last[j]=std::max(last[j],index[j]);
          }
          nbWall++;
        }
      }
    }
  }
  if(nbWall==0)
  {
    return;
  }

  // One more layer of voxels on each side: the outside of the image is
  // background, so a wall cut by the image border is measured correctly
  _voxelSize=voxelSize;
  for(int j=0; j<3; j++)
  {
    _shape[j]=last[j]-first[j]+3;
    _firstCentre[j]=firstCentre[j]+(static_cast<double>(first[j])-1.0)*voxelSize[j];
  }
  const size_t nbVoxels=_shape[0]*_shape[1]*_shape[2];
  std::vector<bool> wall(nbVoxels,false);
  for(size_t iz=first[2]; iz<=last[2]; iz++)
  {
    for(size_t iy=first[1]; iy<=last[1]; iy++)
    {
      size_t from=first[0]+shape[0]*(iy+shape[1]*iz);
      size_t to=1+_shape[0]*((iy-first[1]+1)+_shape[1]*(iz-first[2]+1));
      for(size_t ix=first[0]; ix<=last[0]; ix++, from++, to++)
      {
        wall[to]=isWall[from];
      }
    }
  }

  // 1. distance from the background; the wall starts half a voxel before the
  // centre of the first background voxel
  std::vector<float> dist(nbVoxels);
  for(size_t iv=0; iv<nbVoxels; iv++)
  {
    dist[iv]=(wall[iv] ? farAway : 0.0f);
  }
  squaredDistance(dist);
  const double halfVoxel=0.5*(*std::max_element(_voxelSize.begin(),_voxelSize.end()));
  // the tolerance avoids that rounding changes the result for exact multiples of the voxel
  const double tolerance=1.0e-3*halfVoxel;
  const double centreDistance=0.5*thickness+halfVoxel-tolerance;
  for(size_t iv=0; iv<nbVoxels; iv++)
  {
    dist[iv]=( (dist[iv]>=centreDistance*centreDistance) ? 0.0f : farAway);
  }

  // 2. distance from the ball centres
  squaredDistance(dist);
  // One voxel more than the radius: the surface of a voxel image has steps, and
  // without it the steps of a thick curved wall would be found thin
  const double ballRadius=0.5*thickness+2.0*halfVoxel+tolerance;
  size_t nbThin=0;
  for(size_t iv=0; iv<nbVoxels; iv++)
  {
    const bool thin=( wall[iv] && (dist[iv]>ballRadius*ballRadius) );
    dist[iv]=(thin ? 0.0f : farAway);
    if(thin)
    {
      nbThin++;
    }
  }
  _thinFraction=static_cast<double>(nbThin)/static_cast<double>(nbWall);

  // 3. margin
  squaredDistance(dist);
  _isThin.resize(nbVoxels,false);
  for(size_t iv=0; iv<nbVoxels; iv++)
  {
    _isThin[iv]=(dist[iv]<=margin*margin);
  }
}

bool ThinWallMap::isThin(const double x, const double y, const double z) const
{
  if(empty())
  {
    return(false);
  }
  const double coord[3]={x,y,z};
  size_t index[3]={0,0,0};
  for(int j=0; j<3; j++)
  {
    const double position=std::floor((coord[j]-_firstCentre[j])/_voxelSize[j]+0.5);
    if( (position<0.0) || (position>=static_cast<double>(_shape[j])) )
    {
      return(false);
    }
    index[j]=static_cast<size_t>(position);
  }
  return(_isThin[index[0]+_shape[0]*(index[1]+_shape[1]*index[2])]);
}

void ThinWallMap::squaredDistance(std::vector<float> & dist) const
{
  /* Input: 0 on the target voxels, farAway elsewhere.
     Output: squared distance from the nearest target voxel.
     The squared distance is separable: one pass of lines for each axis. */
  const size_t stride[3]={1,_shape[0],_shape[0]*_shape[1]};
  for(int axis=0; axis<3; axis++)
  {
    const int axis1=(axis+1)%3;
    const int axis2=(axis+2)%3;
    std::vector<double> line(_shape[axis],0.0);
    for(size_t i2=0; i2<_shape[axis2]; i2++)
    {
      for(size_t i1=0; i1<_shape[axis1]; i1++)
      {
        const size_t start=i1*stride[axis1]+i2*stride[axis2];
        for(size_t i=0; i<line.size(); i++)
        {
          line[i]=dist[start+i*stride[axis]];
        }
        squaredDistanceLine(line,_voxelSize[axis]);
        for(size_t i=0; i<line.size(); i++)
        {
          dist[start+i*stride[axis]]=static_cast<float>(line[i]);
        }
      }
    }
  }
}

void ThinWallMap::squaredDistanceLine(std::vector<double> & line, const double step) const
{
  /* line[i] = min over j of ( line[j] + (step*(i-j))^2 ): lower envelope of the
     parabolas with vertex in j (Felzenszwalb and Huttenlocher, section 2) */
  const size_t n=line.size();
  std::vector<size_t> vertex;      // parabolas of the envelope
  std::vector<double> height;      // their values line[j]
  std::vector<double> validFrom;   // where each one starts to be the lowest
  for(size_t j=0; j<n; j++)
  {
    if(line[j]>=farAway)
    {
      continue;
    }
    double start=-1.0;
    while(!vertex.empty())
    {
      const double a=static_cast<double>(vertex.back());
      const double b=static_cast<double>(j);
      start=0.5*( (line[j]-height.back())/(step*step*(b-a)) + a + b );
      if(start>validFrom.back())
      {
        break;
      }
      vertex.pop_back();
      height.pop_back();
      validFrom.pop_back();
      start=-1.0;
    }
    vertex.push_back(j);
    height.push_back(line[j]);
    validFrom.push_back(start);
  }
  if(vertex.empty())
  {
    return;
  }
  size_t k=0;
  for(size_t i=0; i<n; i++)
  {
    while( (k+1<vertex.size()) && (validFrom[k+1]<=static_cast<double>(i)) )
    {
      k++;
    }
    const double delta=step*(static_cast<double>(i)-static_cast<double>(vertex[k]));
    line[i]=height[k]+delta*delta;
  }
}
