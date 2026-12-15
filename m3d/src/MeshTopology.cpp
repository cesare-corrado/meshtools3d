//  -*- c++ -*-
//  Topology check of a tetrahedral mesh                     Dec/15/2026
//
//  Developer: Cesare Corrado cesare.corrado@kcl.ac.uk
//==========================================================================

#include "../include/MeshTopology.hpp"
#include "../include/Mesh.hpp"
#include <algorithm>
#include <array>
#include <iostream>

// union-find with path halving; the sets are indices 0..n-1
static size_t findRoot(std::vector<size_t> & parent, size_t i)
{
  while(parent[i]!=i)
  {
    parent[i]=parent[parent[i]];
    i=parent[i];
  }
  return(i);
}

static void unite(std::vector<size_t> & parent, const size_t i, const size_t j)
{
  parent[findRoot(parent,i)]=findRoot(parent,j);
}

static size_t countRoots(std::vector<size_t> & parent, const std::vector<bool> & used)
{
  size_t nb=0;
  for(size_t i=0; i<parent.size(); i++)
  {
    if( used[i] && (findRoot(parent,i)==i) )
    {
      nb++;
    }
  }
  return(nb);
}

MeshTopology::MeshTopology()
:_tetsToRemove(),
_nbPinches(0),
_nbNonManifoldEdges(0),
_nbOpenEdges(0),
_nbSurfaces(0),
_nbSolids(0)
{}

MeshTopology::~MeshTopology()
{}

void MeshTopology::evaluate(const Mesh & mesh)
{
  const std::vector<Tetrahedron> & tets = mesh.Tet();
  const size_t nbTets = tets.size();
  const size_t nbPts  = mesh.Pt().size();

  // faces: three sorted vertices, then the tetrahedron and the local index
  // of the opposite vertex; equal faces are next to each other after sorting
  typedef std::array<size_t,5> FaceType;
  std::vector<FaceType> faces;
  faces.reserve(4*nbTets);
  for(size_t it=0; it<nbTets; it++)
  {
    for(size_t opposite=0; opposite<4; opposite++)
    {
      std::array<size_t,3> v;
      for(size_t k=0, j=0; k<4; k++)
      {
        if(k!=opposite)
        {
          v[j++]=tets[it].vertex[k];
        }
      }
      std::sort(v.begin(),v.end());
      faces.push_back(FaceType{{v[0],v[1],v[2],it,opposite}});
    }
  }
  std::sort(faces.begin(),faces.end());

  // groups: one set per (tetrahedron, local vertex), merged across inner faces;
  // solids: one set per tetrahedron
  std::vector<size_t> group(4*nbTets);
  std::vector<size_t> solid(nbTets);
  for(size_t i=0; i<group.size(); i++)
  {
    group[i]=i;
  }
  for(size_t i=0; i<nbTets; i++)
  {
    solid[i]=i;
  }
  std::vector<std::array<size_t,3> > boundary;
  for(size_t i=0; i<faces.size(); )
  {
    size_t j=i+1;
    while( (j<faces.size()) && std::equal(faces[i].begin(),faces[i].begin()+3,faces[j].begin()) )
    {
      j++;
    }
    if(j-i==1)
    {
      boundary.push_back(std::array<size_t,3>{{faces[i][0],faces[i][1],faces[i][2]}});
    }
    else
    {
      // a face is shared by two tetrahedra in a valid mesh; link them all
      for(size_t k=i+1; k<j; k++)
      {
        const size_t t0=faces[i][3];
        const size_t t1=faces[k][3];
        unite(solid,t0,t1);
        for(size_t a=0; a<3; a++)
        {
          const size_t v=faces[i][a];
          size_t l0=0;
          size_t l1=0;
          for(size_t l=0; l<4; l++)
          {
            if(tets[t0].vertex[l]==v)
            {
              l0=l;
            }
            if(tets[t1].vertex[l]==v)
            {
              l1=l;
            }
          }
          unite(group,4*t0+l0,4*t1+l1);
        }
      }
    }
    i=j;
  }

  // pinch vertices: more than one group around the vertex
  std::vector<size_t> firstGroup(nbPts,group.size());
  std::vector<bool> pinched(nbPts,false);
  for(size_t i=0; i<group.size(); i++)
  {
    const size_t v=tets[i/4].vertex[i%4];
    const size_t root=findRoot(group,i);
    if(firstGroup[v]==group.size())
    {
      firstGroup[v]=root;
    }
    else if(firstGroup[v]!=root)
    {
      pinched[v]=true;
    }
  }
  _nbPinches=static_cast<size_t>(std::count(pinched.begin(),pinched.end(),true));

  // around each pinch vertex: keep the group with most tetrahedra, remove the others
  // (vertex, group, tetrahedron), sorted so that each group is one run
  _tetsToRemove.clear();
  std::vector<std::array<size_t,3> > around;
  for(size_t i=0; i<group.size(); i++)
  {
    const size_t v=tets[i/4].vertex[i%4];
    if(pinched[v])
    {
      around.push_back(std::array<size_t,3>{{v,findRoot(group,i),i/4}});
    }
  }
  std::sort(around.begin(),around.end());
  for(size_t i=0; i<around.size(); )
  {
    // [i,j): one vertex; find its largest group
    size_t j=i;
    size_t bestFirst=i;
    size_t bestSize=0;
    while( (j<around.size()) && (around[j][0]==around[i][0]) )
    {
      size_t k=j;
      while( (k<around.size()) && (around[k][0]==around[j][0]) && (around[k][1]==around[j][1]) )
      {
        k++;
      }
      if(k-j>bestSize)
      {
        bestSize=k-j;
        bestFirst=j;
      }
      j=k;
    }
    for(size_t k=i; k<j; k++)
    {
      if(around[k][1]!=around[bestFirst][1])
      {
        _tetsToRemove.push_back(around[k][2]);
      }
    }
    i=j;
  }
  std::sort(_tetsToRemove.begin(),_tetsToRemove.end());
  _tetsToRemove.erase(std::unique(_tetsToRemove.begin(),_tetsToRemove.end()),_tetsToRemove.end());
  _nbSolids=countRoots(solid,std::vector<bool>(nbTets,true));

  // boundary edges and surfaces (vertex-connected)
  std::vector<std::array<size_t,2> > edges;
  edges.reserve(3*boundary.size());
  std::vector<size_t> surface(nbPts);
  std::vector<bool> onSurface(nbPts,false);
  for(size_t i=0; i<nbPts; i++)
  {
    surface[i]=i;
  }
  for(size_t i=0; i<boundary.size(); i++)
  {
    const std::array<size_t,3> & f=boundary[i];
    edges.push_back(std::array<size_t,2>{{f[0],f[1]}});
    edges.push_back(std::array<size_t,2>{{f[0],f[2]}});
    edges.push_back(std::array<size_t,2>{{f[1],f[2]}});
    for(size_t a=0; a<3; a++)
    {
      onSurface[f[a]]=true;
    }
    unite(surface,f[0],f[1]);
    unite(surface,f[0],f[2]);
  }
  std::sort(edges.begin(),edges.end());
  _nbOpenEdges=0;
  _nbNonManifoldEdges=0;
  for(size_t i=0; i<edges.size(); )
  {
    size_t j=i+1;
    while( (j<edges.size()) && (edges[j]==edges[i]) )
    {
      j++;
    }
    if(j-i==1)
    {
      _nbOpenEdges++;
    }
    else if(j-i>2)
    {
      _nbNonManifoldEdges++;
    }
    i=j;
  }
  _nbSurfaces=countRoots(surface,onSurface);
}

void MeshTopology::print() const
{
  std::cout<<"Mesh topology: "<<_nbSolids<<" solid(s), "<<_nbSurfaces<<" closed surface(s), "
           <<_nbPinches<<" pinch vertices, "<<_nbNonManifoldEdges<<" non-manifold edges, "
           <<_nbOpenEdges<<" open edges"<<std::endl;
  if(!clean())
  {
    std::cout<<"WARNING: the mesh has topological defects (pinches or non-manifold or open edges);"
             <<" meshing/fix_pinches=1, or meshing again, can remove them"<<std::endl;
  }
}
