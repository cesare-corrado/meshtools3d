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

// most common value, 0 if there is none
static int mostCommon(std::vector<int> values)
{
  std::sort(values.begin(),values.end());
  int best=0;
  size_t bestCount=0;
  for(size_t i=0; i<values.size(); )
  {
    size_t j=i;
    while( (j<values.size()) && (values[j]==values[i]) )
    {
      j++;
    }
    if(j-i>bestCount)
    {
      bestCount=j-i;
      best=values[i];
    }
    i=j;
  }
  return(best);
}

MeshTopology::MeshTopology()
:_tetsToChange(),
_nbPinches(0),
_nbNonManifoldEdges(0),
_nbOpenEdges(0),
_nbSurfaces(0),
_nbSolids(0),
_surfaceEuler()
{}

MeshTopology::~MeshTopology()
{}

void MeshTopology::evaluate(const Mesh & mesh, const std::vector<int> & tags)
{
  const std::vector<Tetrahedron> & tets = mesh.Tet();
  const size_t nbTets = tets.size();
  const size_t nbPts  = mesh.Pt().size();

  // the solid: tetrahedra with a label in tags (all if tags is empty)
  std::vector<bool> inSolid(nbTets,true);
  if(!tags.empty())
  {
    for(size_t it=0; it<nbTets; it++)
    {
      inSolid[it]=( std::find(tags.begin(),tags.end(),tets[it].regionLabel)!=tags.end() );
    }
  }
  // labels of the tetrahedra out of the solid next to each tetrahedron of it
  std::vector<std::vector<int> > outsideLabels(nbTets);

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
    // [i,j): the tetrahedra on one face, split in solid and not solid
    std::vector<size_t> solidTets;
    std::vector<size_t> otherTets;
    for(size_t k=i; k<j; k++)
    {
      if(inSolid[faces[k][3]])
      {
        solidTets.push_back(faces[k][3]);
      }
      else
      {
        otherTets.push_back(faces[k][3]);
      }
    }
    if(solidTets.size()==1)
    {
      boundary.push_back(std::array<size_t,3>{{faces[i][0],faces[i][1],faces[i][2]}});
      for(size_t k=0; k<otherTets.size(); k++)
      {
        outsideLabels[solidTets[0]].push_back(tets[otherTets[k]].regionLabel);
      }
    }
    else if(solidTets.size()>1)
    {
      // a face is shared by two tetrahedra in a valid mesh; link them all
      for(size_t k=1; k<solidTets.size(); k++)
      {
        const size_t t0=solidTets[0];
        const size_t t1=solidTets[k];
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
    if(!inSolid[i/4])
    {
      continue;
    }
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
  _tetsToChange.clear();
  std::vector<std::array<size_t,3> > around;
  for(size_t i=0; i<group.size(); i++)
  {
    const size_t v=tets[i/4].vertex[i%4];
    if(inSolid[i/4] && pinched[v])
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
    // each other group [g,k): new label from the tetrahedra next to it
    for(size_t g=i; g<j; )
    {
      size_t k=g;
      while( (k<j) && (around[k][1]==around[g][1]) )
      {
        k++;
      }
      if(around[g][1]!=around[bestFirst][1])
      {
        std::vector<int> labels;
        for(size_t m=g; m<k; m++)
        {
          const std::vector<int> & next=outsideLabels[around[m][2]];
          labels.insert(labels.end(),next.begin(),next.end());
        }
        const int newLabel=mostCommon(labels);
        for(size_t m=g; m<k; m++)
        {
          _tetsToChange.push_back(std::make_pair(around[m][2],newLabel));
        }
      }
      g=k;
    }
    i=j;
  }
  // a tetrahedron in two groups: changed once
  std::sort(_tetsToChange.begin(),_tetsToChange.end());
  std::vector<std::pair<size_t,int> > unique;
  for(size_t i=0; i<_tetsToChange.size(); i++)
  {
    if( unique.empty() || (unique.back().first!=_tetsToChange[i].first) )
    {
      unique.push_back(_tetsToChange[i]);
    }
  }
  _tetsToChange.swap(unique);
  _nbSolids=countRoots(solid,inSolid);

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

  // Euler characteristic of each surface: V - E + F, from the root of its vertices
  // (vertex, edge and triangle count per root), largest surface first
  std::vector<std::array<long,3> > count(nbPts,std::array<long,3>{{0,0,0}});
  for(size_t v=0; v<nbPts; v++)
  {
    if(onSurface[v])
    {
      count[findRoot(surface,v)][0]++;
    }
  }
  for(size_t i=0; i<edges.size(); i++)
  {
    if( (i==0) || (edges[i]!=edges[i-1]) )
    {
      count[findRoot(surface,edges[i][0])][1]++;
    }
  }
  for(size_t i=0; i<boundary.size(); i++)
  {
    count[findRoot(surface,boundary[i][0])][2]++;
  }
  std::vector<std::pair<long,long> > sizeAndEuler;
  for(size_t v=0; v<nbPts; v++)
  {
    if( onSurface[v] && (findRoot(surface,v)==v) )
    {
      sizeAndEuler.push_back(std::make_pair(-count[v][2],count[v][0]-count[v][1]+count[v][2]));
    }
  }
  std::sort(sizeAndEuler.begin(),sizeAndEuler.end());
  _surfaceEuler.clear();
  for(size_t i=0; i<sizeAndEuler.size(); i++)
  {
    _surfaceEuler.push_back(sizeAndEuler[i].second);
  }
}

long MeshTopology::maxGenus() const
{
  long genus=-1;
  for(size_t i=0; i<_surfaceEuler.size(); i++)
  {
    // an odd chi (a surface with defects) is rounded up
    genus=std::max(genus,(2-_surfaceEuler[i]+1)/2);
  }
  return(genus);
}

void MeshTopology::print() const
{
  std::cout<<"Mesh topology: "<<_nbSolids<<" solid(s), "<<_nbSurfaces<<" closed surface(s), "
           <<_nbPinches<<" pinch vertices, "<<_nbNonManifoldEdges<<" non-manifold edges, "
           <<_nbOpenEdges<<" open edges"<<std::endl;
  std::cout<<"Surface genus (largest surface first):";
  for(size_t i=0; i<_surfaceEuler.size(); i++)
  {
    if(_surfaceEuler[i]%2==0)
    {
      std::cout<<" "<<(2-_surfaceEuler[i])/2;
    }
    else
    {
      std::cout<<" ?(chi="<<_surfaceEuler[i]<<")";
    }
  }
  std::cout<<std::endl;
  if(!clean())
  {
    std::cout<<"WARNING: the mesh has topological defects (pinches or non-manifold or open edges);"
             <<" meshing/fix_pinches=1, or meshing again, can remove them"<<std::endl;
  }
}
