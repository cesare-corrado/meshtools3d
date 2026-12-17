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

// local index (0..3) of vertex v in tetrahedron t
static size_t localIndex(const Tetrahedron & t, const size_t v)
{
  size_t l=0;
  for(size_t k=0; k<4; k++)
  {
    if(t.vertex[k]==v)
    {
      l=k;
    }
  }
  return(l);
}

// local index (0..2) of vertex v in triangle f
static size_t cornerIndex(const std::array<size_t,3> & f, const size_t v)
{
  return( (f[0]==v) ? 0 : ((f[1]==v) ? 1 : 2) );
}

// marks the vertices with more than one group of the selected tetrahedra
static void markSplitVertices(std::vector<size_t> & group, const std::vector<bool> & selected,
                              const std::vector<Tetrahedron> & tets, std::vector<bool> & split)
{
  std::vector<size_t> firstGroup(split.size(),group.size());
  for(size_t i=0; i<group.size(); i++)
  {
    if(!selected[i/4])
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
      split[v]=true;
    }
  }
}

/*
  around: (vertex, group, tetrahedron) of the groups around some vertices.
  Each group gets the most common label in acrossLabels of its tetrahedra
  (0 if none), except the largest group of each vertex when changeAll is
  false. The changes are added to changes.
*/
static void changeSmallGroups(std::vector<std::array<size_t,3> > around,
                              const std::vector<std::vector<int> > & acrossLabels,
                              const bool changeAll, std::vector<std::pair<size_t,int> > & changes)
{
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
    for(size_t g=i; g<j; )
    {
      size_t k=g;
      while( (k<j) && (around[k][1]==around[g][1]) )
      {
        k++;
      }
      if( changeAll || (around[g][1]!=around[bestFirst][1]) )
      {
        std::vector<int> labels;
        for(size_t m=g; m<k; m++)
        {
          const std::vector<int> & next=acrossLabels[around[m][2]];
          labels.insert(labels.end(),next.begin(),next.end());
        }
        const int newLabel=mostCommon(labels);
        for(size_t m=g; m<k; m++)
        {
          changes.push_back(std::make_pair(around[m][2],newLabel));
        }
      }
      g=k;
    }
    i=j;
  }
}

MeshTopology::MeshTopology()
:_tetsToChange(),
_nbPinches(0),
_nbSurfacePinches(0),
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
  // labels across the boundary: for a tetrahedron of the solid, the labels
  // of the tetrahedra out of it next to it; for one out of the solid, the
  // labels of the solid next to it
  std::vector<std::vector<int> > acrossLabels(nbTets);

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

  // groups: one set per (tetrahedron, local vertex), merged across the faces
  // shared by two tetrahedra both in the solid or both out of it;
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
        acrossLabels[solidTets[0]].push_back(tets[otherTets[k]].regionLabel);
        acrossLabels[otherTets[k]].push_back(tets[solidTets[0]].regionLabel);
      }
    }
    else if(solidTets.size()>1)
    {
      // a face is shared by two tetrahedra in a valid mesh; link them all
      for(size_t k=1; k<solidTets.size(); k++)
      {
        unite(solid,solidTets[0],solidTets[k]);
      }
    }
    // the same side of the boundary: link the corners at the three vertices
    const std::vector<size_t> * sides[2]={&solidTets,&otherTets};
    for(size_t side=0; side<2; side++)
    {
      const std::vector<size_t> & same=*sides[side];
      for(size_t k=1; k<same.size(); k++)
      {
        for(size_t a=0; a<3; a++)
        {
          unite(group,4*same[0]+localIndex(tets[same[0]],faces[i][a]),
                      4*same[k]+localIndex(tets[same[k]],faces[i][a]));
        }
      }
    }
    i=j;
  }

  // pinch vertices: more than one group of the solid around the vertex
  std::vector<bool> pinched(nbPts,false);
  markSplitVertices(group,inSolid,tets,pinched);
  _nbPinches=static_cast<size_t>(std::count(pinched.begin(),pinched.end(),true));

  // around each pinch vertex: keep the group of the solid with most
  // tetrahedra; a group that touches tetrahedra out of the solid gets their
  // most common label, a group on the outer surface is removed (label 0)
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
  changeSmallGroups(around,acrossLabels,false,_tetsToChange);
  _nbSolids=countRoots(solid,inSolid);

  // boundary edges (two vertices, then the triangle); triangles are linked
  // across their edges into surfaces, and their corners (triangle, local
  // vertex) into fans around each vertex
  std::vector<std::array<size_t,3> > edges;
  edges.reserve(3*boundary.size());
  for(size_t b=0; b<boundary.size(); b++)
  {
    const std::array<size_t,3> & f=boundary[b];
    edges.push_back(std::array<size_t,3>{{f[0],f[1],b}});
    edges.push_back(std::array<size_t,3>{{f[0],f[2],b}});
    edges.push_back(std::array<size_t,3>{{f[1],f[2],b}});
  }
  std::sort(edges.begin(),edges.end());
  std::vector<size_t> surface(boundary.size());
  std::vector<size_t> fan(3*boundary.size());
  for(size_t b=0; b<surface.size(); b++)
  {
    surface[b]=b;
  }
  for(size_t c=0; c<fan.size(); c++)
  {
    fan[c]=c;
  }
  _nbOpenEdges=0;
  _nbNonManifoldEdges=0;
  for(size_t i=0; i<edges.size(); )
  {
    size_t j=i+1;
    while( (j<edges.size()) && (edges[j][0]==edges[i][0]) && (edges[j][1]==edges[i][1]) )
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
    for(size_t k=i+1; k<j; k++)
    {
      const size_t b0=edges[i][2];
      const size_t b1=edges[k][2];
      unite(surface,b0,b1);
      for(size_t e=0; e<2; e++)
      {
        unite(fan,3*b0+cornerIndex(boundary[b0],edges[i][e]),3*b1+cornerIndex(boundary[b1],edges[i][e]));
      }
    }
    i=j;
  }
  const std::vector<bool> allTriangles(boundary.size(),true);
  _nbSurfaces=countRoots(surface,allTriangles);

  // surface pinch vertices: more than one fan of triangles around the vertex
  // (e.g. two cavities out of the solid that touch at one point)
  std::vector<size_t> nbFans(nbPts,0);
  std::vector<std::pair<size_t,size_t> > vertexFan;
  for(size_t c=0; c<fan.size(); c++)
  {
    vertexFan.push_back(std::make_pair(boundary[c/3][c%3],findRoot(fan,c)));
  }
  std::sort(vertexFan.begin(),vertexFan.end());
  vertexFan.erase(std::unique(vertexFan.begin(),vertexFan.end()),vertexFan.end());
  for(size_t i=0; i<vertexFan.size(); i++)
  {
    nbFans[vertexFan[i].first]++;
  }
  _nbSurfacePinches=static_cast<size_t>(std::count_if(nbFans.begin(),nbFans.end(),
                                        [](const size_t n){return(n>1);}));

  // around each surface pinch vertex: the groups of tetrahedra out of the
  // solid get the most common label of the solid next to them, so that the
  // solid separates them; all the groups if a fan faces the void (no
  // tetrahedra there), else all but the largest
  std::vector<std::array<size_t,3> > outside;
  for(size_t i=0; i<group.size(); i++)
  {
    const size_t v=tets[i/4].vertex[i%4];
    if( (!inSolid[i/4]) && (nbFans[v]>1) )
    {
      outside.push_back(std::array<size_t,3>{{v,findRoot(group,i),i/4}});
    }
  }
  std::sort(outside.begin(),outside.end());
  std::vector<std::array<size_t,3> > keepLargest;
  std::vector<std::array<size_t,3> > changeAll;
  for(size_t i=0; i<outside.size(); )
  {
    size_t j=i;
    size_t nbGroups=0;
    while( (j<outside.size()) && (outside[j][0]==outside[i][0]) )
    {
      if( (j==i) || (outside[j][1]!=outside[j-1][1]) )
      {
        nbGroups++;
      }
      j++;
    }
    std::vector<std::array<size_t,3> > & target=( (nbFans[outside[i][0]]>nbGroups) ? changeAll : keepLargest );
    target.insert(target.end(),outside.begin()+i,outside.begin()+j);
    i=j;
  }
  changeSmallGroups(keepLargest,acrossLabels,false,_tetsToChange);
  changeSmallGroups(changeAll,acrossLabels,true,_tetsToChange);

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

  // Euler characteristic of each surface: V - E + F, largest surface first
  std::vector<std::array<long,3> > count(boundary.size(),std::array<long,3>{{0,0,0}});
  std::vector<std::pair<size_t,size_t> > surfaceVertex;
  for(size_t b=0; b<boundary.size(); b++)
  {
    const size_t root=findRoot(surface,b);
    count[root][2]++;
    for(size_t a=0; a<3; a++)
    {
      surfaceVertex.push_back(std::make_pair(root,boundary[b][a]));
    }
  }
  std::sort(surfaceVertex.begin(),surfaceVertex.end());
  surfaceVertex.erase(std::unique(surfaceVertex.begin(),surfaceVertex.end()),surfaceVertex.end());
  for(size_t i=0; i<surfaceVertex.size(); i++)
  {
    count[surfaceVertex[i].first][0]++;
  }
  for(size_t i=0; i<edges.size(); i++)
  {
    if( (i==0) || (edges[i][0]!=edges[i-1][0]) || (edges[i][1]!=edges[i-1][1]) )
    {
      count[findRoot(surface,edges[i][2])][1]++;
    }
  }
  std::vector<std::pair<long,long> > sizeAndEuler;
  for(size_t b=0; b<boundary.size(); b++)
  {
    if(findRoot(surface,b)==b)
    {
      sizeAndEuler.push_back(std::make_pair(-count[b][2],count[b][0]-count[b][1]+count[b][2]));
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
           <<_nbPinches<<" pinch vertices, "<<_nbSurfacePinches<<" surface pinch vertices, "<<_nbNonManifoldEdges<<" non-manifold edges, "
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
    std::cout<<"WARNING: the mesh has topological defects (pinches, surface pinches, non-manifold or open edges);"
             <<" meshing/fix_pinches=1, or meshing again, can remove them"<<std::endl;
  }
}
