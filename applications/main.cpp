#include <stdio.h>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <cmath>
#include <cfloat>
#include <algorithm>
#include "Chrono.hpp"
#include "Mesh.hpp"
#include "LaplaceSolver.hpp"
#include "ThicknessEvaluation.hpp"
#include "VtkWriter.hpp"
#include "INRreader.hpp"
#include "GetPot.hpp"
#include "CGALDataType.hpp"
#include "ParameterReader.hpp"
#include "MeshOptimisationOptions.hpp"
#include "MeshQuality.hpp"
#include "MeshTopology.hpp"
#include "Directory.hpp"
#include "RegionInitialPoints.hpp"
#include "ThinWallMap.hpp"
#include "ThinWallSizingField.hpp"

#include <system_error>


#include<set>
#include<vector>
#include<utility>
#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/global_control.h>
#endif

// set by CMake from the VERSION file
#ifndef M3D_VERSION
#define M3D_VERSION "unknown"
#endif


// ---------------------------------------------------------------------------
// Phase timing: every phase prints one "[TIMER]" line (wall-clock time) and
// is stored for the summary printed at the end of the run.
// ---------------------------------------------------------------------------
typedef std::vector< std::pair<std::string, double> > PhaseTimesType;

// stops the chrono, prints and stores the wall time of the phase, resets the chrono
void recordPhase(const std::string & phase, Chrono & chrono, PhaseTimesType & phases)
{
  chrono.stop();
  // a local stream, so that std::fixed does not change the format of std::cout
  std::ostringstream secs;
  secs<<std::fixed<<std::setprecision(3)<<chrono.elapsedSeconds();
  std::cout<<"[TIMER] "<<phase<<": "<<chrono<<" ("<<secs.str()<<" s wall)"<<std::endl;
  phases.push_back(std::make_pair(phase, chrono.elapsedSeconds()));
  chrono.reset();
}

void printPhaseSummary(const PhaseTimesType & phases, const double total)
{
  std::cout<<"[TIMER] ---- summary (wall-clock time) ----"<<std::endl;
  for(size_t ip=0; ip<phases.size(); ip++)
  {
    std::ostringstream line;
    line<<std::fixed<<std::setprecision(3)<<std::setw(10)<<phases[ip].second<<" s";
    if(total>0.0)
    {
      line<<"  "<<std::setprecision(1)<<std::setw(5)<<100.0*phases[ip].second/total<<" %";
    }
    std::cout<<"[TIMER] "<<line.str()<<"  "<<phases[ip].first<<std::endl;
  }
  std::ostringstream tot;
  tot<<std::fixed<<std::setprecision(3)<<std::setw(10)<<total<<" s";
  std::cout<<"[TIMER] "<<tot.str()<<"  total"<<std::endl;
}

// why an optimiser stopped; TIME_LIMIT_REACHED means the result may not be repeatable
std::string optimisationStopReason(const CGAL::Mesh_optimization_return_code code)
{
  switch(code)
  {
    case CGAL::BOUND_REACHED:                return("bound reached");
    case CGAL::TIME_LIMIT_REACHED:           return("TIME LIMIT REACHED");
    case CGAL::CANT_IMPROVE_ANYMORE:         return("cannot improve anymore");
    case CGAL::CONVERGENCE_REACHED:          return("convergence reached");
    case CGAL::MAX_ITERATION_NUMBER_REACHED: return("max iteration number reached");
    case CGAL::ALL_VERTICES_FROZEN:          return("all vertices frozen");
    default:                                 return("unknown");
  }
}

void reportOptimiser(const std::string & name, const CGAL::Mesh_optimization_return_code code)
{
  std::cout<<name<<" stopped: "<<optimisationStopReason(code)<<std::endl;
  if(code==CGAL::TIME_LIMIT_REACHED)
  {
    std::cout<<"WARNING: "<<name<<" stopped at its time limit; the mesh may not be repeatable"<<std::endl;
  }
}

// Evaluates and prints the mesh quality; timed as its own phase, so that it
// does not change the time measured for the optimisers.
template<class C3T3>
void reportQuality(const C3T3 & c3t3, const std::string & stage, PhaseTimesType & phases)
{
  Chrono chrono;
  chrono.start();
  MeshQuality<C3T3> quality;
  quality.evaluate(c3t3);
  quality.print(stage, std::cout);
  recordPhase("quality report ("+stage+")", chrono, phases);
}

// Generates the mesh: refinement, then the optimisers that make_mesh_3 can
// run, in the same order (odt, lloyd, perturb, exude), called one by one so
// that each phase can be timed and controlled from the [optimisation] options.
// With the default options the mesh is the same as make_mesh_3 with lloyd(),
// odt(), perturb(time_limit=0), exude(time_limit=0).
// Note: perturb and exude default to time_limit = 0 (no limit). make_mesh_3
// limits them to the WALL time of the refinement (CGAL refine_mesh_3.h), so
// where they stop depends on machine speed and load and the mesh is not
// repeatable from run to run.
// Initial points: CGAL's default draws segments from the centre of the domain;
// if the centre is outside the object (e.g. a bent pipe) it can find no point
// and the mesh is empty. seedImage (only observed, NULL with INRreader) is the
// labeled image: with perRegion, or if the default gives an empty mesh, the
// initial points are put in each connected region of the image instead.
// Not the default: CGAL seeds every region, also single stray voxels, and on
// real hearts this gave many more flat tetrahedra.
template<class C3T3, class MeshDomainType, class MeshCriteriaType>
void generateMesh(C3T3 & c3t3, const MeshDomainType & domain, const MeshCriteriaType & criteria,
                  const CGAL::Image_3 * seedImage, const bool perRegion, const size_t minVoxels,
                  const MeshOptimisationOptions & options, PhaseTimesType & phases)
{
  Chrono chrono;
  CGAL::Mesh_optimization_return_code code;

  std::cout<<"MESHING..."<<std::endl;
  chrono.start();
  bool useRegions = ( perRegion && (seedImage!=NULL) );
  if(!useRegions)
  {
    c3t3 = CGAL::make_mesh_3<C3T3>(domain, criteria,
                                   CGAL::parameters::no_lloyd().no_odt().no_perturb().no_exude());
    if( (c3t3.number_of_cells_in_complex()==0) && (seedImage!=NULL) )
    {
      std::cout<<"WARNING: empty mesh with the default initial points; meshing again with initial points in each region of the image"<<std::endl;
      useRegions = true;
    }
  }
  if(useRegions)
  {
    // the generator draws its directions from CGAL's default random generator,
    // whose seed is the clock: a fixed seed keeps the mesh repeatable
    CGAL::get_default_random() = CGAL::Random(0);
    // own generator, not CGAL's Construct_initial_points_labeled_image: that
    // one also puts points in single voxels, and on hearts gave many more
    // slivers (e.g. 236 against 0 tetrahedra below 10 degrees)
    const RegionInitialPoints<C3T3, MeshDomainType> seedGenerator(*seedImage, domain, minVoxels, 4);
    c3t3 = CGAL::make_mesh_3<C3T3>(domain, criteria,
                                   CGAL::parameters::no_lloyd().no_odt().no_perturb().no_exude()
                                   .initial_points_generator(seedGenerator));
  }
  recordPhase("mesh refinement (incl. initial points)", chrono, phases);
  reportQuality(c3t3, "refinement", phases);

  if(options.odt())
  {
    chrono.start();
    code = CGAL::odt_optimize_mesh_3(c3t3, domain,
                                     CGAL::parameters::time_limit(options.odtTimeLimit())
                                       .max_iteration_number(options.odtMaxIterations()));
    recordPhase("odt optimisation", chrono, phases);
    reportOptimiser("odt", code);
    reportQuality(c3t3, "odt", phases);
  }

  if(options.lloyd())
  {
    chrono.start();
    code = CGAL::lloyd_optimize_mesh_3(c3t3, domain,
                                       CGAL::parameters::time_limit(options.lloydTimeLimit())
                                         .max_iteration_number(options.lloydMaxIterations()));
    recordPhase("lloyd optimisation", chrono, phases);
    reportOptimiser("lloyd", code);
    reportQuality(c3t3, "lloyd", phases);
  }

  if(options.perturb())
  {
    chrono.start();
    code = CGAL::perturb_mesh_3(c3t3, domain,
                                CGAL::parameters::time_limit(options.perturbTimeLimit())
                                  .sliver_bound(options.perturbSliverBound()));
    recordPhase("perturb", chrono, phases);
    reportOptimiser("perturb", code);
    reportQuality(c3t3, "perturb", phases);
  }

  if(options.exude())
  {
    chrono.start();
    code = CGAL::exude_mesh_3(c3t3,
                              CGAL::parameters::time_limit(options.exudeTimeLimit())
                                .sliver_bound(options.exudeSliverBound()));
    recordPhase("exude", chrono, phases);
    reportOptimiser("exude", code);
    reportQuality(c3t3, "exude", phases);
  }

  // The parallel mesher adds helper points on a large sphere around the domain
  // and leaves them in the triangulation: without this call they go to the .mesh
  // file. For sequential meshes there are none, and the call does nothing.
  // CGAL 6.2.1 still leaves them (120 points in the examples). With CGAL 4.8.2
  // the parallel optimisers sometimes crashed or hung without these points;
  // with CGAL 6.2.1, 25 parallel runs with the call before the optimisers
  // were all correct. It stays after the optimisers, as before.
  CGAL::remove_far_points_in_mesh_3(c3t3);
}

// Domain of the segmentation read by INRreader (mesh_from_segmentation = 0):
// a point is inside (subdomain 1) or outside (0); the labels are given later,
// to the boundary triangles only. The box encloses the image with a margin of 1.
Mesh_domain createSegmentationDomain(const INRreader & segmentation)
{
  const CGAL::Bbox_3 box(-1.0, -1.0, -1.0,
                         segmentation.xdim()*segmentation.vx()+1.0,
                         segmentation.ydim()*segmentation.vy()+1.0,
                         segmentation.zdim()*segmentation.vz()+1.0);
  return( Mesh_domain(MyImageWrapper<K>(segmentation), box,
                      CGAL::parameters::relative_error_bound(1e-3)) );
}

// Writes the mesh in .mesh format
template<class C3T3>
void writeMedit(const C3T3 & c3t3, const std::string & fileName)
{
  std::ofstream medit_file(fileName.c_str(), std::ios::out | std::ios::binary);
  c3t3.output_to_medit(medit_file);
  medit_file.close();
}

// Copies the CGAL mesh into a Mesh. With useSubdomainLabels each tetrahedron
// gets the label of its subdomain; otherwise all labels are 1 (myocardium).
template<class C3T3>
void convertToMesh(const C3T3 & c3t3, const bool useSubdomainLabels, Mesh & CarpMesh)
{
  typedef typename C3T3::Triangulation                Triangulation;
  typedef typename Triangulation::Vertex_handle             VertexHandle;
  typedef typename Triangulation::Finite_vertices_iterator  VertexIterator;
  typedef typename C3T3::Cells_in_complex_iterator          CellIterator;

  // Here I need a reference, otherwise when I go to take the tetra vertex
  // these will be not consistent (most of them 0)
  const Triangulation & triang = c3t3.triangulation();
  const size_t nbTet = static_cast<size_t>(c3t3.number_of_cells_in_complex());

  // only the vertices of the tetrahedra: removed tetrahedra (fix_pinches)
  // can leave vertices without any
  const size_t nbVertices = static_cast<size_t>(triang.number_of_vertices());
  CGAL::Unique_hash_map<VertexHandle, bool> used(false, nbVertices);
  for(CellIterator itc=c3t3.cells_in_complex_begin(); itc!=c3t3.cells_in_complex_end(); ++itc)
  {
    for(int iv=0; iv<4; iv++)
    {
      used[itc->vertex(iv)]=true;
    }
  }
  size_t nbPt=0;
  for(VertexIterator it=triang.finite_vertices_begin(); it!=triang.finite_vertices_end(); ++it)
  {
    if(used[it])
    {
      nbPt++;
    }
  }

  CarpMesh.initializePtVector(nbPt);
  size_t icount=0;
  // hash table: much faster than std::map; nbPt marks a vertex without index
  CGAL::Unique_hash_map<VertexHandle, size_t> Vertices(nbPt, nbVertices);
  for(VertexIterator it=triang.finite_vertices_begin(); it!=triang.finite_vertices_end(); ++it)
  {
    if(!used[it])
    {
      continue;
    }
    Vertices[it]=icount;
    CarpMesh.Pt(icount).x()=it->point().x();
    CarpMesh.Pt(icount).y()=it->point().y();
    CarpMesh.Pt(icount).z()=it->point().z();
    for(int ic=0; ic<3; ic++)
    {
      CarpMesh.Info().baricenter[ic]=CarpMesh.Info().baricenter[ic]+(CarpMesh.Pt(icount).coord[ic]);
      CarpMesh.Info().checksum[ic]=CarpMesh.Info().checksum[ic]+static_cast<float>(CarpMesh.Pt(icount).coord[ic]);
      if(CarpMesh.Info().bbox[ic][0]>CarpMesh.Pt(icount).coord[ic])
      {
        CarpMesh.Info().bbox[ic][0]=CarpMesh.Pt(icount).coord[ic];
      }
      if(CarpMesh.Info().bbox[ic][1]<CarpMesh.Pt(icount).coord[ic])
      {
        CarpMesh.Info().bbox[ic][1]=CarpMesh.Pt(icount).coord[ic];
      }
    }
    ++icount;
  }
  for(int ic=0; ic<3; ic++)
  {
    CarpMesh.Info().baricenter[ic]=CarpMesh.Info().baricenter[ic]/nbPt;
  }
  //TETRA
  CarpMesh.initializeTetraVector(nbTet);
  icount=0;
  for(CellIterator itc=c3t3.cells_in_complex_begin(); itc!=c3t3.cells_in_complex_end(); ++itc)
  {
    for(int iv=0; iv<4; iv++)
    {
      const size_t vertexIndex = Vertices[itc->vertex(iv)];
      if(vertexIndex>=nbPt)
      {
        std::cerr<<"ERROR: a tetrahedron has a vertex that is not in the mesh"<<std::endl;
        exit(1);
      }
      CarpMesh.Tet(icount).vertex[iv]=vertexIndex;
    }
    CarpMesh.Tet(icount).regionLabel=(useSubdomainLabels ? static_cast<int>(itc->subdomain_index()) : 1);
    icount++;
  }
}

// Changes the tetrahedra with the given indices (sorted), in the order of
// cells_in_complex, the same order as convertToMesh: new label 0 removes the
// tetrahedron from the complex, another value becomes its subdomain index.
template<class C3T3>
void changeCells(C3T3 & c3t3, const std::vector<std::pair<size_t,int> > & changes)
{
  typedef typename C3T3::Cells_in_complex_iterator CellIterator;
  typedef typename C3T3::Cell_handle               CellHandle;
  typedef typename C3T3::Subdomain_index           SubdomainIndex;
  std::vector<std::pair<CellHandle,int> > cells;
  size_t index=0;
  size_t next=0;
  for(CellIterator itc=c3t3.cells_in_complex_begin();
      (itc!=c3t3.cells_in_complex_end()) && (next<changes.size()); ++itc, ++index)
  {
    if(index==changes[next].first)
    {
      cells.push_back(std::make_pair(CellHandle(itc),changes[next].second));
      next++;
    }
  }
  for(size_t i=0; i<cells.size(); i++)
  {
    c3t3.remove_from_complex(cells[i].first);
    if(cells[i].second!=0)
    {
      c3t3.add_to_complex(cells[i].first, static_cast<SubdomainIndex>(cells[i].second));
    }
  }
}

// Rewrites numVoxels labels of type T as unsigned char, in the same memory.
// Returns false (and the wrong value) if a label is not a whole number in [0,255].
template<class T>
bool labelsToUint8(void * const data, const size_t numVoxels, double & wrongValue)
{
  const unsigned char * const source = static_cast<const unsigned char *>(data);
  unsigned char * const target = static_cast<unsigned char *>(data);
  for(size_t iv=0; iv<numVoxels; iv++)
  {
    T label;
    // voxel iv is read before bytes <= iv are written, so no label is lost
    std::memcpy(&label, source+iv*sizeof(T), sizeof(T));
    const double value = static_cast<double>(label);
    // written so that NaN is refused too
    if(!((value>=0.0) && (value<=255.0) && (std::floor(value)==value)))
    {
      wrongValue=value;
      return(false);
    }
    target[iv]=static_cast<unsigned char>(label);
  }
  return(true);
}

// The CGAL mesh domain reads the voxels as unsigned char, whatever the type of
// the image: labels stored with another type (16 bits, float, ...) are converted.
// Images with one byte per voxel are not changed.
void convertLabelsToUint8(CGAL::Image_3 & image)
{
  CGAL::_image * const raw = image.image();
  if(raw->vdim!=1)
  {
    std::cerr<<"ERROR: the image has "<<raw->vdim<<" values per voxel, one label per voxel is needed"<<std::endl;
    exit(1);
  }
  if(raw->wdim==1)
  {
    return;
  }

  const size_t numVoxels = image.size();
  const bool isFixed  = (raw->wordKind==CGAL::WK_FIXED);
  const bool isSigned = (raw->sign==CGAL::SGN_SIGNED);
  bool isKnownType = true;
  bool converted = false;
  double wrongValue = 0.0;
  if(isFixed && (raw->wdim==sizeof(short int)))
  {
    converted = isSigned ? labelsToUint8<short int>(raw->data, numVoxels, wrongValue)
                         : labelsToUint8<unsigned short int>(raw->data, numVoxels, wrongValue);
  }
  else if(isFixed && (raw->wdim==sizeof(int)))
  {
    converted = isSigned ? labelsToUint8<int>(raw->data, numVoxels, wrongValue)
                         : labelsToUint8<unsigned int>(raw->data, numVoxels, wrongValue);
  }
  else if((raw->wordKind==CGAL::WK_FLOAT) && (raw->wdim==sizeof(float)))
  {
    converted = labelsToUint8<float>(raw->data, numVoxels, wrongValue);
  }
  else if((raw->wordKind==CGAL::WK_FLOAT) && (raw->wdim==sizeof(double)))
  {
    converted = labelsToUint8<double>(raw->data, numVoxels, wrongValue);
  }
  else
  {
    isKnownType = false;
  }

  if(!isKnownType)
  {
    std::cerr<<"ERROR: voxel type not supported ("<<8*raw->wdim<<" bits); save the labels as 8 bit unsigned"<<std::endl;
    exit(1);
  }
  if(!converted)
  {
    std::cerr<<"ERROR: the image contains the value "<<wrongValue<<"; labels must be whole numbers from 0 to 255"<<std::endl;
    exit(1);
  }
  std::cout<<"Image labels converted from "<<8*raw->wdim<<" bits to 8 bits"<<std::endl;
  raw->wdim     = 1;
  raw->wordKind = CGAL::WK_FIXED;
  raw->sign     = CGAL::SGN_UNSIGNED;
}

// Value of a voxel in the two types of image
inline double voxelValue(const CGAL::Image_3 & image, const size_t ix, const size_t iy, const size_t iz)
{
  return(image.value(ix,iy,iz));
}

inline double voxelValue(const INRreader & image, const size_t ix, const size_t iy, const size_t iz)
{
  return(image.pickVoxelValue(ix,iy,iz));
}

// Finds the walls thinner than thickness; all the labels are one wall.
// centreShift: position of the centre of the first voxel, in voxels; it is 0 for
// the CGAL images and 0.5 for INRreader, as in the two mesh domains.
template<class ImageType>
void buildThinWallMap(const ImageType & image, const double centreShift, const double thickness,
                      const double margin, ThinWallMap & thinWalls, PhaseTimesType & phases)
{
  Chrono chrono;
  chrono.start();
  std::vector<size_t> shape(3,0);
  shape[0]=image.xdim();
  shape[1]=image.ydim();
  shape[2]=image.zdim();
  std::vector<double> voxelSize(3,0.0);
  voxelSize[0]=image.vx();
  voxelSize[1]=image.vy();
  voxelSize[2]=image.vz();
  std::vector<double> firstCentre(3,0.0);
  for(int j=0; j<3; j++)
  {
    firstCentre[j]=centreShift*voxelSize[j];
  }
  std::vector<bool> isWall(shape[0]*shape[1]*shape[2],false);
  for(size_t iz=0, iv=0; iz<shape[2]; iz++)
  {
    for(size_t iy=0; iy<shape[1]; iy++)
    {
      for(size_t ix=0; ix<shape[0]; ix++, iv++)
      {
        isWall[iv]=(voxelValue(image,ix,iy,iz)>0.0);
      }
    }
  }
  thinWalls.build(isWall, shape, voxelSize, firstCentre, thickness, margin);
  std::cout<<"Thin walls: "<<100.0*thinWalls.thinFraction()<<" % of the wall is thinner than "<<thickness<<std::endl;
  recordPhase("thin wall map", chrono, phases);
}

// Meshes the domain and stores the result in CarpMesh; the .mesh file is
// written if out_medit is true, or if the mesh is empty (then the code exits).
// C3T3 selects sequential or parallel meshing.
// If thinWalls is not empty, the size of facets and cells is at most thinSize there.
// seedImage, perRegion: initial points, see generateMesh.
template<class C3T3, class MeshDomainType>
void meshDomain(const MeshDomainType & domain,
                const FaceNumericalType fangle, const FaceNumericalType fsize, const FaceNumericalType fapprox,
                const CellNumericalType cR_E_ratio, const CellNumericalType csize,
                const ThinWallMap & thinWalls, const double thinSize,
                const CGAL::Image_3 * seedImage, const bool perRegion, const size_t minVoxels,
                const bool fixPinches, const std::vector<int> & topologyTags,
                const MeshOptimisationOptions & options, const bool useSubdomainLabels,
                const bool out_medit, const std::string & meditFileName,
                Mesh & CarpMesh, PhaseTimesType & phases, MeshTopology & topology)
{
  typedef typename C3T3::Triangulation        Triangulation;
  typedef CGAL::Mesh_criteria_3<Triangulation>      MeshCriteria;
  typedef CGAL::Mesh_facet_criteria_3<Triangulation> FacetCriteria;
  typedef CGAL::Mesh_cell_criteria_3<Triangulation> CellCriteria;

  typedef ThinWallSizingField<Triangulation> SizingField;

  // In CGAL size 0 means no limit, but only for a constant size
  const double noLimit = 1.0e10;
  const double normalFacet = ( (fsize>0.0) ? fsize : noLimit );
  const double normalCell  = ( (csize>0.0) ? csize : noLimit );
  const SizingField facetField(thinWalls, normalFacet, std::min(normalFacet, thinSize));
  const SizingField cellField(thinWalls, normalCell, std::min(normalCell, thinSize));
  const FacetCriteria facet_criteria = ( thinWalls.empty() ? FacetCriteria(fangle, fsize, fapprox)
                                                           : FacetCriteria(fangle, facetField, fapprox) );
  const CellCriteria  cell_criteria  = ( thinWalls.empty() ? CellCriteria(cR_E_ratio, csize)
                                                           : CellCriteria(cR_E_ratio, cellField) );
  const MeshCriteria  criteria(facet_criteria, cell_criteria);
  C3T3 c3t3;
  generateMesh(c3t3, domain, criteria, seedImage, perRegion, minVoxels, options, phases);

  Chrono chrono;
  if(out_medit)
  {
    chrono.start();
    writeMedit(c3t3, meditFileName);
    recordPhase("medit output", chrono, phases);
  }

  const size_t nbPt  = static_cast<size_t>(c3t3.triangulation().number_of_vertices());
  const size_t nbTet = static_cast<size_t>(c3t3.number_of_cells_in_complex());
  if( (nbPt<3) || (nbTet<1) )
  {
    std::cerr<<"Problem with Triangulations, only "<<nbPt<<" Vertices and "<<nbTet<<" Thetraedra"<<std::endl;
    if(!out_medit)
    {
      writeMedit(c3t3, meditFileName);
    }
    exit(1);
  }
  std::cout<<"Vertices: "<<nbPt<<std::endl;
  std::cout<<"Tetra:    "<<nbTet<<std::endl;

  chrono.start();
  convertToMesh(c3t3, useSubdomainLabels, CarpMesh);
  recordPhase("conversion to Mesh", chrono, phases);

  // CGAL can leave pinches and non-manifold edges, more often in parallel
  chrono.start();
  topology.evaluate(CarpMesh, topologyTags);
  topology.print();
  recordPhase("topology check", chrono, phases);

  // removing tetrahedra can make new pinches: repeat, a few passes at most
  const int maxPasses = 10;
  for(int pass=1; fixPinches && (pass<=maxPasses) && ( (topology.nbPinches()>0) || (topology.nbSurfacePinches()>0) )
                    && (!topology.tetsToChange().empty()); pass++)
  {
    chrono.start();
    const std::vector<std::pair<size_t,int> > & changes = topology.tetsToChange();
    const size_t nbRemoved = static_cast<size_t>(std::count_if(changes.begin(), changes.end(),
                               [](const std::pair<size_t,int> & c){return(c.second==0);}));
    changeCells(c3t3, changes);
    std::cout<<"fix_pinches: pass "<<pass<<": "<<nbRemoved<<" tetrahedra removed, "
             <<changes.size()-nbRemoved<<" relabelled"<<std::endl;
    CarpMesh.clear();
    convertToMesh(c3t3, useSubdomainLabels, CarpMesh);
    topology.evaluate(CarpMesh, topologyTags);
    topology.print();
    recordPhase("fix pinches", chrono, phases);
  }
}

int main(int argc,char **argv)
{

  // wall time of the whole run, for the [TIMER] summary
  Chrono totalChrono;
  totalChrono.start();
  GetPot command_line(argc,argv);
  // --version only: -v is already used for --verbose
  if( command_line.search(1, "--version") )
  {
      std::cout<<"meshtools3d "<<M3D_VERSION<<std::endl;
      exit(0);
  }
	std::string data_file_name = command_line.follow("data", 2,  "-f","--file");
	GetPot param_file(data_file_name.c_str());
  // all the parameters are read with: command line > .par file > default
  ParameterReader params(&command_line, &param_file);
	if( command_line.search(2, "-i","--info") )
	{
		param_file.print();
		exit(0);
	}

  if( command_line.search(2, "-h","--help") || (argc==1) )
  {
      std::cout<<"MeshTools3D "<<M3D_VERSION<<"\nUsage (segmentation to mesh): \n\t";
      std::cout<<"./meshtools3d -f <data_filename> -seg_dir <segmentation_dir> -seg_name <segmentation_name> -out_dir <output_dir> -out_name <output_name>"<<std::endl;
      std::cout<<"\nUsage (input mesh): \n\t";
      std::cout<<"./meshtools3d -f <data_filename> --read_the_mesh -mesh_dir <mesh_directory> -mesh_name <mesh_name> -out_dir <output_dir> -out_name <output_name>"<<std::endl;
      std::cout<<"\t data_filename is the file name where parameters are"<<std::endl;
      std::cout<<"\t segmentation_dir, segmentation_name are the directory and the name of the input segmentation"<<std::endl;
      std::cout<<"\t mesh_directory, mesh_name are the directory and the name of the input segmentation"<<std::endl;
      std::cout<<"\t output_dir, output_name are the output directory and the output suffix"<<std::endl;
      std::cout << "OTHER OPTIONS:" << std::endl;
      std::cout << "\t--read_the_mesh,           -meshr:         Used to read mesh as input " << std::endl;
      std::cout << "\t--thickness-algorithm <N>, -thickalgo <N>: N=1 or 2, to select algorithm" << std::endl;
      std::cout << "\t--verbose,                 -v:             Shows more messages" << std::endl;
      std::cout << "\t--version:                                 Prints the version and exits" << std::endl;
      std::cout << "PARAMETERS: every parameter of the data file can also be given on the command line as section/key=value," << std::endl;
      std::cout << "\t e.g. meshing/cell_size=0.5 output/out_vtk=1; the command line wins; without data file the defaults are used" << std::endl;
      std::cout << "PARALLEL MESHING (section [meshing] of the data file, or on the command line):" << std::endl;
      std::cout << "\tmeshing/parallel=<0|1>                  0 (default): sequential, the same input gives the same mesh;" << std::endl;
      std::cout << "\t                                        1: parallel (needs TBB, set TBB_NUM_THREADS), the mesh changes from run to run" << std::endl;
      std::cout << "INITIAL POINTS (section [meshing]):" << std::endl;
      std::cout << "\tmeshing/initial_points_per_region=<0|1> 0 (default): CGAL default, per region if the mesh is empty;" << std::endl;
      std::cout << "\t                                        1: in each region of the image (mesh_from_segmentation = 1 only)" << std::endl;
      std::cout << "\tmeshing/initial_points_min_voxels=<n>    regions with fewer voxels get no initial points (default 100)" << std::endl;
      std::cout << "\tmeshing/fix_pinches=<0|1>               0 (default): off; 1: remove or relabel the tetrahedra that make pinches" << std::endl;
      std::cout << "\tmeshing/topology_tags=<l1,l2,...>       labels of the solid for the topology check and fix_pinches (default: all)" << std::endl;
      std::cout << "\tmeshing/expected_solids=<n>              expected number of solids in the topology check (default -1: no check)" << std::endl;
      std::cout << "\tmeshing/expected_surfaces=<n>            expected number of closed surfaces (default -1: no check)" << std::endl;
      std::cout << "\tmeshing/expected_genus=<g>               expected genus of every surface, e.g. 0 (default -1: no check)" << std::endl;
      std::cout << "\t If a check fails, the mesh is written, the reason is printed on stderr and the exit code is 2" << std::endl;
      std::cout << "THIN WALLS (section [meshing] of the data file, or on the command line):" << std::endl;
      std::cout << "\tmeshing/thin_wall_thickness=<T>         0 (default): off; walls thinner than T get smaller elements;" << std::endl;
      std::cout << "\tmeshing/thin_wall_size=<S>              facet and cell size in these walls" << std::endl;
      std::cout << "MESH OPTIMISATION (section [optimisation] of the data file, or on the command line as section/key=value," << std::endl;
      std::cout << "\t e.g. optimisation/exude_sliver_bound=12; the command line wins; 0 = no limit):" << std::endl;
      std::cout << "\toptimisation/odt=<0|1>                  optimisation/odt_max_iterations=<N>    optimisation/odt_time_limit=<s>" << std::endl;
      std::cout << "\toptimisation/lloyd=<0|1>                optimisation/lloyd_max_iterations=<N>  optimisation/lloyd_time_limit=<s>" << std::endl;
      std::cout << "\toptimisation/perturb=<0|1>              optimisation/perturb_sliver_bound=<deg> optimisation/perturb_time_limit=<s>" << std::endl;
      std::cout << "\toptimisation/exude=<0|1>                optimisation/exude_sliver_bound=<deg>  optimisation/exude_time_limit=<s>" << std::endl;
      std::cout << "\t time limits are wall-clock time: if one is reached the mesh may not be repeatable (a warning is printed)" << std::endl;
      std::cout<<"NOTE:"<<std::endl;
      std::cout<<"\t The flags -seg_dir, -seg_name, -mesh_dir, -mesh_name, -out_dir, -out_name are optional aruments,\n\t they overwrite those specified in the data file (used, for example, to use meshtools3d within a script)"<<std::endl;
      exit(0);
  }

  std::cout << "Reading parameter file..." << '\n';
  std::string seg_dir            = params.getString("segmentation/seg_dir",".");
  std::string seg_name           = params.getString("segmentation/seg_name","image.inr");
  bool mesh_from_segmentation    = params.getBool("segmentation/mesh_from_segmentation",true);
  bool boundary_relabeling       = params.getBool("segmentation/boundary_relabeling",true);
  bool readTheMesh               = params.getBool("meshing/readTheMesh",false);

  std::string mesh_dir           = params.getString("meshing/mesh_dir","./");
  std::string mesh_name          = params.getString("meshing/mesh_name","mesh");


  FaceNumericalType fangle      = params.getDouble("meshing/facet_angle",30.0);
  FaceNumericalType fsize       = params.getDouble("meshing/facet_size",0.8);
  FaceNumericalType fapprox     = params.getDouble("meshing/facet_distance",4.0);
  CellNumericalType cR_E_ratio  = params.getDouble("meshing/cell_rad_edge_ratio",2.0);
  CellNumericalType csize       = params.getDouble("meshing/cell_size",1.0);

  std::string out_dir        = params.getString("output/outdir",".");
  std::string out_name       = params.getString("output/name","imgmesh");
  bool eval_thickness        = params.getBool("others/eval_thickness",false);
  bool swapregions           = params.getBool("others/swapregions",false);
  bool out_medit             = params.getBool("output/out_medit",false);
  bool out_carp              = params.getBool("output/out_carp",false);
  // .lon holds placeholder fibres; 0: do not write it
  const bool out_lon         = params.getBool("output/out_lon",true);
  bool out_carp_binary       = params.getBool("output/out_carp_binary",false);
  bool out_vtk               = params.getBool("output/out_vtk",false);
  bool out_vtk_binary        = params.getBool("output/out_vtk_binary",false);
  bool out_potential         = params.getBool("output/out_potential",false);
  bool debug_output          = params.getBool("output/debug_output",false);
  size_t debug_frequency     = static_cast<size_t>(params.getInt("output/debug_frequency",100000));

  double rescaling           = params.getDouble("meshing/rescaleFactor",1.0);

  std::cout << "Checking for command line flags..." << '\n';
  seg_dir  = command_line.follow(seg_dir, 2,  "-seg_dir","--segmentation_directory");
  seg_name = command_line.follow(seg_name, 2,  "-seg_name","--segmentation_name");

  mesh_dir  = command_line.follow(mesh_dir, 2,  "-mesh_dir","--mesh_directory");
  mesh_name = command_line.follow(mesh_name, 2,  "-mesh_name","--mesh_basename");

  if(!readTheMesh)
  { // check for read mesh command line flag
      readTheMesh = command_line.search(2, "-meshr", "--read_the_mesh");
  }

  out_dir  = command_line.follow(out_dir, 2,  "-out_dir","--output_directory");
  out_name = command_line.follow(out_name, 2,  "-out_name","--output_name");

  bool verbose = command_line.search(2, "-v","--verbose");

#ifdef CGAL_LINKED_WITH_TBB
  int numThreads = 1;
  char * nthr=NULL;
  nthr = getenv("TBB_NUM_THREADS");
  if (nthr != NULL)
    numThreads = atoi(nthr);
  if ((nthr == NULL) || (numThreads == 0)) {
    numThreads = 1;
    std::cout << "TBB_NUM_THREADS not set; nb of threads is: "
              << numThreads
              << " (default)"
              << std::endl;
    std::cout << "run\n\texport TBB_NUM_THREADS=<N>\nto use more cores" << '\n';
  } else {
    std::cout << "nb of threads is: " << numThreads << std::endl;
  }
  // limits the threads of TBB until the end of main
  tbb::global_control threadLimit(tbb::global_control::max_allowed_parallelism, static_cast<size_t>(numThreads));
  nthr=NULL;
#endif

  Mesh CarpMesh;
  INRreader Segmentation;

  // create the output dir (an existing one is fine)
  std::string dirError;
  if(!Directory::create(out_dir, dirError))
  {
    std::cerr<<"Problem in creating the directory "<<out_dir<<": "<<dirError<<std::endl;
    exit(1);
  }
  PhaseTimesType phases;
  Chrono chrono;
  const MeshOptimisationOptions optOptions(params);
  // 0: sequential meshing, repeatable; 1: parallel meshing with TBB, not repeatable
  bool parallel_meshing = (params.getInt("meshing/parallel", 0)!=0);
#ifndef CGAL_LINKED_WITH_TBB
  if(parallel_meshing)
  {
    std::cerr<<"WARNING: meshing/parallel = 1 ignored: meshtools3d was built without TBB"<<std::endl;
    parallel_meshing=false;
  }
#endif
  // 1: initial points in each connected region of the image (only with
  // mesh_from_segmentation = 1); 0 (default): CGAL's default initial points,
  // and per region only if they give an empty mesh
  const bool initialPointsPerRegion = params.getBool("meshing/initial_points_per_region", false);
  const int initialPointsMinVoxels = params.getInt("meshing/initial_points_min_voxels", 100);
  // Removes a few tetrahedra to open the pinches that CGAL leaves (0 = off)
  const bool fixPinches = params.getBool("meshing/fix_pinches", false);
  // Labels of the solid for the topology check and fix_pinches, e.g. "2 103"
  // (blood pools left out); empty (default): all the tetrahedra
  std::vector<int> topologyTags;
  {
    // commas or spaces between the labels: "2,103" needs no quotes
    std::string tagText = params.getString("meshing/topology_tags", "");
    std::replace(tagText.begin(), tagText.end(), ',', ' ');
    std::istringstream tagList(tagText);
    int tag=0;
    while(tagList>>tag)
    {
      topologyTags.push_back(tag);
    }
  }
  // Expected topology of the solid (-1 = no check): if the mesh differs, it
  // is written, the reason goes to stderr and the exit code is 2
  const int expectedSolids   = params.getInt("meshing/expected_solids", -1);
  const int expectedSurfaces = params.getInt("meshing/expected_surfaces", -1);
  const int expectedGenus    = params.getInt("meshing/expected_genus", -1);
  MeshTopology topology;
  // Smaller elements where the wall is thin (0 = off)
  const double thinWallThickness = params.getDouble("meshing/thin_wall_thickness", 0.0);
  const double thinWallSize      = params.getDouble("meshing/thin_wall_size", 0.0);
  if( (thinWallThickness>0.0) && (thinWallSize<=0.0) )
  {
    std::cerr<<"ERROR: meshing/thin_wall_thickness needs meshing/thin_wall_size > 0"<<std::endl;
    exit(1);
  }
  ThinWallMap thinWalls;
  if(!readTheMesh)
  {
    std::cout<<"Meshing: "<<(parallel_meshing ? "parallel (TBB); the mesh changes from run to run" : "sequential")<<std::endl;
    optOptions.print(std::cout);
  }
  //If mesh is read, no need to generate it
  if(!readTheMesh)
  {
      std::string imageName=seg_dir+"/"+seg_name;
      const std::string meditFileName=out_dir+"/"+out_name+".mesh";
      std::cout << "Reading image in path: " << imageName << '\n';
      if(mesh_from_segmentation)   // CGAL reads segmentation with labels and mesh it
      {
          CGAL::Image_3 image1;
          chrono.start();
          const bool image_ok = image1.read(imageName.c_str());
          recordPhase("image read", chrono, phases);
          if(!image_ok)
          {
              std::cerr<<"ERROR: IMAGE NOT READ"<<std::endl;
              exit(1);
          }
          convertLabelsToUint8(image1);
          chrono.start();
          const Mesh_domain domain = Mesh_domain::create_labeled_image_mesh_domain(image1);
          recordPhase("domain build", chrono, phases);
          if(thinWallThickness>0.0)
          {
            buildThinWallMap(image1, 0.0, thinWallThickness, thinWallSize, thinWalls, phases);
          }
#ifdef CGAL_LINKED_WITH_TBB
          if(parallel_meshing)
          {
            meshDomain<C3t3_parallel>(domain, fangle, fsize, fapprox, cR_E_ratio, csize, thinWalls, thinWallSize, &image1, initialPointsPerRegion, static_cast<size_t>(std::max(initialPointsMinVoxels,1)), fixPinches, topologyTags, optOptions,
                            true, out_medit, meditFileName, CarpMesh, phases, topology);
          }
          else
#endif
          {
            meshDomain<C3t3>(domain, fangle, fsize, fapprox, cR_E_ratio, csize, thinWalls, thinWallSize, &image1, initialPointsPerRegion, static_cast<size_t>(std::max(initialPointsMinVoxels,1)), fixPinches, topologyTags, optOptions,
                            true, out_medit, meditFileName, CarpMesh, phases, topology);
          }
      } // Segmentation is read by INRreader; mesh domain implemented through a function wrapper with no labels
      else
      {
          chrono.start();
          Segmentation.readSegmentation(imageName);
          recordPhase("segmentation read", chrono, phases);
          chrono.start();
          const Mesh_domain domain = createSegmentationDomain(Segmentation);
          recordPhase("domain build", chrono, phases);
          if(thinWallThickness>0.0)
          {
            buildThinWallMap(Segmentation, 0.5, thinWallThickness, thinWallSize, thinWalls, phases);
          }
#ifdef CGAL_LINKED_WITH_TBB
          if(parallel_meshing)
          {
            meshDomain<C3t3_parallel>(domain, fangle, fsize, fapprox, cR_E_ratio, csize, thinWalls, thinWallSize, NULL, false, 1, fixPinches, topologyTags, optOptions,
                            false, out_medit, meditFileName, CarpMesh, phases, topology);
          }
          else
#endif
          {
            meshDomain<C3t3>(domain, fangle, fsize, fapprox, cR_E_ratio, csize, thinWalls, thinWallSize, NULL, 0, 1, fixPinches, topologyTags, optOptions,
                            false, out_medit, meditFileName, CarpMesh, phases, topology);
          }
      }
  } //end if on not read mesh
  else
  {
          std::string meshFile=mesh_dir+"/"+mesh_name;
          std::cout << "Reading mesh file: " << meshFile << '\n';
          chrono.start();
          CarpMesh.readFromFile(meshFile);
          recordPhase("mesh read", chrono, phases);
  }


  // if mesh is read, it still has its boundary and so on (boundary extracted from reading); also, no need of rescaling
  Chrono chrono2;
  if(!readTheMesh)
  {
      std::cout<<"pre-processing..."<<std::endl;
      chrono2.start();
      CarpMesh.preprocessingOperations();
      recordPhase("pre-processing", chrono2, phases);
      std::cout<<"boundary extraction..."<<std::endl;
      chrono2.start();
      if(!mesh_from_segmentation)
      {
        CarpMesh.extractBoundary(true);
      }
      else
      {
        CarpMesh.extractBoundary();
      }
      recordPhase("boundary extraction", chrono2, phases);

      if(!mesh_from_segmentation)
      {
        // HERE GOES RELABELING
        // NB: AT this point algorthm expects that tria are defined
        // and that have the same label of the tetra they belongs to
        // If you are here, all of your tetra have a label = 1, since
        // you used a un-labeled segmentation
        // Perhaps it is worth to discard tetra label at this point
        std::cout<<"Re-apply labels on triangles"<<std::endl;
        chrono2.start();
        Segmentation.createBoundingBoxes();
        const INRreader::BboxMapType & bboxmap=Segmentation.bboxlabels();
        for(INRreader::BboxMapCIterType mapit=bboxmap.begin(); mapit!=bboxmap.end(); ++mapit)
        {
          std::cout<<"Relabeling region "<<mapit->first<<std::endl;
          Mesh::IDsetType candidateSet=CarpMesh.extractTrianglesFromBBOX((mapit->second).bbox());
          for(Mesh::IDiteratorType tr_it=candidateSet.begin(); tr_it!=candidateSet.end(); ++tr_it)
          {
              std::vector<double> cgT=CarpMesh.TriaCentroid(*tr_it);
              std::vector<double> voxval=Segmentation.interpolatedNonZeroVoxelValue(cgT);
              int regionLabel=static_cast<int>(voxval[0]);
              CarpMesh.Tri(*tr_it).regionLabel=regionLabel;
          }
        }
        recordPhase("triangle relabeling", chrono2, phases);
      }
      CarpMesh.meshRescaling(rescaling); //rescale the whole mesh; not on output. So output of rescaling is 1 now
  }// end mesh is not read

  if(boundary_relabeling)
  {
      std::cout<<"boundary re-labeling..."<<std::endl;
      chrono2.start();
      CarpMesh.evalBoundaryLabels(debug_output,out_dir,debug_frequency);
      CarpMesh.writeBoundaryLabels(out_dir, out_name);
      recordPhase("boundary re-labeling", chrono2, phases);
  }
  else
  {
      std::cout<<"no boundary re-labeling for his mesh"<<std::endl<<std::flush;
  }


  if((out_carp) && (!readTheMesh))
  {
      chrono2.start();
      std::string cfileoutName=out_dir+"/"+out_name;
      CarpMesh.writeCarpMesh(cfileoutName,out_carp_binary,1.0,out_lon);
      recordPhase("carp output", chrono2, phases);
  }


  VtkWriter writerVTK(& CarpMesh, out_vtk_binary);
  if(out_vtk)
  {
    chrono2.start();
    writerVTK.setOutputDir(out_dir);
    writerVTK.setPrefixName(out_name);
    writerVTK.openFileForOutput();
    std::vector<double> meshLabels = CarpMesh.copyLabelVectorForVTKOutput();
    writerVTK.writeVariable(meshLabels, "region_labels",VtkWriter::Scalar);
    meshLabels.clear();
    recordPhase("vtk output", chrono2, phases);
  }

  //here I free some variables
  CarpMesh.unsetBoundaryLabels();

  if(eval_thickness)
  {

    ThicknessEvaluation ThicknessCompute(params, &CarpMesh );
    bool usr_algorithm = command_line.search(2, "-thickalgo", "--thickness-algorithm");
    if(usr_algorithm)
    {
        int test_chr = command_line.follow(1, 2, "-thickalgo", "--thickness-algorithm");
        std::cout << "Algorithm: " << test_chr << '\n';
        ThicknessCompute.set_algorithm(test_chr);
    }

    if(swapregions)
    {
        // to assign the thickness at the epicardium, swap the values of the potential
        ThicknessCompute.setBCValue(CarpMesh.Endocardium(), 1.0);
        ThicknessCompute.setBCValue(CarpMesh.Epicardium(), 0.0);
    }
    else
    {
          ThicknessCompute.setBCValue(CarpMesh.Endocardium(), 0.0);
          ThicknessCompute.setBCValue(CarpMesh.Epicardium(), 1.0);
    }

    chrono2.start();
    ThicknessCompute.solve();
    recordPhase("laplace solve", chrono2, phases);
    chrono2.start();
    if(ThicknessCompute.algorithm()!=static_cast<unsigned char>(2)  )
    {
      CarpMesh.initializeConnectivities();
    }

    ThicknessCompute.evalThickness();
    recordPhase("thickness evaluation", chrono2, phases);
    chrono2.start();
    std::string cfileoutName=out_dir+"/"+out_name;
    ThicknessCompute.writeElementGradient(cfileoutName);
    CarpMesh.writeTetraCentroids(cfileoutName);
    CarpMesh.writeTris(cfileoutName);
    if(out_potential)
    {
      if(out_vtk)
      {
        writerVTK.writeVariable(ThicknessCompute.sol(), "potential_func",VtkWriter::Scalar);
      }
      else
      {
        if(out_carp || !out_vtk)
        {
          ThicknessCompute.writeSolution(out_dir+"/"+out_name);
        }
      }
    }

    if(out_vtk)
    {
      writerVTK.writeVariable(ThicknessCompute.thickness(), "Thickness",VtkWriter::Scalar);
    }

   if(out_carp || !out_vtk)
   {
      ThicknessCompute.writeThickness(out_dir+"/"+out_name);
   }
   recordPhase("thickness output", chrono2, phases);
  }// end if on eval thickness

  if(out_vtk)
  {
    writerVTK.CloseFile();
  }

  totalChrono.stop();
  printPhaseSummary(phases, totalChrono.elapsedSeconds());

  // expected topology: checked at the end, so that all the outputs are written
  if(!readTheMesh)
  {
    std::ostringstream reasons;
    if( (expectedSolids>=0) && (topology.nbSolids()!=static_cast<size_t>(expectedSolids)) )
    {
      reasons<<"; "<<topology.nbSolids()<<" solids, expected "<<expectedSolids;
    }
    if( (expectedSurfaces>=0) && (topology.nbSurfaces()!=static_cast<size_t>(expectedSurfaces)) )
    {
      reasons<<"; "<<topology.nbSurfaces()<<" closed surfaces, expected "<<expectedSurfaces;
    }
    if(expectedGenus>=0)
    {
      const std::vector<long> & euler = topology.surfaceEuler();
      for(size_t i=0; i<euler.size(); i++)
      {
        if(euler[i]!=2-2*static_cast<long>(expectedGenus))
        {
          reasons<<"; surface "<<i+1;
          if(euler[i]%2==0)
          {
            reasons<<" genus "<<(2-euler[i])/2<<", expected "<<expectedGenus;
          }
          else
          {
            reasons<<" has defects (Euler characteristic "<<euler[i]<<")";
          }
        }
      }
    }
    if(!reasons.str().empty())
    {
      std::cerr<<"TOPOLOGY CHECK FAILED:"<<reasons.str().substr(1)<<" (mesh written)"<<std::endl;
      return 2;
    }
  }
  return 0;


}
