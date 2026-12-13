#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <cmath>
#include <cfloat>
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

#if defined(_WIN32) || defined(_WIN64)
#include<boost/filesystem.hpp>
#endif


#include<set>
#include<vector>
#include<utility>
#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/task_scheduler_init.h>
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
template<class C3T3, class MeshDomainType, class MeshCriteriaType>
void generateMesh(C3T3 & c3t3, const MeshDomainType & domain, const MeshCriteriaType & criteria,
                  const MeshOptimisationOptions & options, PhaseTimesType & phases)
{
  Chrono chrono;
  CGAL::Mesh_optimization_return_code code;

  std::cout<<"MESHING..."<<std::endl;
  chrono.start();
  c3t3 = CGAL::make_mesh_3<C3T3>(domain, criteria,
                                 CGAL::parameters::no_lloyd(), CGAL::parameters::no_odt(),
                                 CGAL::parameters::no_perturb(), CGAL::parameters::no_exude());
  recordPhase("mesh refinement (incl. initial points)", chrono, phases);
  reportQuality(c3t3, "refinement", phases);

  if(options.odt())
  {
    chrono.start();
    code = CGAL::odt_optimize_mesh_3(c3t3, domain,
                                     CGAL::parameters::time_limit=options.odtTimeLimit(),
                                     CGAL::parameters::max_iteration_number=options.odtMaxIterations());
    recordPhase("odt optimisation", chrono, phases);
    reportOptimiser("odt", code);
    reportQuality(c3t3, "odt", phases);
  }

  if(options.lloyd())
  {
    chrono.start();
    code = CGAL::lloyd_optimize_mesh_3(c3t3, domain,
                                       CGAL::parameters::time_limit=options.lloydTimeLimit(),
                                       CGAL::parameters::max_iteration_number=options.lloydMaxIterations());
    recordPhase("lloyd optimisation", chrono, phases);
    reportOptimiser("lloyd", code);
    reportQuality(c3t3, "lloyd", phases);
  }

  if(options.perturb())
  {
    chrono.start();
    code = CGAL::perturb_mesh_3(c3t3, domain,
                                CGAL::parameters::time_limit=options.perturbTimeLimit(),
                                CGAL::parameters::sliver_bound=options.perturbSliverBound());
    recordPhase("perturb", chrono, phases);
    reportOptimiser("perturb", code);
    reportQuality(c3t3, "perturb", phases);
  }

  if(options.exude())
  {
    chrono.start();
    code = CGAL::exude_mesh_3(c3t3,
                              CGAL::parameters::time_limit=options.exudeTimeLimit(),
                              CGAL::parameters::sliver_bound=options.exudeSliverBound());
    recordPhase("exude", chrono, phases);
    reportOptimiser("exude", code);
    reportQuality(c3t3, "exude", phases);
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
  // new parameters are read with: command line > .par file > default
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
  std::string seg_dir            = param_file("segmentation/seg_dir",".");
  std::string seg_name           = param_file("segmentation/seg_name","image.inr");
  bool mesh_from_segmentation    = param_file("segmentation/mesh_from_segmentation",true);
  bool boundary_relabeling       = param_file("segmentation/boundary_relabeling",true);
  bool readTheMesh               = param_file("meshing/readTheMesh",false);

  std::string mesh_dir           = param_file("meshing/mesh_dir","./");
  std::string mesh_name          = param_file("meshing/mesh_name","mesh");


  FaceNumericalType fangle      = param_file("meshing/facet_angle",30);
  FaceNumericalType fsize       = param_file("meshing/facet_size",0.8);
  FaceNumericalType fapprox     = param_file("meshing/facet_distance",4);
  CellNumericalType cR_E_ratio  = param_file("meshing/cell_rad_edge_ratio",2.0);
  CellNumericalType csize       = param_file("meshing/cell_size",1.0);

  std::string out_dir        = param_file("output/outdir",".");
  std::string out_name       = param_file("output/name","imgmesh");
  bool eval_thickness        = param_file("others/eval_thickness",false);
  bool swapregions           = param_file("others/swapregions",false);
  bool out_medit             = param_file("output/out_medit",false);
  bool out_carp              = param_file("output/out_carp",false);
  bool out_carp_binary       = param_file("output/out_carp_binary",false);
  bool out_vtk               = param_file("output/out_vtk",false);
  bool out_vtk_binary        = param_file("output/out_vtk_binary",false);
  bool out_potential         = param_file("output/out_potential",false);
  bool debug_output          = param_file("output/debug_output",false);
  size_t debug_frequency     = param_file("output/debug_frequency",100000);

  double rescaling           = param_file("meshing/rescaleFactor",1.0);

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
  tbb::task_scheduler_init init(numThreads);
  nthr=NULL;
#endif

  Mesh CarpMesh;
  INRreader Segmentation;

  //create the output dir
#if defined(_WIN32) || defined(_WIN64)
  boost::filesystem::path dir(out_dir);
  bool is_ok=boost::filesystem::create_directories(dir);
  if ( !is_ok)
  {
    std::cerr<<"Problem in creating the directory "<<out_dir<<std::endl;
    exit(1);
  }
#else
  std::string command="mkdir -p "+out_dir;
  int ierr=system(command.c_str());
  if(!ierr==0)
  {
      std::cerr<<"Problem in creating the directory "<<out_dir<<std::endl;
      exit(1);
  }

#endif
  PhaseTimesType phases;
  Chrono chrono;
  const MeshOptimisationOptions optOptions(params);
  if(!readTheMesh)
  {
    optOptions.print(std::cout);
  }
  //If mesh is read, no need to generate it
  if(!readTheMesh)
  {
      std::string imageName=seg_dir+"/"+seg_name;
      std::cout << "Reading image in path: " << imageName << '\n';
      if(mesh_from_segmentation)   // CGAL reads segmentation with labels and mesh it
      {
          C3t3 c3t3;
          CGAL::Image_3 image1;
          chrono.start();
          const bool image_ok = image1.read(imageName.c_str());
          recordPhase("image read", chrono, phases);
          if(image_ok)
          {
              chrono.start();
              Mesh_domain domain(image1);
              recordPhase("domain build", chrono, phases);
              Facet_criteria facet_criteria(fangle, fsize, fapprox);
              Cell_criteria cell_criteria(cR_E_ratio, csize);
              Mesh_criteria criteria(facet_criteria, cell_criteria);
              generateMesh(c3t3, domain, criteria, optOptions, phases);
          }
          else
          {
                std::cerr<<"ERROR: IMAGE NOT READ"<<std::endl;
                exit(1);
          }
          if(out_medit) // print mesh in .mesh format
          {
              chrono.start();
              std::string mfileoutName=out_dir+"/"+out_name+".mesh";
              std::ofstream medit_file(mfileoutName.c_str());
              c3t3.output_to_medit(medit_file);
              medit_file.close();
              recordPhase("medit output", chrono, phases);
          }
          //get the triangulation;
          // Here I need a reference, otherwise when I go to take the tetra vertex
          // these will be not consistent (most of them 0)
          const Tr & triang= c3t3.triangulation();
          size_t nbPt=static_cast<size_t>(triang.number_of_vertices());
          size_t nbTet=static_cast<size_t>(c3t3.number_of_cells_in_complex());
          if(nbPt<3 ||nbTet<1)
          {
              std::cerr<<"Problem with Triangulations, only "<<nbPt<<" Vertices and "<<nbTet<<" Thetraedra"<<std::endl;
              if(!out_medit)
              {
                  std::string mfileoutName=out_dir+"/"+out_name+".mesh";
                  std::ofstream medit_file(mfileoutName.c_str());
                  c3t3.output_to_medit(medit_file);
                  medit_file.close();
              }
              exit(1);
          }
          else
          {
              std::cout<<"Vertices: "<<nbPt<<std::endl;
              std::cout<<"Tetra:    "<<nbTet<<std::endl;
          }
          chrono.start();
          CarpMesh.initializePtVector(nbPt);
          size_t icount=0;
          std::map<Tr::Vertex_handle, size_t> Vertices;
          for (Tr::Finite_vertices_iterator it=triang.finite_vertices_begin(); it != triang.finite_vertices_end(); ++it)
          {
      	      Vertices[it]=icount;
      	      CarpMesh.Pt(icount).x()=it->point().x();
              CarpMesh.Pt(icount).y()=it->point().y();
      	      CarpMesh.Pt(icount).z()=it->point().z();
              for(unsigned char ic=0; ic<3; ic++)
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
          for(unsigned char ic=0; ic<3; ic++)
          {
              CarpMesh.Info().baricenter[ic]=CarpMesh.Info().baricenter[ic]/nbPt;
          }
          //TETRA
          CarpMesh.initializeTetraVector(nbTet);
          icount=0;
          for(Cell_iterator itc = c3t3.cells_in_complex_begin(); itc != c3t3.cells_in_complex_end(); ++itc)
          {
            for(unsigned char iv=0; iv<4; iv++)
            {
              size_t vindex= Vertices.at(itc->vertex(iv)) ;
              CarpMesh.Tet(icount).vertex[iv]=vindex;
            }
            CarpMesh.Tet(icount).regionLabel=static_cast<int>(itc->subdomain_index());
            icount++;
          }
          recordPhase("conversion to Mesh", chrono, phases);
      } // Segmentation is read by INRreader; mesh domain implemented through a function wrapper with no labels
      else
      {
          chrono.start();
          Segmentation.readSegmentation(imageName);
          recordPhase("segmentation read", chrono, phases);
          chrono.start();
          Mesh_domain_manualseg domain(Segmentation);
          recordPhase("domain build", chrono, phases);
          Facet_criteria_manualseg facet_criteria(fangle, fsize, fapprox);
          Cell_criteria_manualseg  cell_criteria(cR_E_ratio, csize);
          Mesh_criteria_manualseg  criteria(facet_criteria, cell_criteria);
          C3t3_manualseg c3t3;
          generateMesh(c3t3, domain, criteria, optOptions, phases);
          if(out_medit) // print mesh in .mesh format
          {
              chrono.start();
              std::string mfileoutName=out_dir+"/"+out_name+".mesh";
              std::ofstream medit_file(mfileoutName.c_str());
              c3t3.output_to_medit(medit_file);
              medit_file.close();
              recordPhase("medit output", chrono, phases);
          }
          //get the triangulation;
          // Here I need a reference, otherwise when I go to take the tetra vertex
          // these will be not consistent (most of them 0)
          //get the triangulation;
          // Here I need a reference, otherwise when I go to take the tetra vertex
          // these will be not consistent (most of them 0)
          const Tr_manualseg & triang= c3t3.triangulation();
          size_t nbPt=static_cast<size_t>(triang.number_of_vertices());
          size_t nbTet=static_cast<size_t>(c3t3.number_of_cells_in_complex());
          if(nbPt<3 ||nbTet<1)
          {
                  std::cerr<<"Problem with Triangulations, only "<<nbPt<<" Vertices and "<<nbTet<<" Thetraedra"<<std::endl;
                  if(!out_medit)
                  {
                      std::string mfileoutName=out_dir+"/"+out_name+".mesh";
                      std::ofstream medit_file(mfileoutName.c_str());
                      c3t3.output_to_medit(medit_file);
                      medit_file.close();
                  }
                  exit(1);
          }
          else
          {
                  std::cout<<"Vertices: "<<nbPt<<std::endl;
                  std::cout<<"Tetra:    "<<nbTet<<std::endl;
          }
          chrono.start();
          CarpMesh.initializePtVector(nbPt);
          size_t icount=0;
          std::map<Tr_manualseg::Vertex_handle, size_t> Vertices;
          for (Tr_manualseg::Finite_vertices_iterator it=triang.finite_vertices_begin(); it != triang.finite_vertices_end(); ++it)
          {
          	      Vertices[it]=icount;
          	      CarpMesh.Pt(icount).x()=it->point().x();
                  CarpMesh.Pt(icount).y()=it->point().y();
          	      CarpMesh.Pt(icount).z()=it->point().z();
                  for(unsigned char ic=0; ic<3; ic++)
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
          for(unsigned char ic=0; ic<3; ic++)
          {
                  CarpMesh.Info().baricenter[ic]=CarpMesh.Info().baricenter[ic]/nbPt;
          }
          //TETRA
          CarpMesh.initializeTetraVector(nbTet);
          icount=0;
          for(Cell_iterator_manualseg itc = c3t3.cells_in_complex_begin(); itc != c3t3.cells_in_complex_end(); ++itc)
          {
                for(unsigned char iv=0; iv<4; iv++)
                {
                  size_t vindex= Vertices.at(itc->vertex(iv)) ;
                  CarpMesh.Tet(icount).vertex[iv]=vindex;
                }
                //CarpMesh.Tet(icount).regionLabel=static_cast<int>(itc->subdomain_index());
                CarpMesh.Tet(icount).regionLabel=static_cast<int>(1); //label =1 by default: this is used as myocardium value
                icount++;
          }
          recordPhase("conversion to Mesh", chrono, phases);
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
      CarpMesh.writeCarpMesh(cfileoutName,out_carp_binary);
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

    ThicknessEvaluation ThicknessCompute(param_file, &CarpMesh );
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
  return 0;


}
