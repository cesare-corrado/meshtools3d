#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Mesh_constant_domain_field_3.h>
#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/make_mesh_3.h>
#include <CGAL/Mesh_3/Construct_initial_points_labeled_image.h>
#include <CGAL/remove_far_points_in_mesh_3.h>
#include <CGAL/Image_3.h>
#include <CGAL/Unique_hash_map.h>
#include "MyImageWrapper.hpp"

// Domain: the same type for the image read by CGAL (labels) and for the
// segmentation read by INRreader (inside/outside, see MyImageWrapper)
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Labeled_mesh_domain_3<K> Mesh_domain;

// Triangulation: sequential meshing is always available and gives the same mesh
// from run to run. With TBB there is also a parallel version (suffix _parallel),
// whose mesh changes from run to run (option meshing/parallel).
typedef CGAL::Mesh_triangulation_3<Mesh_domain>::type Tr;
typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr> C3t3;
#ifdef CGAL_LINKED_WITH_TBB
  typedef CGAL::Mesh_triangulation_3< Mesh_domain,
    CGAL::Kernel_traits<Mesh_domain>::Kernel, // Same as sequential
    CGAL::Parallel_tag                        // Tag to activate parallelism
  >::type Tr_parallel;
  typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr_parallel> C3t3_parallel;
#endif

typedef Tr::Geom_traits::FT 	FaceNumericalType;
typedef Tr::Geom_traits::FT 	CellNumericalType; // in the guide was Tr::FT but compiler says does not name a type
