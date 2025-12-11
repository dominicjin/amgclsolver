#include <amgcl/mpi/make_solver.hpp>
#include <amgcl/mpi/amg.hpp>
#include <amgcl/mpi/coarsening/smoothed_aggregation.hpp>
#include <amgcl/mpi/coarsening/runtime.hpp>
#include <amgcl/mpi/relaxation/spai0.hpp>
#include <amgcl/mpi/relaxation/runtime.hpp>
#include <amgcl/mpi/solver/bicgstab.hpp>
#include <amgcl/mpi/solver/runtime.hpp>
#include <amgcl/mpi/distributed_matrix.hpp>
#include <amgcl/io/binary.hpp>
#include <amgcl/profiler.hpp>
// #if defined(AMGCL_HAVE_PARMETIS)
// #  include <amgcl/mpi/partition/parmetis.hpp>
// #elif defined(AMGCL_HAVE_SCOTCH)
// #  include <amgcl/mpi/partition/ptscotch.hpp>
// #endif

#include <amgcl/backend/builtin.hpp>
#include <amgcl/adapter/crs_tuple.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/coarsening/runtime.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <amgcl/relaxation/runtime.hpp>
#include <amgcl/solver/bicgstab.hpp>
#include <amgcl/solver/runtime.hpp>

#include <vector>

