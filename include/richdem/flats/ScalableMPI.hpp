#pragma once

#include <richdem/flats/ScalableGeoTIFF.hpp>

#if defined(USEGDAL) && defined(RICHDEM_FLATS_MPI)
#include <mpi.h>

namespace richdem {
namespace scalable {

inline void MPIBarrier(){MPI_Barrier(MPI_COMM_WORLD);}

// Only the coordinator writes GDAL output; workers send bounded blocks.
inline void MPISendBlock(const double *data,int count){
  MPI_Send(data,count,MPI_DOUBLE,0,71,MPI_COMM_WORLD);
}
inline void MPIReceiveBlock(double *data,int count,int rank){
  MPI_Recv(data,count,MPI_DOUBLE,rank,71,MPI_COMM_WORLD,MPI_STATUS_IGNORE);
}

inline int ResolveMPI(int &argc,char **&argv,const fs::path &input,const fs::path &output,
                      const fs::path &scratch,double increment,int tile,bool validate,const std::string &compression){
  int provided=0;
  MPI_Init_thread(&argc,&argv,MPI_THREAD_FUNNELED,&provided);
  try {
    if(provided<MPI_THREAD_FUNNELED) throw std::runtime_error("MPI thread support unavailable.");
    Execution execution;
    MPI_Comm_rank(MPI_COMM_WORLD,&execution.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&execution.ranks);
    execution.barrier=MPIBarrier;
    execution.send_block=MPISendBlock;
    execution.receive_block=MPIReceiveBlock;

    // POSIX mappings and lock-free atomics share one coherent addressable
    // filesystem cache on a single host. Do not pretend to support cluster nodes.
    MPI_Comm local;
    MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,&local);
    int local_size=0;
    MPI_Comm_size(local,&local_size);
    MPI_Comm_free(&local);
    if(local_size!=execution.ranks)
      throw std::runtime_error("Disk-backed MPI flat resolution currently requires a single host.");
    static_assert(__atomic_always_lock_free(sizeof(Index),nullptr),"64-bit atomics must be lock-free.");

    std::unique_ptr<TemporaryFolder> directory;
    std::string path;
    if(execution.leader()){
      CheckDisk(input,output,scratch);
      directory=std::make_unique<TemporaryFolder>(scratch);
      path=directory->path().string();
    }
    int length=static_cast<int>(path.size());
    MPI_Bcast(&length,1,MPI_INT,0,MPI_COMM_WORLD);
    path.resize(length);
    MPI_Bcast(path.data(),length,MPI_CHAR,0,MPI_COMM_WORLD);
    ResolveShared(input,output,path,increment,tile,execution,validate,compression);
    Progress cleanup("Cleaning flat resolver scratch",execution.leader());
    directory.reset();
    execution.sync();
    cleanup.finish();
    MPI_Finalize();
    return 0;
  } catch(const std::exception &error){
    std::cerr<<"MPI flat resolution failed: "<<error.what()<<std::endl;
    MPI_Abort(MPI_COMM_WORLD,1);
    return 1;
  }
}

}
}
#endif
