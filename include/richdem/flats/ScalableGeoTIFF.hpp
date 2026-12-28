#pragma once

#include <richdem/common/DiskArray.hpp>
#include <richdem/flats/ResolvedBlock.hpp>

#ifdef USEGDAL
#include <gdal_priv.h>
#include <cpl_string.h>

#include <cstdlib>
#include <iostream>
#include <memory>
#include <sys/resource.h>

namespace richdem {
namespace scalable {

using DatasetPtr=std::unique_ptr<GDALDataset,decltype(&GDALClose)>;

inline DatasetPtr OpenDEM(const fs::path &path){
  DatasetPtr source(static_cast<GDALDataset*>(GDALOpen(path.c_str(),GA_ReadOnly)),GDALClose);
  if(!source || source->GetRasterCount()!=1) throw std::runtime_error("Expected a single-band DEM: "+path.string());
  int valid=0;
  const double nodata=source->GetRasterBand(1)->GetNoDataValue(&valid);
  if(!valid || !std::isfinite(nodata)) throw std::runtime_error("Expected finite numeric NoData.");
  return source;
}

inline Grid Geometry(GDALDataset &source){return {source.GetRasterXSize(),source.GetRasterYSize()};}
inline double NoData(GDALDataset &source){return source.GetRasterBand(1)->GetNoDataValue();}

inline void CopyMetadata(GDALDataset &source,GDALDataset &target){
  double transform[6];
  if(source.GetGeoTransform(transform)==CE_None && target.SetGeoTransform(transform)!=CE_None)
    throw std::runtime_error("Could not write DEM geotransform.");
  if(target.SetProjection(source.GetProjectionRef())!=CE_None ||
     target.SetMetadata(source.GetMetadata())!=CE_None ||
     target.GetRasterBand(1)->SetNoDataValue(NoData(source))!=CE_None)
    throw std::runtime_error("Could not write DEM metadata.");
}

inline DatasetPtr CreateDEM(const fs::path &path,Grid grid,GDALDataset &source,const std::string &compression="none"){
  auto *driver=GetGDALDriverManager()->GetDriverByName("GTiff");
  if(!driver) throw std::runtime_error("GDAL GeoTIFF driver unavailable.");
  char **options=nullptr;
  options=CSLSetNameValue(options,"BIGTIFF","IF_SAFER");
  options=CSLSetNameValue(options,"TILED","YES");
  options=CSLSetNameValue(options,"COMPRESS",compression.c_str());
  DatasetPtr result(driver->Create(path.c_str(),grid.width,grid.height,1,GDT_Float64,options),GDALClose);
  CSLDestroy(options);
  if(!result) throw std::runtime_error("Cannot create DEM: "+path.string());
  CopyMetadata(source,*result);
  return result;
}

inline int ParseIOBlockSize(const std::string &value){
  size_t parsed=0;
  const int size=std::stoi(value,&parsed);
  if(parsed!=value.size() || size<16 || size>2048)
    throw std::invalid_argument("Raster I/O block size must be between 16 and 2048.");
  return size;
}

inline int RasterIOBlockSize(){
  const char *value=std::getenv("RICHDEM_IO_BLOCK_SIZE");
  return value?ParseIOBlockSize(value):512;
}

template<class Function>
void RasterBlocks(Grid grid,Function function){
  const int tile=RasterIOBlockSize();
  for(int64_t y=0;y<grid.height;y+=tile)
  for(int64_t x=0;x<grid.width;x+=tile)
    function(static_cast<int>(x),static_cast<int>(y),
      static_cast<int>(std::min<int64_t>(tile,grid.width-x)),
      static_cast<int>(std::min<int64_t>(tile,grid.height-y)));
}

template<class Work>
void ReadElevations(GDALDataset &source,Work &work){
  Progress progress("Reading disk-backed DEM",true);
  Index completed=0;
  RasterBlocks(work.grid,[&](int x,int y,int w,int h){
    std::vector<double> block(static_cast<size_t>(w)*h);
    if(source.GetRasterBand(1)->RasterIO(GF_Read,x,y,w,h,block.data(),w,h,GDT_Float64,0,0)!=CE_None)
      throw std::runtime_error("Could not read DEM block.");
    for(int r=0;r<h;++r)
    for(int c=0;c<w;++c){
      const double z=block[static_cast<size_t>(r)*w+c];
      if(!std::isfinite(z)) throw std::runtime_error("Non-finite elevation.");
      work.elevations[static_cast<Index>(y+r)*work.grid.width+x+c]=z;
    }
    completed+=static_cast<Index>(w)*h;
    progress.update(completed,work.grid.size,"cells");
  });
  progress.finish();
}

template<class Work>
void WriteResolved(GDALDataset &source,const Work &work,const fs::path &output,double increment,bool validate=false,const std::string &compression="none"){
  const auto &execution=work.execution;
  Progress progress("Writing and validating resolved DEM",execution.leader());
  Index completed=0;
  std::unique_ptr<TemporaryFolder> staging;
  DatasetPtr result(nullptr,GDALClose);
  fs::path temporary;
  if(execution.leader()){
    staging=std::make_unique<TemporaryFolder>(fs::absolute(output).parent_path());
    temporary=staging->path()/"result.tif";
    result=CreateDEM(temporary,work.grid,source,compression);
  }
  using Clock=std::chrono::steady_clock;
  double calculation_seconds=0,receive_seconds=0,write_seconds=0;
  const TileGrid blocks(work.grid,RasterIOBlockSize());
  // Each rank computes one independent block per batch. Only rank zero writes
  // the GeoTIFF, in raster order, keeping memory bounded and GDAL single-writer.
  for(Index base=0;base<blocks.size();base+=execution.ranks){
    const Index index=base+execution.rank;
    if(index<blocks.size()){
      const auto calculation_start=Clock::now();
      auto block=CalculateResolvedBlock(work,blocks[index],increment,validate);
      calculation_seconds+=std::chrono::duration<double>(Clock::now()-calculation_start).count();
      if(!execution.leader()){
        execution.send_block(block.data(),static_cast<int>(block.size()));
      } else {
        for(int rank=0;rank<execution.ranks && base+rank<blocks.size();++rank){
          const auto [x,y,w,h]=blocks[base+rank];
          if(rank){
            block.resize(static_cast<size_t>(w)*h);
            const auto receive_start=Clock::now();
            execution.receive_block(block.data(),static_cast<int>(block.size()),rank);
            receive_seconds+=std::chrono::duration<double>(Clock::now()-receive_start).count();
          }
          const auto write_start=Clock::now();
          if(result->GetRasterBand(1)->RasterIO(GF_Write,x,y,w,h,block.data(),w,h,GDT_Float64,0,0)!=CE_None)
            throw std::runtime_error("Could not write resolved elevation block.");
          write_seconds+=std::chrono::duration<double>(Clock::now()-write_start).count();
          completed+=static_cast<Index>(w)*h;
          progress.update(completed,work.grid.size,"cells");
        }
      }
    }
  }
  struct rusage usage{};
  getrusage(RUSAGE_SELF,&usage);
  LogEvent("flat_resolver","Output rank "+std::to_string(execution.rank),"metric","debug",
           "Calculation and validation; peak RSS KiB: "+std::to_string(usage.ru_maxrss),calculation_seconds);
  // All blocks must pass worker validation before publishing.
  execution.sync();
  if(execution.leader()){
    LogEvent("flat_resolver","Coordinator calculation and validation","metric","info","elapsed",calculation_seconds);
    LogEvent("flat_resolver","Coordinator waiting for worker blocks","metric","info","elapsed",receive_seconds);
    LogEvent("flat_resolver","GeoTIFF block writes (including GDAL compression)","metric","info","elapsed",write_seconds);
    Progress close("Closing and publishing resolved GeoTIFF",true);
    CPLErrorReset();
    result.reset();
    if(CPLGetLastErrorType()>=CE_Failure) throw std::runtime_error("Could not close resolved GeoTIFF.");
    fs::rename(temporary,output);
    close.finish();
  }
  progress.finish();
}

inline void ResolveShared(const fs::path &input,const fs::path &output,const fs::path &directory,
                          double increment,int tile,Execution execution={},bool validate=false,const std::string &compression="none"){
  auto source=OpenDEM(input);
  const Grid grid=Geometry(*source);
  std::unique_ptr<Workspace<DiskArray>> work;
  if(execution.leader()){
    std::cout<<"[Flat Resolver] Grid: "<<grid.width<<" x "<<grid.height
             <<" ("<<grid.size<<" cells), "<<execution.ranks<<" ranks, scratch: "<<directory<<std::endl;
    Progress allocation("Allocating disk-backed arrays",true);
    work=std::make_unique<Workspace<DiskArray>>(grid,NoData(*source),directory,true,tile,execution);
    allocation.finish();
    ReadElevations(*source,*work);
  }
  execution.sync();
  Progress mapping("Mapping shared arrays on workers",execution.leader());
  if(!execution.leader())
    work=std::make_unique<Workspace<DiskArray>>(grid,NoData(*source),directory,false,tile,execution);
  execution.sync();
  mapping.finish();
  Progress resolution("Resolving flats",execution.leader());
  work->run();
  resolution.finish();
  WriteResolved(*source,*work,output,increment,validate,compression);
  Progress unmapping("Unmapping shared arrays",execution.leader());
  work.reset();
  execution.sync();
  unmapping.finish();
}

inline void CheckDisk(const fs::path &input,const fs::path &output,const fs::path &scratch){
  auto source=OpenDEM(input);
  const Grid grid=Geometry(*source);
  RequireDisk(scratch,CheckedBytes(grid.size,60,128ULL*1024*1024));
  RequireDisk(fs::absolute(output).parent_path(),CheckedBytes(grid.size,8,64ULL*1024*1024));
}

inline void ResolveDisk(const fs::path &input,const fs::path &output,const fs::path &scratch,double increment,int tile=1024,bool validate=false,const std::string &compression="none"){
  CheckDisk(input,output,scratch);
  TemporaryFolder directory(scratch);
  ResolveShared(input,output,directory.path(),increment,tile,{},validate,compression);
  Progress cleanup("Cleaning flat resolver scratch",true);
  fs::remove_all(directory.path());
  cleanup.finish();
}

}
}
#endif
