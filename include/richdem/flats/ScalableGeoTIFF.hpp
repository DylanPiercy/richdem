#pragma once

#include <richdem/common/DiskArray.hpp>
#include <richdem/flats/ScalableFlats.hpp>

#ifdef USEGDAL
#include <gdal_priv.h>
#include <cpl_string.h>

#include <iostream>
#include <memory>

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

template<class Function>
void RasterBlocks(Grid grid,Function function){
  constexpr int tile=512;
  for(int64_t y=0;y<grid.height;y+=tile)
  for(int64_t x=0;x<grid.width;x+=tile)
    function(static_cast<int>(x),static_cast<int>(y),
      static_cast<int>(std::min<int64_t>(tile,grid.width-x)),
      static_cast<int>(std::min<int64_t>(tile,grid.height-y)));
}

template<class Work>
void ReadElevations(GDALDataset &source,Work &work){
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
  });
}

template<class Work>
void WriteResolved(GDALDataset &source,const Work &work,const fs::path &output,double increment,bool validate=false,const std::string &compression="none"){
  // Publish the GeoTIFF only after all writes have succeeded.
  TemporaryFolder staging(fs::absolute(output).parent_path());
  const auto temporary=staging.path()/"result.tif";
  auto result=CreateDEM(temporary,work.grid,source,compression);
  RasterBlocks(work.grid,[&](int x,int y,int w,int h){
    std::vector<double> block(static_cast<size_t>(w)*h);
    for(int r=0;r<h;++r)
    for(int c=0;c<w;++c){
      const Index p=static_cast<Index>(y+r)*work.grid.width+x+c;
      const double z=work.resolved(p,increment);
      if(!std::isfinite(z) || (z==work.nodata)!=(work.elevations[p]==work.nodata))
        throw std::runtime_error("Flat resolution produced invalid elevation or NoData.");
      if(validate && work.elevations[p]!=work.nodata){
        bool drains=work.grid.edge(p);
        work.grid.neighbours(p,[&](Index n){
          if(work.elevations[n]==work.nodata){drains=true;return;}
          const double neighbour=work.resolved(n,increment);
          drains=drains || neighbour<z;
          if(work.elevations[n]>work.elevations[p] && neighbour<=z)
            throw std::runtime_error("Flat gradient would reverse an existing terrain slope.");
        });
        if(!drains) throw std::runtime_error("Unresolved interior flat or depression.");
      }
      block[static_cast<size_t>(r)*w+c]=z;
    }
    if(result->GetRasterBand(1)->RasterIO(GF_Write,x,y,w,h,block.data(),w,h,GDT_Float64,0,0)!=CE_None)
      throw std::runtime_error("Could not write resolved elevation block.");
  });
  CPLErrorReset();
  result.reset();
  if(CPLGetLastErrorType()>=CE_Failure) throw std::runtime_error("Could not close resolved GeoTIFF.");
  fs::rename(temporary,output);
}

inline void ResolveShared(const fs::path &input,const fs::path &output,const fs::path &directory,
                          double increment,int tile,Execution execution={},bool validate=false,const std::string &compression="none"){
  auto source=OpenDEM(input);
  const Grid grid=Geometry(*source);
  std::unique_ptr<Workspace<DiskArray>> work;
  if(execution.leader()){
    work=std::make_unique<Workspace<DiskArray>>(grid,NoData(*source),directory,true,tile,execution);
    std::cout<<"Reading disk-backed DEM..."<<std::endl;
    ReadElevations(*source,*work);
  }
  execution.sync();
  if(!execution.leader())
    work=std::make_unique<Workspace<DiskArray>>(grid,NoData(*source),directory,false,tile,execution);
  execution.sync();
  work->run();
  if(execution.leader()){
    std::cout<<"Saving resolved DEM..."<<std::endl;
    WriteResolved(*source,*work,output,increment,validate,compression);
  }
  work.reset();
  execution.sync();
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
}

}
}
#endif
