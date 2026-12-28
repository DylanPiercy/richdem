#include <richdem/flats/ScalableGeoTIFF.hpp>

#include <cerrno>
#include <cstdlib>
#include <iostream>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

using namespace richdem;
using namespace richdem::scalable;

#ifdef USEGDAL
#include <vrtdataset.h>

static void Run(std::vector<std::string> args,const fs::path &cwd){
  std::vector<char*> raw;
  for(auto &arg:args) raw.push_back(arg.data());
  raw.push_back(nullptr);
  const pid_t child=fork();
  if(child<0) throw std::runtime_error("Could not launch RichDEM process.");
  if(child==0){
    if(chdir(cwd.c_str())!=0) _exit(126);
    execvp(raw[0],raw.data());
    _exit(127);
  }
  int status=0;
  pid_t finished;
  do {finished=waitpid(child,&status,0);} while(finished<0 && errno==EINTR);
  if(finished<0 || !WIFEXITED(status) || WEXITSTATUS(status)!=0)
    throw std::runtime_error("RichDEM child failed: "+args[0]+
      (finished>=0 && WIFSIGNALED(status)?" (signal "+std::to_string(WTERMSIG(status))+")":
       (finished>=0 && WIFEXITED(status)?" (exit "+std::to_string(WEXITSTATUS(status))+")":"")));
}

static fs::path Executable(const fs::path &relative,const std::string &name){
  const auto directory=fs::canonical("/proc/self/exe").parent_path();
  for(const auto &candidate:{directory/relative/name,directory/name})
    if(fs::is_regular_file(candidate) && access(candidate.c_str(),X_OK)==0) return fs::canonical(candidate);
  throw std::runtime_error("Build or install "+name+" next to the conditioning executable.");
}

static std::vector<double> Read(GDALDataset &source,int x,int y,int w,int h){
  std::vector<double> values(static_cast<size_t>(w)*h);
  if(source.GetRasterBand(1)->RasterIO(GF_Read,x,y,w,h,values.data(),w,h,GDT_Float64,0,0)!=CE_None)
    throw std::runtime_error("Failed to read elevation block.");
  return values;
}

static void Write(GDALDataset &target,int x,int y,int w,int h,std::vector<double> &values){
  if(target.GetRasterBand(1)->RasterIO(GF_Write,x,y,w,h,values.data(),w,h,GDT_Float64,0,0)!=CE_None)
    throw std::runtime_error("Failed to write elevation block.");
}

static void CloseChecked(DatasetPtr &dataset){
  CPLErrorReset();
  dataset.reset();
  if(CPLGetLastErrorType()>=CE_Failure) throw std::runtime_error("GDAL output close failed.");
}

static void VerifyInput(GDALDataset &source){
  double transform[6];
  if(source.GetGeoTransform(transform)!=CE_None || transform[1]<=0 || transform[5]>=0 || transform[2]!=0 || transform[4]!=0)
    throw std::runtime_error("Parallel depression filling requires a north-up georeferenced DEM.");
  const double nodata=NoData(source);
  RasterBlocks(Geometry(source),[&](int x,int y,int w,int h){
    auto values=Read(source,x,y,w,h);
    std::vector<uint8_t> mask(values.size());
    if(source.GetRasterBand(1)->GetMaskBand()->RasterIO(GF_Read,x,y,w,h,mask.data(),w,h,GDT_Byte,0,0)!=CE_None)
      throw std::runtime_error("Could not read input mask.");
    for(size_t i=0;i<values.size();++i)
      if(!std::isfinite(values[i]) || (values[i]==nodata)!=(mask[i]==0) || (mask[i] && values[i]<=nodata))
        throw std::runtime_error("Input has inconsistent NoData or elevations below the NoData marker.");
  });
}

static int TileSize(int length,int tile){
  tile=std::max(500,tile);
  while(length%tile>0 && length%tile<100) ++tile;
  return tile;
}

static fs::path FillToTiles(const fs::path &input,const fs::path &work,int tile,int workers,
                            GDALDataset &source,Grid &padded,int &width,int &height){
  VerifyInput(source);
  const auto grid=Geometry(source);
  fs::path fill_input=input;
  if(grid.width<100 || grid.height<100){
    fill_input=work/"padded.tif";
    auto dest=CreateDEM(fill_input,padded,source);
    if(dest->GetRasterBand(1)->Fill(NoData(source))!=CE_None)
      throw std::runtime_error("Could not pad small DEM.");
    RasterBlocks(grid,[&](int x,int y,int w,int h){auto b=Read(source,x,y,w,h);Write(*dest,x,y,w,h,b);});
    CloseChecked(dest);
  }
  width=TileSize(padded.width,tile);
  height=TileSize(padded.height,tile);
  const auto pattern=work/"filled-%n.tif";
  Run({"mpirun","--oversubscribe","-n",std::to_string(workers+1),
       Executable("../programs/parallel_priority_flood","parallel_pf.exe").string(),
       "one","@evict",fill_input.string(),pattern.string(),"-w",std::to_string(width),"-h",std::to_string(height)},work);
  return pattern;
}

template<class Function>
static void FilledTiles(GDALDataset &source,Grid padded,int width,int height,const fs::path &work,Function consume){
  const Grid grid=Geometry(source);
  double origin[6];
  source.GetGeoTransform(origin);
  for(int64_t y=0;y<padded.height;y+=height)
  for(int64_t x=0;x<padded.width;x+=width){
    const auto name=work/("filled-"+std::to_string(x/width)+"_"+std::to_string(y/height)+".tif");
    auto tile=OpenDEM(name);
    const int tw=std::min<int64_t>(width,padded.width-x),th=std::min<int64_t>(height,padded.height-y);
    double geo[6];
    if(tile->GetRasterXSize()!=tw || tile->GetRasterYSize()!=th || NoData(*tile)!=NoData(source) ||
       tile->GetGeoTransform(geo)!=CE_None)
      throw std::runtime_error("Invalid filled tile: "+name.string());
    for(int k=0;k<6;++k){
      const double expected=origin[k]+(k==0?x*origin[1]:k==3?y*origin[5]:0);
      if(std::abs(expected-geo[k])>1e-9) throw std::runtime_error("Filled tile grid differs from source.");
    }
    if(bool(source.GetSpatialRef())!=bool(tile->GetSpatialRef()) ||
       (source.GetSpatialRef() && !source.GetSpatialRef()->IsSame(tile->GetSpatialRef())))
      throw std::runtime_error("Filled tile CRS differs from source.");

    const int w=std::min<int64_t>(tw,grid.width-x),h=std::min<int64_t>(th,grid.height-y);
    if(w<=0 || h<=0) continue;
    // Verify each tile by bounded blocks before including it in the mosaic.
    RasterBlocks({w,h},[&](int c,int r,int bw,int bh){
      auto a=Read(source,x+c,y+r,bw,bh);
      auto b=Read(*tile,c,r,bw,bh);
      for(size_t i=0;i<a.size();++i)
        if(!std::isfinite(b[i]) || (a[i]==NoData(source))!=(b[i]==NoData(source)) || b[i]<a[i])
          throw std::runtime_error("Depression filling changed NoData or lowered elevations.");
    });
    consume(name,*tile,static_cast<int>(x),static_cast<int>(y),w,h);
  }
}

// The combined mode references the filled tiles directly. The flat resolver
// streams this VRT into its disk-backed elevation array without first writing
// and rereading a second full-size GeoTIFF.
static void MosaicVRT(GDALDataset &source,Grid padded,int width,int height,const fs::path &work,const fs::path &output){
  auto *driver=GetGDALDriverManager()->GetDriverByName("VRT");
  if(!driver) throw std::runtime_error("GDAL VRT driver unavailable.");
  const Grid grid=Geometry(source);
  DatasetPtr dest(driver->Create(output.c_str(),grid.width,grid.height,1,GDT_Float64,nullptr),GDALClose);
  if(!dest) throw std::runtime_error("Could not create filled DEM VRT.");
  CopyMetadata(source,*dest);
  auto *band=dynamic_cast<VRTSourcedRasterBand*>(dest->GetRasterBand(1));
  if(!band) throw std::runtime_error("Invalid VRT band.");
  FilledTiles(source,padded,width,height,work,[&](const fs::path &name,GDALDataset &,int x,int y,int w,int h){
    if(band->AddSimpleSource(name.c_str(),1,0,0,w,h,x,y,w,h)!=CE_None)
      throw std::runtime_error("Could not attach a filled tile to VRT.");
  });
  CloseChecked(dest);
}

static void Mosaic(GDALDataset &source,Grid padded,int width,int height,const fs::path &work,
                   const fs::path &output,const std::string &compression){
  TemporaryFolder stage(fs::absolute(output).parent_path());
  const auto path=stage.path()/"filled.tif";
  auto dest=CreateDEM(path,Geometry(source),source,compression);
  FilledTiles(source,padded,width,height,work,[&](const fs::path &,GDALDataset &tile,int x,int y,int w,int h){
    RasterBlocks({w,h},[&](int c,int r,int bw,int bh){
      auto values=Read(tile,c,r,bw,bh);Write(*dest,x+c,y+r,bw,bh,values);
    });
  });
  CloseChecked(dest);
  fs::rename(path,output);
}
#endif

int main(int argc,char **argv){
  if(argc==2 && std::string(argv[1])=="--help"){
    std::cout<<"rd_condition_dem.exe INPUT OUTPUT --mode fill|flats|both --work-dir DIR "
      "[--workers N] [--tile-size N] [--io-block-size N] [--zero-increment VALUE] [--compression NAME]\n";
    return 0;
  }
#ifndef USEGDAL
  std::cerr<<"DEM conditioning requires GDAL.\n";
  return 1;
#else
  try {
    if(argc<3 || argc%2==0) throw std::runtime_error("See --help for usage.");
    const fs::path input=fs::canonical(argv[1]),output=fs::absolute(argv[2]);
    if(fs::weakly_canonical(output)==input || (fs::exists(output) && fs::equivalent(input,output)))
      throw std::runtime_error("Input and output must differ.");
    std::string mode="both",increment="1e-12",compression="none";
    fs::path scratch=output.parent_path();
    int workers=1,tile=1024,io_block=RasterIOBlockSize();
    for(int i=3;i<argc;i+=2){
      const std::string key=argv[i],value=argv[i+1];
      if(key=="--mode") mode=value;
      else if(key=="--work-dir") scratch=fs::absolute(value);
      else if(key=="--io-block-size") io_block=ParseIOBlockSize(value);
      else if(key=="--zero-increment"){
        size_t parsed=0;
        const double z=std::stod(value,&parsed);
        if(!std::isfinite(z) || z<=0 || parsed!=value.size()) throw std::runtime_error("Invalid zero increment.");
        increment=value;
      } else if(key=="--compression") compression=value;
      else if(key=="--workers" || key=="--tile-size"){
        size_t parsed=0;
        const int n=std::stoi(value,&parsed);
        if(n<=0 || parsed!=value.size() || n>(key=="--workers"?256:4096))
          throw std::runtime_error("Workers or tile size out of range.");
        if(key=="--workers") workers=n; else tile=n;
      } else throw std::runtime_error("Unknown option: "+key);
    }
    if(mode!="fill" && mode!="flats" && mode!="both") throw std::runtime_error("Unknown conditioning mode.");
    if(compression!="none" && compression!="deflate" && compression!="lzw" && compression!="zstd")
      throw std::runtime_error("Unsupported compression.");
    if(std::getenv("OMPI_COMM_WORLD_SIZE")) throw std::runtime_error("Launch conditioning directly, not through mpirun.");
    GDALAllRegister();
    auto source=OpenDEM(input);
    const Grid original=Geometry(*source);
    Grid padded(std::max(100,original.width),std::max(100,original.height));
    RequireDisk(scratch,CheckedBytes(padded.size,mode=="fill"?32:80,256ULL*1024*1024));
    RequireDisk(output.parent_path(),CheckedBytes(original.size,8,64ULL*1024*1024));
    TemporaryFolder work(scratch);
    setenv("OMP_NUM_THREADS","1",1);
    if(setenv("RICHDEM_IO_BLOCK_SIZE",std::to_string(io_block).c_str(),1)!=0)
      throw std::runtime_error("Could not configure raster I/O block size.");
    fs::path flat_input=input;
    if(mode!="flats"){
      int width,height;
      FillToTiles(input,work.path(),tile,workers,*source,padded,width,height);
      if(mode=="both"){
        flat_input=work.path()/"filled.vrt";
        MosaicVRT(*source,padded,width,height,work.path(),flat_input);
      } else Mosaic(*source,padded,width,height,work.path(),output,compression);
    }
    if(mode!="fill"){
      std::vector<std::string> args;
      if(workers>1) args={"mpirun","--oversubscribe","-n",std::to_string(workers)};
      const std::vector<std::string> resolve={
        Executable(".","rd_resolve_flats.exe").string(),flat_input.string(),output.string(),
        "--work-dir",work.path().string(),"--tile-size",std::to_string(tile),
        "--zero-increment",increment,"--compression",compression,"--validate","1"
      };
      args.insert(args.end(),resolve.begin(),resolve.end());
      if(workers>1) {args.push_back("--mpi");args.push_back("1");}
      Run(args,work.path());
    }
    return 0;
  } catch(const std::exception &error){
    std::cerr<<"DEM conditioning failed: "<<error.what()<<'\n';
    return 1;
  }
#endif
}
