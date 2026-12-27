#include <richdem/common/Array2D.hpp>
#include <richdem/common/ResourceChecks.hpp>
#include <richdem/flats/ScalableGeoTIFF.hpp>
#include <richdem/flats/ScalableMPI.hpp>
#include <richdem/flats/flats.hpp>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

using namespace richdem;
namespace fs = std::filesystem;

static void PrintUsage(const char *program){
  std::cerr << "Resolve drainable flats in a depression-filled DEM.\n"
            << program << " <Input> <Output> [--zero-increment <value>] [--work-dir <directory>] [--tile-size <cells>] [--mpi 1] [--validate 1] [--compression <name>]\n"
            << "Writes a Float64 GeoTIFF without changing the input.\n"
            << "Optional zero increment replaces subnormal epsilon steps at 0.\n";
}

int main(int argc, char **argv){
  if(argc==2 && std::string(argv[1])=="--help"){
    PrintUsage(argv[0]);
    return 0;
  }

  if(argc<3 || argc%2==0){
    PrintUsage(argv[0]);
    return 1;
  }

  #ifndef USEGDAL
  std::cerr << "RichDEM must be compiled with GDAL for this executable.\n";
  return 1;
  #else
  try {
    double zero_increment = 0;
    fs::path scratch;
    int tile=1024;
    bool mpi=false,validate=false;
    std::string compression="none";
    for(int i=3;i<argc;i+=2){
      const std::string option=argv[i],value=argv[i+1];
      if(option=="--work-dir"){
        scratch=fs::absolute(value);
      } else if(option=="--validate"){
        if(value!="1") throw std::runtime_error("--validate expects 1.");
        validate=true;
      } else if(option=="--compression"){
        if(value!="none" && value!="deflate" && value!="lzw" && value!="zstd")
          throw std::runtime_error("Unsupported compression.");
        compression=value;
      } else if(option=="--mpi"){
        if(value!="1") throw std::runtime_error("--mpi expects 1.");
        mpi=true;
      } else if(option=="--tile-size"){
        std::size_t parsed=0;
        tile=std::stoi(value,&parsed);
        if(parsed!=value.size() || tile<=0 || tile>4096)
          throw std::runtime_error("Tile size must be between 1 and 4096.");
      } else if(option=="--zero-increment"){
        std::size_t parsed=0;
        zero_increment=std::stod(value,&parsed);
        if(parsed!=value.size() || !std::isfinite(zero_increment) || zero_increment<=0)
          throw std::runtime_error("Zero increment must be a finite positive number.");
      } else throw std::runtime_error("Unknown option: "+option);
    }

    const fs::path input = argv[1];
    const fs::path output = argv[2];
    if(fs::weakly_canonical(input)==fs::weakly_canonical(output)
       || (fs::exists(output) && fs::equivalent(input,output)))
      throw std::runtime_error("Input and output must be different files.");

    //RichDEM uses the raster's numeric NoData marker, not a separate mask.
    GDALAllRegister();
    if(mpi){
      if(scratch.empty()) throw std::runtime_error("MPI flat resolution requires --work-dir.");
      #ifdef RICHDEM_FLATS_MPI
      return scalable::ResolveMPI(argc,argv,input,output,scratch,zero_increment,tile,validate,compression);
      #else
      throw std::runtime_error("Build RichDEM with MPI support first.");
      #endif
    }
    const char *world=std::getenv("OMPI_COMM_WORLD_SIZE");
    if(world && std::stol(world)>1)
      throw std::runtime_error("Pass --mpi 1 when launching multiple MPI ranks.");
    if(!scratch.empty()){
      scalable::ResolveDisk(input,output,scratch,zero_increment,tile,validate,compression);
      return 0;
    }
    if(validate || compression!="none") throw std::runtime_error("Validation and compression require --work-dir.");
    {
      std::unique_ptr<GDALDataset,decltype(&GDALClose)> source(
        static_cast<GDALDataset*>(GDALOpen(input.string().c_str(),GA_ReadOnly)),
        GDALClose);
      if(!source || source->GetRasterCount()!=1)
        throw std::runtime_error("Input must be an accessible single-band DEM.");
      int has_nodata = 0;
      const double nodata = source->GetRasterBand(1)->GetNoDataValue(&has_nodata);
      if(!has_nodata || !std::isfinite(nodata))
        throw std::runtime_error("Input must define a finite numeric NoData value.");
      const uint64_t cells = static_cast<uint64_t>(source->GetRasterXSize())*source->GetRasterYSize();
      // Includes working arrays and a conservative allowance for legacy queues.
      RequireMemory(CheckedBytes(cells,128,256ULL*1024*1024));
      RequireDisk(fs::absolute(output).parent_path(),CheckedBytes(cells,8,64ULL*1024*1024));
    }

    //Float64 retains the epsilon gradients and preserves the spatial metadata.
    std::cout << "Reading DEM...\n" << std::flush;
    Array2D<double> elevations(input.string());
    for(Array2D<double>::i_t i=0;i<elevations.size();++i)
      if(!std::isfinite(elevations(i)))
        throw std::runtime_error("Input contains non-finite elevations.");

    std::cout << "Resolving flats...\n" << std::flush;
    if(zero_increment==0){
      ResolveFlatsEpsilon(elevations);
    } else {
      Array2D<int64_t> flat_mask, labels;
      GetFlatMask(elevations,flat_mask,labels);
      ResolveFlatsEpsilon_Barnes2014(flat_mask,labels,elevations,zero_increment);
    }

    for(Array2D<double>::i_t i=0;i<elevations.size();++i)
      if(!std::isfinite(elevations(i)))
        throw std::runtime_error("Flat resolution produced non-finite elevations.");

    std::cout << "Saving resolved DEM...\n" << std::flush;
    elevations.saveGDAL(output.string(),"Barnes (2014) flat resolution");
    return 0;
  } catch(const std::exception &error){
    std::cerr << "Flat resolution failed: " << error.what() << '\n';
    return 1;
  }
  #endif
}
