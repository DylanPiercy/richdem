#pragma once

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unistd.h>

namespace richdem {

inline uint64_t CheckedBytes(uint64_t cells, uint64_t bytes_per_cell, uint64_t overhead=0){
  if(bytes_per_cell==0 || cells>(std::numeric_limits<uint64_t>::max()-overhead)/bytes_per_cell)
    throw std::overflow_error("Raster storage estimate overflow.");
  return cells*bytes_per_cell+overhead;
}

inline uint64_t AvailableMemory(){
  uint64_t available = 0;
  std::ifstream meminfo("/proc/meminfo");
  std::string line;
  while(std::getline(meminfo,line)){
    if(line.rfind("MemAvailable:",0)==0){
      available = std::stoull(line.substr(13))*1024;
      break;
    }
  }
  if(!available){
    const auto pages = sysconf(_SC_AVPHYS_PAGES);
    const auto page_size = sysconf(_SC_PAGESIZE);
    if(pages>0 && page_size>0)
      available = CheckedBytes(pages,page_size);
  }

  // Respect finite cgroup v2 limits, including ancestor limits.
  std::ifstream cgroup("/proc/self/cgroup");
  while(std::getline(cgroup,line)){
    if(line.rfind("0::",0)!=0)
      continue;
    const auto root = std::filesystem::path("/sys/fs/cgroup");
    auto path = root / std::filesystem::path(line.substr(3)).relative_path();
    while(path!=root.parent_path()){
      std::ifstream maximum(path/"memory.max"), current(path/"memory.current");
      std::string limit;
      uint64_t used;
      if(maximum>>limit && current>>used && limit!="max"){
        const auto cap = std::stoull(limit);
        const uint64_t remaining = cap>used ? cap-used : 0;
        available = std::min(available,remaining);
      }
      if(path==root)
        break;
      path = path.parent_path();
    }
    break;
  }
  return available;
}

inline void RequireMemory(uint64_t required, uint64_t available=AvailableMemory()){
  // Reserve a quarter of currently available memory for the OS and other work.
  if(!available || required>available-available/4)
    throw std::runtime_error("Insufficient available RAM: estimated "+
      std::to_string(required/1073741824.0)+" GiB, available "+
      std::to_string(available/1073741824.0)+" GiB. Use a disk-backed resolver or a smaller region.");
}

inline void RequireDisk(const std::filesystem::path &directory, uint64_t required){
  if(std::filesystem::space(directory).available<required)
    throw std::runtime_error("Insufficient disk space in "+directory.string()+
      ": require approximately "+std::to_string(required/1073741824.0)+" GiB.");
}

}
