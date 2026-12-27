#pragma once

#include <richdem/common/ResourceChecks.hpp>

#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <system_error>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <type_traits>
#include <vector>

namespace richdem {
namespace scalable {

class TemporaryFolder {
  std::filesystem::path path_;
 public:
  explicit TemporaryFolder(const std::filesystem::path &parent){
    auto pattern=(std::filesystem::absolute(parent)/"richdem-XXXXXX").string();
    std::vector<char> name(pattern.begin(),pattern.end());
    name.push_back(0);
    if(!mkdtemp(name.data())) throw std::system_error(errno,std::generic_category(),"Creating temporary directory");
    path_=name.data();
  }
  ~TemporaryFolder(){std::error_code ec;std::filesystem::remove_all(path_,ec);}
  TemporaryFolder(const TemporaryFolder&)=delete;
  TemporaryFolder &operator=(const TemporaryFolder&)=delete;
  const std::filesystem::path &path() const{return path_;}
};

// Shared file-backed storage. Preallocate the file so ENOSPC is detected
// before touching a mapped page rather than causing a SIGBUS mid-algorithm.
template<class T>
class DiskArray {
  static_assert(std::is_trivially_copyable<T>::value);
  size_t bytes_;
  T *data_=nullptr;
 public:
  DiskArray(const std::filesystem::path &path,uint64_t count,bool create=true){
    const auto bytes=CheckedBytes(count,sizeof(T));
    if(!bytes || bytes>static_cast<uint64_t>(std::numeric_limits<off_t>::max()) ||
       bytes>std::numeric_limits<size_t>::max())
      throw std::overflow_error("Disk array is too large.");
    bytes_=static_cast<size_t>(bytes);
    const int fd=open(path.c_str(),O_RDWR|(create?(O_CREAT|O_EXCL):0),0600);
    if(fd<0) throw std::system_error(errno,std::generic_category(),path.string());
    if(create){
      const int error=posix_fallocate(fd,0,static_cast<off_t>(bytes_));
      if(error){close(fd);throw std::system_error(error,std::generic_category(),path.string());}
    } else {
      struct stat st{};
      if(fstat(fd,&st)!=0 || st.st_size!=static_cast<off_t>(bytes_)){
        close(fd);throw std::runtime_error("Invalid shared array size: "+path.string());
      }
    }
    void *map=mmap(nullptr,bytes_,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);
    const int error=errno;
    close(fd);
    if(map==MAP_FAILED) throw std::system_error(error,std::generic_category(),path.string());
    data_=static_cast<T*>(map);
  }

  ~DiskArray(){if(data_) munmap(data_,bytes_);}
  DiskArray(const DiskArray&)=delete;
  DiskArray &operator=(const DiskArray&)=delete;
  T &operator[](uint64_t i){return data_[i];}
  const T &operator[](uint64_t i) const{return data_[i];}
  T *data(){return data_;}
};

}
}
