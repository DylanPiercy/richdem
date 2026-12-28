#pragma once

#include <richdem/common/ResourceChecks.hpp>
#include <richdem/common/ConditioningLog.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace richdem {
namespace scalable {

using Index = uint64_t;
using Distance = int64_t;
namespace fs = std::filesystem;

enum : uint8_t { Missing=0, Land=1, Flat=2, Low=1, High=2 };

struct Grid {
  const int width, height;
  const Index size;

  Grid(int w,int h):width(w),height(h),size(CheckedBytes(w,h)){
    if(w<=0 || h<=0 || size>static_cast<Index>((INT64_MAX-2)/3))
      throw std::invalid_argument("Invalid flat resolver dimensions.");
  }

  bool edge(Index i) const {
    return i<static_cast<Index>(width) || i>=size-width || i%width==0 || i%width==width-1;
  }

  template<class Function>
  void neighbours(Index i,Function f) const {
    const int x=i%width,y=i/width;
    for(int dy=-1;dy<=1;++dy)
    for(int dx=-1;dx<=1;++dx){
      if((dx || dy) && x+dx>=0 && x+dx<width && y+dy>=0 && y+dy<height)
        f(static_cast<Index>(y+dy)*width+x+dx);
    }
  }
};

template<class T>
class MemoryArray {
  std::vector<T> data_;
 public:
  MemoryArray(const fs::path &,Index n,bool=true):data_(n){}
  T &operator[](Index i){return data_[i];}
  const T &operator[](Index i) const{return data_[i];}
  T *data(){return data_.data();}
};

struct Tile {
  int x,y,width,height;
};

class TileGrid {
  Grid grid_;
  int tile_;
  Index columns_,rows_;
 public:
  TileGrid(Grid grid,int tile):grid_(grid),tile_(tile),
    columns_(tile>0?(static_cast<Index>(grid.width)+tile-1)/tile:0),
    rows_(tile>0?(static_cast<Index>(grid.height)+tile-1)/tile:0){
    if(tile<=0) throw std::invalid_argument("Tile size must be positive.");
  }
  Index size() const{return columns_*rows_;}
  Tile operator[](Index i) const{
    const int x=static_cast<int>(i%columns_*tile_),y=static_cast<int>(i/columns_*tile_);
    return {x,y,std::min(tile_,grid_.width-x),std::min(tile_,grid_.height-y)};
  }
  Index owner(Index p) const{
    return (p/grid_.width/tile_)*columns_+(p%grid_.width/tile_);
  }
};

// The default executor is single-process. MPI supplies a same-host barrier
// and each process maps the same scratch arrays.
struct Execution {
  int rank=0, ranks=1;
  void (*barrier)()=nullptr;
  void (*send_block)(const double*,int)=nullptr;
  void (*receive_block)(double*,int,int)=nullptr;
  bool leader() const{return rank==0;}
  void sync() const{
    std::atomic_thread_fence(std::memory_order_seq_cst);
    if(barrier) barrier();
    std::atomic_thread_fence(std::memory_order_seq_cst);
  }
  std::pair<Index,Index> range(Index start,Index end) const{
    const auto n=end-start, q=n/ranks, r=n%ranks;
    const auto a=start+q*rank+std::min<Index>(rank,r);
    return {a,a+q+(static_cast<Index>(rank)<r)};
  }
};

// Only the coordinator reports. Counters are throttled to avoid per-cell logging.
class Progress {
  using Clock=std::chrono::steady_clock;
  const bool enabled_;
  const std::string name_,component_;
  const Clock::time_point start_=Clock::now();
  Clock::time_point last_=start_;
  Index done_=0,total_=0;
  std::string unit_;
  bool dynamic_=false;

  void log(const std::string &event,const std::string &message,Clock::time_point now) const{
    LogEvent(component_,name_,event,"info",message,
             std::chrono::duration<double>(now-start_).count(),done_,total_,unit_,dynamic_);
  }
 public:
  Progress(const std::string &name,bool enabled,const std::string &component="flat_resolver"):
    enabled_(enabled),name_(name),component_(component){
    if(enabled_) log("start","started",start_);
  }
  void update(Index done,Index total,const char *unit,bool dynamic=false){
    if(!enabled_) return;
    const bool first=unit_.empty();
    done_=done;total_=total;unit_=unit;dynamic_=dynamic;
    const auto now=Clock::now();
    if(!first && now-last_<std::chrono::seconds(10)) return;
    last_=now;
    std::ostringstream status;
    status<<done<<" / "<<total<<" "<<unit;
    if(!dynamic && total) status<<" ("<<std::fixed<<std::setprecision(1)
                                <<100.0*done/total<<"%)";
    log("progress",status.str(),now);
  }
  void finish() const{
    if(enabled_) log("complete","completed",Clock::now());
  }
};

template<template<class> class Storage=MemoryArray>
class Workspace {
 public:
  const Grid grid;
  const double nodata;
  const TileGrid tiles;
  const Execution execution;
  Storage<double> elevations;
  Storage<uint8_t> state, edges;
  Storage<Index> labels;
  Storage<Distance> away,toward,maximum;
  Storage<Index> queue;
  Storage<Index> tail;

  Workspace(Grid g,double marker,const fs::path &dir={},bool create=true,int tile=1024,Execution executor={}):
    grid(g),nodata(marker),tiles(g,tile),execution(executor),
    elevations(dir/"elevations",g.size,create),
    state(dir/"state",g.size,create),edges(dir/"edges",g.size,create),
    labels(dir/"labels",g.size,create),
    away(dir/"away",g.size,create),toward(dir/"toward",g.size,create),
    maximum(dir/"maximum",g.size,create),queue(dir/"queue",g.size,create),tail(dir/"tail",1,create){}

  void classify(Index p){
    const double z=elevations[p];
    if(z==nodata){state[p]=Missing;return;}
    bool has_flow=grid.edge(p);
    grid.neighbours(p,[&](Index n){has_flow=has_flow || elevations[n]==nodata || elevations[n]<z;});
    state[p]=has_flow?Land:Flat;
  }

  void findEdges(Index p){
    uint8_t flag=0;
    if(state[p]!=Missing)
      grid.neighbours(p,[&](Index n){
        if(state[p]==Land && state[n]==Flat && elevations[p]==elevations[n]) flag|=Low;
        if(state[p]==Flat && elevations[n]>elevations[p]) flag|=High;
      });
    edges[p]=flag;
  }

  template<class Function>
  void forTiles(Function f,const std::string &stage) const{
    const auto [begin,end]=execution.range(0,tiles.size());
    Progress progress(stage,execution.leader());
    Index completed=0;
    #pragma omp parallel for schedule(dynamic)
    for(Index i=begin;i<end;++i){
      f(tiles[i]);
      if(execution.leader()){
        // Report only rank 0's assigned tiles, not an invented global percentage.
        #pragma omp critical(richdem_flat_progress)
        {
          progress.update(++completed,end-begin,"coordinator tiles");
        }
      }
    }
    execution.sync();
    progress.finish();
  }

  template<class Function>
  void cells(const Tile &tile,Function f) const{
    for(int y=tile.y;y<tile.y+tile.height;++y)
    for(int x=tile.x;x<tile.x+tile.width;++x) f(static_cast<Index>(y)*grid.width+x);
  }

  void detect(){
    // Neighbours are always read in global coordinates, even at a tile edge.
    // Classify every tile before reading its neighbours' classification.
    forTiles([&](Tile tile){cells(tile,[&](Index p){classify(p);});},"Classifying terrain");
    forTiles([&](Tile tile){cells(tile,[&](Index p){findEdges(p);});},"Detecting flat edges");
  }

  // A disjoint-set forest stored in the label raster. All roots are
  // globally unique (linear index + 1), including those on tile boundaries.
  Index root(Index label){
    while(labels[label-1]!=label){
      labels[label-1]=labels[labels[label-1]-1];
      label=labels[label-1];
    }
    return label;
  }

  void merge(Index p,Index n){
    if(!labels[p] || !labels[n] || elevations[p]!=elevations[n]) return;
    const auto a=root(labels[p]),b=root(labels[n]);
    if(a!=b) labels[std::max(a,b)-1]=std::min(a,b);
  }

  void localComponents(){
    forTiles([&](Tile tile){
      cells(tile,[&](Index p){labels[p]=state[p]==Missing?0:p+1;});
      cells(tile,[&](Index p){
        grid.neighbours(p,[&](Index n){
          if(n<p && tiles.owner(p)==tiles.owner(n)) merge(p,n);
        });
      });
    },"Labelling local components");
  }

  void reconcile(){
    // Merge the right and bottom seams, including diagonal neighbours.
    // Only the coordinator modifies the union forest in this phase.
    Progress seams("Reconciling tile seams",execution.leader());
    if(execution.leader()){
    for(Index i=0;i<tiles.size();++i){
      const auto tile=tiles[i];
      auto seam=[&](Index p){
        grid.neighbours(p,[&](Index n){
          if(n>p && tiles.owner(p)!=tiles.owner(n)) merge(p,n);
        });
      };
      if(tile.x+tile.width<grid.width)
        for(int y=tile.y;y<tile.y+tile.height;++y)
          seam(static_cast<Index>(y)*grid.width+tile.x+tile.width-1);
      if(tile.y+tile.height<grid.height)
        for(int x=tile.x;x<tile.x+tile.width;++x)
          seam(static_cast<Index>(tile.y+tile.height-1)*grid.width+x);
      // A downward-left diagonal can leave a tile through its left edge.
      if(tile.x>0)
        for(int y=tile.y;y<tile.y+tile.height;++y)
          seam(static_cast<Index>(y)*grid.width+tile.x);
      seams.update(i+1,tiles.size(),"tiles");
    }
    }
    execution.sync();
    seams.finish();
    // Flatten labels once the global union forest is complete. Retain only
    // components with a true low-edge seed, not fictitious tile edge outlets.
    // The union forest is now complete and only its pointers are shortened.
    // A pointer observed before or after shortening reaches the same root.
    // All concurrent reads and writes of labels use atomic operations here.
    auto scan=[&](const std::string &name,auto operation){
      Progress progress(name,execution.leader());
      const auto [begin,end]=execution.range(0,grid.size);
      constexpr Index chunk=Index(1)<<20;
      for(Index base=begin;base<end;){
        const Index stop=base+std::min(chunk,end-base);
        #pragma omp parallel for schedule(static)
        for(Index p=base;p<stop;++p) operation(p);
        base=stop;
        progress.update(base-begin,end-begin,"coordinator cells");
      }
      execution.sync();
      progress.finish();
    };
    scan("Flattening global component labels",[&](Index p){
      Index label=__atomic_load_n(&labels[p],__ATOMIC_RELAXED);
      if(!label) return;
      for(;;){
        const Index parent=__atomic_load_n(&labels[label-1],__ATOMIC_RELAXED);
        if(parent==label) break;
        label=parent;
      }
      __atomic_store_n(&labels[p],label,__ATOMIC_RELAXED);
    });
    scan("Identifying drainable components",[&](Index p){
      if(labels[p] && (edges[p]&Low))
        __atomic_store_n(&maximum[labels[p]-1],Distance(1),__ATOMIC_RELAXED);
    });
    scan("Removing undrainable labels",[&](Index p){if(labels[p] && !maximum[labels[p]-1]) labels[p]=0;});
    scan("Resetting component maxima",[&](Index p){maximum[p]=0;});
  }

  void label(){
    localComponents();
    Progress progress("Global component reconciliation",execution.leader());
    reconcile();
    execution.sync();
    progress.finish();
  }

  void enqueue(Index p){
    // Each cell is claimed once before enqueueing, bounding this FIFO at N.
    const Index slot=__atomic_fetch_add(&tail[0],Index(1),__ATOMIC_SEQ_CST);
    queue[slot]=p;
  }

  void distances(Storage<Distance> &dist,uint8_t seed_flag){
    const std::string stage=seed_flag==High?"Away from higher terrain":"Towards lower terrain";
    if(execution.leader()) tail[0]=0;
    execution.sync();
    forTiles([&](Tile tile){
      cells(tile,[&](Index p){
        if(labels[p] && (edges[p]&seed_flag)){
          dist[p]=1;
          enqueue(p);
        }
      });
    },stage+" - finding seeds");
    Progress progress(stage+" - propagating gradients",execution.leader());
    // Level-synchronous global BFS. A tile boundary never terminates a wave.
    Index begin=0,end=__atomic_load_n(&tail[0],__ATOMIC_SEQ_CST);
    execution.sync();
    while(begin<end){
      const auto [first,last]=execution.range(begin,end);
      #pragma omp parallel for schedule(static) if(last-first>=4096)
      for(Index head=first;head<last;++head){
        const Index p=queue[head];
        grid.neighbours(p,[&](Index n){
          if(state[n]==Flat && labels[n]==labels[p]){
            Distance unseen=0;
            if(__atomic_compare_exchange_n(&dist[n],&unseen,dist[p]+1,false,__ATOMIC_SEQ_CST,__ATOMIC_SEQ_CST))
              enqueue(n);
          }
        });
      }
      execution.sync();
      begin=end;
      end=__atomic_load_n(&tail[0],__ATOMIC_SEQ_CST);
      execution.sync();
      // Count processed versus discovered cells; the total can still grow.
      progress.update(begin,end,"discovered cells processed",true);
    }
    progress.finish();
  }

  void gradients(){
    distances(away,High);
    distances(toward,Low);
    forTiles([&](Tile tile){
      cells(tile,[&](Index p){
        if(!labels[p]) return;
        auto *value=&maximum[labels[p]-1];
        Distance old=__atomic_load_n(value,__ATOMIC_SEQ_CST);
        while(old<away[p] && !__atomic_compare_exchange_n(value,&old,away[p],false,__ATOMIC_SEQ_CST,__ATOMIC_SEQ_CST)){}
      });
    },"Calculating component maxima");
  }

  Distance rank(Index p) const {
    if(grid.edge(p) || !labels[p] || !toward[p]) return 0;
    return 2*toward[p]+(away[p]?maximum[labels[p]-1]-away[p]:0);
  }

  // Advance by a number of representable Float64 steps in constant time.
  // This is equivalent to repeated nextafter toward +infinity for finite values.
  static double raise(double z,Distance steps,double zero_increment){
    if(!steps) return z;
    if(z==0 && zero_increment>0) return static_cast<double>(steps)*zero_increment;
    static_assert(sizeof(double)==sizeof(uint64_t) && std::numeric_limits<double>::is_iec559);
    constexpr uint64_t sign=1ULL<<63, infinity=0x7ff0000000000000ULL;
    uint64_t bits;
    std::memcpy(&bits,&z,sizeof(bits));
    uint64_t count=steps;
    if(bits&sign){
      const auto magnitude=bits&~sign;
      if(count<=magnitude) bits=sign|(magnitude-count);
      else bits=count-magnitude;
    } else {
      if(count>=infinity-bits) throw std::overflow_error("Flat gradient exceeds finite Float64.");
      bits+=count;
    }
    if(!(bits&sign) && bits>=infinity) throw std::overflow_error("Flat gradient exceeds finite Float64.");
    std::memcpy(&z,&bits,sizeof(z));
    return z;
  }

  double resolved(Index p,double zero_increment) const {
    return raise(elevations[p],rank(p),zero_increment);
  }

  void run(){
    detect();
    label();
    gradients();
  }
};

}
}
