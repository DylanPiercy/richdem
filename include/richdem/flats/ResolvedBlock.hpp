#pragma once
#include <richdem/flats/ScalableFlats.hpp>

namespace richdem {
namespace scalable {

template<class Work>
std::vector<double> CalculateResolvedBlock(const Work &work,Tile tile,double increment,bool validate){
  const auto [x,y,w,h]=tile;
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
  return block;
}

}
}
