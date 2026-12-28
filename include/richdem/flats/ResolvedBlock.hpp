#pragma once
#include <richdem/flats/ScalableFlats.hpp>

namespace richdem {
namespace scalable {

template<class Work>
std::vector<double> CalculateResolvedBlock(const Work &work,Tile tile,double increment,bool validate){
  const auto [x,y,w,h]=tile;
  // A one-cell halo covers all eight neighbours, including across tile seams.
  // Resolve each halo elevation once instead of repeatedly traversing labels.
  const int left=validate?std::max(0,x-1):x,top=validate?std::max(0,y-1):y;
  const int right=x+w+(validate && x+w<work.grid.width);
  const int bottom=y+h+(validate && y+h<work.grid.height);
  const int stride=right-left;
  std::vector<double> cache(static_cast<size_t>(stride)*(bottom-top));
  for(int row=top;row<bottom;++row)
  for(int col=left;col<right;++col)
    cache[static_cast<size_t>(row-top)*stride+col-left]=
      work.resolved(static_cast<Index>(row)*work.grid.width+col,increment);
  auto cached=[&](Index p){
    return cache[static_cast<size_t>(p/work.grid.width-top)*stride+p%work.grid.width-left];
  };
  std::vector<double> block(static_cast<size_t>(w)*h);
  for(int r=0;r<h;++r)
  for(int c=0;c<w;++c){
    const Index p=static_cast<Index>(y+r)*work.grid.width+x+c;
    const double z=cached(p);
    if(!std::isfinite(z) || (z==work.nodata)!=(work.elevations[p]==work.nodata))
      throw std::runtime_error("Flat resolution produced invalid elevation or NoData.");
    if(validate && work.elevations[p]!=work.nodata){
      bool drains=work.grid.edge(p);
      work.grid.neighbours(p,[&](Index n){
        if(work.elevations[n]==work.nodata){drains=true;return;}
        const double neighbour=cached(n);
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
