#pragma once

#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace richdem {
namespace scalable {

inline int LogPriority(const std::string &level){
  if(level=="debug") return 0;
  if(level=="info") return 1;
  if(level=="warning") return 2;
  if(level=="error") return 3;
  throw std::invalid_argument("Unknown conditioning log level: "+level);
}

inline bool JSONLogs(){
  const char *format=std::getenv("RICHDEM_LOG_FORMAT");
  return format && std::string(format)=="jsonl";
}

inline bool LogEnabled(const std::string &level){
  const char *minimum=std::getenv("RICHDEM_LOG_LEVEL");
  return LogPriority(level)>=LogPriority(minimum?minimum:"info");
}

inline std::string JSONString(const std::string &value){
  std::ostringstream out;
  out<<'"';
  for(unsigned char c:value){
    if(c=='"' || c=='\\') out<<'\\'<<c;
    else if(c<32) out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
    else out<<c;
  }
  out<<'"';
  return out.str();
}

// Keep one complete event per line. Numeric counters are optional.
inline void LogEvent(const std::string &component,const std::string &stage,
                     const std::string &event,const std::string &level,const std::string &message,
                     double elapsed=0,uint64_t done=0,uint64_t total=0,
                     const std::string &unit="",bool dynamic=false){
  if(!LogEnabled(level)) return;
  if(JSONLogs()){
    std::ostringstream line;
    line<<"{\"schema\":\"richdem.conditioning.v1\",\"component\":"<<JSONString(component)
        <<",\"stage\":"<<JSONString(stage)<<",\"event\":"<<JSONString(event)
        <<",\"level\":"<<JSONString(level)<<",\"message\":"<<JSONString(message)
        <<",\"elapsed_seconds\":"<<elapsed;
    if(!unit.empty()) line<<",\"completed\":"<<done<<",\"total\":"<<total
        <<",\"unit\":"<<JSONString(unit)<<",\"dynamic\":"<<(dynamic?"true":"false");
    line<<'}';
    std::cout<<line.str()<<std::endl;
  } else {
    const char *name=component=="flat_resolver"?"Flat Resolver":
                     component=="depression_filler"?"Depression Filler":"Conditioning";
    std::cout<<'['<<name<<"] "<<stage<<": "<<message;
    if(event!="raw") std::cout<<" ("<<std::fixed<<std::setprecision(1)<<elapsed<<" s)";
    std::cout<<std::endl;
  }
}

}
}
