#pragma once
#include "../../pipeline/single_end/anchor_unique.hpp"
#include <ostream>
#include <fstream>
namespace krinon::star2711b {
struct AnchorWindowEvidence {
 std::ostream& stream;
 const AnchorUniqueHit& hit;
 FragmentId fragment;
};
// No owning batch/row buffer. Each original alive or dead window is emitted in order.
inline Status writeAnchorWindowEvidence(void* opaque,const WindowBatch* batch){
 auto& c=*static_cast<AnchorWindowEvidence*>(opaque);auto& out=c.stream;
 try {
  out<<"{\"built\":"<<(batch?"true":"false")<<",\"total\":"<<(batch?batch->windows.size():0)<<",\"windows\":[";
  std::uint64_t alive=0;bool first=true;
  if(batch)for(const auto& w:batch->windows){
   bool anchor=false;for(const auto& s:w.seeds)if(w.orientation==c.hit.full.orientation&&s.genome_start.value==c.hit.prefix.genome_start.value&&s.length==c.hit.prefix.length&&s.read_start.value==(c.hit.full.orientation==Orientation::Reverse?c.hit.full.length-c.hit.prefix.length:0))anchor=true;
   if(!first)out<<',';first=false;alive+=w.alive;
   out<<'['<<w.id.value<<','<<w.chromosome.value<<','<<w.alive<<','<<w.seeds.size()<<','<<w.minimum_recordable_length<<','<<w.last_anchor.value_or(UINT64_MAX)<<','<<anchor<<']';
  }
  out<<"],\"alive\":"<<alive<<'}';
 }catch(const std::ios_base::failure& e){return Failure{ErrorKind::Io,Stage::Commit,c.fragment,1,std::string("window evidence write: ")+e.what()};}
 if(!out)return Failure{ErrorKind::Io,Stage::Commit,c.fragment,1,"window evidence stream write failed"};
 return std::monostate{};
}
inline Status closeAnchorEvidenceStream(std::ofstream& stream,const char* name){
 try{stream.flush();if(!stream)return Failure{ErrorKind::Io,Stage::Finish,{},1,std::string(name)+" flush failed"};stream.close();if(!stream)return Failure{ErrorKind::Io,Stage::Finish,{},1,std::string(name)+" close failed"};}
 catch(const std::ios_base::failure& e){return Failure{ErrorKind::Io,Stage::Finish,{},1,std::string(name)+" close: "+e.what()};}
 return std::monostate{};
}

}
