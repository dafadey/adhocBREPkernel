#include <iostream>
#include <fstream>

#include "converter.h"

int main(int argc, const char** argv) {
  topoConverter converter;
  converter.readSTEP(argv[1]);
  //now draw all the edges in geom_view format
  std::ofstream of("out.txt");
  for(auto& face : converter.shell) {
    std::cout << "face id: " << face->STEPid << '\n';
    for(int contId=0; contId != face->loops.size(); contId++) {
      auto& cont = face->loops[contId];
      std::cout << "loop #: " << contId << '\n';
      int N=0;
      for(int eId = 0; eId != cont->size(); eId++) {
        const auto& e = (*cont)[eId];
        const auto& se = e->sharedEdge;
        double t0 = e->direction ? se->t0 : se->t1;
        double t1 = e->direction ? se->t1 : se->t0;
        double dt = (t1 - t0) / std::max(int(se->getLength() / .22), 1);
        for(double t=t0; std::abs(t-t1) > std::abs(dt*.5); t+=dt)
          N++;
      }

      int id = 0;
      for(int eId = 0; eId != cont->size(); eId++) {
        const auto& e = (*cont)[eId];
        const auto& se = e->sharedEdge;
        std::cout << "edge id: " << eId << " t0=" << se->t0 << " t1=" << se->t1 << '\n';
        of << "vectors: f_" << face->STEPid << "_c#" << contId << "_e_" << e->STEPid << ' ' << (e->direction ? 'T' : 'F') << '\n';
        double t0 = e->direction ? se->t0 : se->t1;
        double t1 = e->direction ? se->t1 : se->t0;
        double dt = (t1 - t0) / std::max(int(se->getLength() / .22), 1);
        for(double t=t0; std::abs(t-t1) > std::abs(dt*.5); t+=dt) {
          of << se->curve->pointOn(t) << ' ' << se->curve->pointOn(t+dt) << " (" << 1 - (double) id / (double) (N-1) << "," << (double) id / (double) (N-1) << ",0)"<< '\n';
          id++;
        }
      }
    }
  }
  of.close();
  
  return 0;
}
