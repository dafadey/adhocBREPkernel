#pragma once

#include <memory>
#include <ostream>
#include <string>

#include <brep_curve.h>

template <typename Vertex_type>
struct SharedEdge {
  
  SharedEdge(const std::shared_ptr<Curve>& c, const std::shared_ptr<Point>& _v0, const std::shared_ptr<Point>& _v1, bool _dir);
  
  virtual ~SharedEdge() {}
  
  std::shared_ptr<Curve> curve;
  std::shared_ptr<Vertex_type> v0;
  std::shared_ptr<Vertex_type> v1;
  bool dir{};
  
  double t0, t1;
  
  virtual void dumpEdge(std::ostream& os, const std::string& color="(1,1,1)") const;
  
  virtual void printMe(std::ostream& os) const;
  
};

template <typename Vertex_type>
SharedEdge<Vertex_type>::SharedEdge(const std::shared_ptr<Curve>& c, const std::shared_ptr<Point>& _v0, const std::shared_ptr<Point>& _v1, bool _dir) : curve(c), v0(_v0), v1(_v1), dir(_dir) {
  if(*v0 == *v1) {
    t0 = .0;
    t1 = 1.;
  } else {
    t0 = c->project(*v0);
    t1 = c->project(*v1);
  }
  auto cc = dynamic_cast<CircleCurve*>(curve.get());
  if(cc) {
    if(std::abs(t0-1.) < 1.e-4 && dir)
      t0 = .0;

    if(std::abs(t1) < 1.e-4 && dir)
      t1 = 1.;

    if(std::abs(t1-1.) < 1.e-4 && !dir)
      t1 = .0;

    if(std::abs(t0) < 1.e-4 && !dir)
      t0 = 1.;
  }
}

template <typename Vertex_type>
void SharedEdge<Vertex_type>::printMe(std::ostream& os) const {
  auto cc = dynamic_cast<CircleCurve*>(curve.get());
  if(cc)
    os << "XXX: t0=" << t0 << " t1=" << t1 << " o:" << cc->o << " d0:" << cc->v0 << " d1:" << cc->v1 << " r=" << cc->r << " v0=" << *v0 << " v1=" << *v1 << " dir:" << (dir ? 'F' : 'T') << '\n';
}

template <typename Vertex_type>
void SharedEdge<Vertex_type>::dumpEdge(std::ostream& os, const std::string& color) const {
  int N = 64;
  for(int i=0;i<N;i++)
  {
    os << curve->pointOn((t0 * double(N-i) + t1 * (double) i) / (double) N) << ' ' << curve->pointOn((t0 * double(N-i-1) + t1 * (double) (i+1)) / (double) N) << ' ' << color << '\n';
  }
}
