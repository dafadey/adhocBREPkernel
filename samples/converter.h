#pragma once
#include "converter_template.h"

struct topoEdge;

struct topoSharedEdge : public SharedEdge<Point> {
  using SharedEdge::SharedEdge;
  double getLength(int acc=128) const {
    double _t0 = dir ? t0 : t1;
    double _t1 = dir ? t1 : t0;
    double dt = (_t1 - _t0) / (double) acc;
    double length = .0;
    for(double t = _t0; std::abs(t-_t1) > std::abs(dt*.5); t+=dt)
      length += norm(curve->pointOn(t + dt) - curve->pointOn(t));
    return length;
  }
};

struct topoEdge : public Edge<topoSharedEdge> {
  using Edge::Edge;
  int STEPid;
};

struct topoFace : public Face<topoEdge> {
  using Face::Face;
  int STEPid;
};

typedef Converter<Point, topoSharedEdge, topoEdge, topoFace> topoConverter;
