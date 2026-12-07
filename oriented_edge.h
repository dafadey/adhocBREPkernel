#pragma once

#include <memory>

#include <shared_edge.h>

template<typename SharedEdge_type>
struct Edge {
  Edge(const std::shared_ptr<SharedEdge_type>& se, bool dir) : sharedEdge(se), direction(dir) {}
  virtual ~Edge() {}
  std::shared_ptr<SharedEdge_type> sharedEdge;
  bool direction;
};
