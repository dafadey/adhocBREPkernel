#pragma once

#include <memory>
#include <vector>

template<typename Edge_type>
struct Loop : public std::vector<std::shared_ptr<Edge_type>> {};

template<typename Edge_type>
struct Face {
  //Edge(const std::shared_ptr<SharedEdge>& e, bool dir) : se(e), direction(dir) {}
  virtual ~Face() {}
  std::vector<std::shared_ptr<Loop<Edge_type>>> loops;
  std::shared_ptr<Surface> surf;
};
