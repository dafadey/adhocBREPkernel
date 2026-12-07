#pragma once

#include <cmath>
#include <limits>
#include <iostream>
#include <tinynurbs/tinynurbs.h>

#include "point.h"

#ifndef M_PI
  #define M_PI 3.14159265358979323846  /* pi */
#endif

struct Curve {
  double tmin{.0};
  double tmax{1.};
  
  virtual Point pointOn(double t) const = 0;
  virtual double project(const Point& p) const = 0;
};

struct LineCurve : public Curve {
  Point p0;
  Point p1;

  LineCurve(const Point& _p0, const Point& _p1) : p0(_p0), p1(_p1) {}
  
  Point pointOn(double t) const {
    return p0 * (1. - t) + p1 * t;
  }
  
  double project(const Point& p) const {
    return (p - p0) * (p1 - p0) / norm2(p1 - p0);
  }
  
};

struct CircleCurve : public Curve {
  CircleCurve(const Point& _o, const Point& ax, const Point& ay, double _r) : o(_o), v0{ax}, v1{ay}, r(_r) {
    normalize(v0);
    auto v2 = normalize(v0 ^ v1);
    v1 = v2 ^ v0;
  }

  Point o;
  Point v0; // normalized self x axis of the circle
  Point v1; // normalized self y axis of the circle
  // v0 * v1 = 0
  double r;
  
  Point pointOn(double t) const {
    double x_loc = r * std::cos(t * 2. * M_PI);
    double y_loc = r * std::sin(t * 2. * M_PI);
    return o + x_loc * v0 + y_loc * v1;
  }

  double project(const Point& p) const {
    auto pp = p - o;
    double a = std::atan2(pp * v1, pp * v0);
    return (a >= .0 ? a : 2. * M_PI + a) / (2. * M_PI);
  }
};

struct NurbsCurve : public Curve {
  tinynurbs::Curve<double> nurbsCurve;
  
  NurbsCurve(int deg, const std::vector<double>& _knots, const std::vector<Point>& pts) {
    std::vector<glm::vec<3,double>> npts(pts.size());
    
    tmin = std::numeric_limits<double>::max();
    tmax = -std::numeric_limits<double>::max();
    
    for(auto& t : _knots) {
      tmin = std::min(tmin, t);
      tmax = std::max(tmax, t);
    }
    
    for(int i = 0; i < pts.size(); i++)
      npts[i] = {pts[i][0], pts[i][1], pts[i][2]};
    nurbsCurve = tinynurbs::Curve<double>(deg, _knots, npts);
  }
  
  Point pointOn(double t) const {
    const auto p = tinynurbs::curvePoint(nurbsCurve, t);
    return Point{p[0], p[1], p[2]};
  }
  
  double project(const Point& p) const {
    int closest_knot=-1;
    Point closest_pt;
    double min_d2 = std::numeric_limits<double>::max();
    int i0 = nurbsCurve.degree;
    int i1 = nurbsCurve.knots.size()-nurbsCurve.degree-1;
    for(int i=i0; i<=i1; i++) {
      Point p_curve = pointOn(nurbsCurve.knots[i]);
      double d2 = norm2(p - p_curve);
      if(d2 < min_d2) {
        //std::cout << "i=" << i << " t=" << nurbsCurve.knots[i] << " d=" << std::sqrt(d2) << " min_d=" << std::sqrt(min_d2) << '\n';
        closest_pt = p_curve;
        closest_knot = i;
        min_d2 = d2;
      }
    }
    
    int next_closest_knot = closest_knot;
    while(nurbsCurve.knots[next_closest_knot] == nurbsCurve.knots[closest_knot] && next_closest_knot < i1)
      next_closest_knot = next_closest_knot + 1; 
    int prev_closest_knot = closest_knot;
    while(nurbsCurve.knots[prev_closest_knot] == nurbsCurve.knots[closest_knot] && prev_closest_knot > i0)
      prev_closest_knot = prev_closest_knot - 1; 

    //okay closest_knot and next_closest_knot are two parameters which we now can use to find closest Point using any iterative approach
    //let us use simple /2 approach
    double t_1 = nurbsCurve.knots[prev_closest_knot];
    double t0 = nurbsCurve.knots[closest_knot];
    double t1 = nurbsCurve.knots[next_closest_knot];
    
    Point next_closest_pt = pointOn(nurbsCurve.knots[next_closest_knot]);
    Point prev_closest_pt = pointOn(nurbsCurve.knots[prev_closest_knot]);
    
    auto div2=[this, &p](double t0, double t1, Point p0, Point p1)
    {
      int count = 0;
      while(true) {
        double tmid = .5 * (t0 + t1);
        Point mid = pointOn(tmid);
        Point tangent = normalize(pointOn(tmid + (t1 - t0) * 1.e-3) - mid);
        
        if((p - mid) * tangent < 0) {
          p1 = mid;
          t1 = tmid;
        } else {
          p0 = mid;
          t0 = tmid;
        }
        count++;
        if(count == 13)
          break;
      }
      double tres = .5 * (t0 + t1);
      return std::array<double, 2> {tres, norm2(p - pointOn(tres))};
    };
    
    auto res_next = div2(t0, t1, closest_pt, next_closest_pt);
    auto res_prev = div2(t_1, t0, prev_closest_pt, closest_pt);
    
    return res_next[1] < res_prev[1] ? res_next[0] : res_prev[0];
  }
};
