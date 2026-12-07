#pragma once

#include <memory>
#include <cmath>
#include <limits>
#include <iostream>
#include <fstream>
#include <string>
#include <tinynurbs/tinynurbs.h>

#include "point.h"
#include "brep_curve.h"

struct Surface {
  double umin{.0};
  double umax{1.};
  double vmin{.0};
  double vmax{1.};
  bool ucyclic{};
  bool vcyclic{};
  virtual Point pointOn(double u, double v) const = 0;
  virtual void project(const Point& p, double& u, double& v) const = 0;
  virtual std::string typeName() const { return "Surface";} 
};

struct PlaneSurface : public Surface {
  Point o;
  Point v0; //not normalized
  Point v1; //not normalized
  //v0 * v1 = 0
  
  Point pointOn(double u, double v) const {
    return o + u * v0 + v * v1;
  }
  
  void project(const Point& p, double& u, double& v) const {
    Point n = normalize(v0 ^ v1);
    Point pp = p-o - ((p-o) * n) * n;
    u = pp * v0 / norm2(v0); 
    v = pp * v1 / norm2(v1);
  }
  
  std::string typeName() const { return "Planar";} 
};

struct ConicalSurface : public Surface {
  Point o;
  Point dir_z; //normalized
  Point dir_x; //normalized
  //dir_z * dir_x = 0
  double r; // base radius (at o)
  double f; // factor
  
  ConicalSurface() {ucyclic = true;}
  
  Point pointOn(double u, double v) const {
    Point dir_y = dir_z ^ dir_x;
    return o + dir_z * v + dir_x * (r-f*v) * std::cos(u*2.*M_PI) + dir_y * (r-f*v) * std::sin(u*2.*M_PI);
  }
  
  void project(const Point& p, double& u, double& v) const {  
    Point pp = p-o;
    double h = pp * dir_z;
    pp = pp - (pp * dir_z) * dir_z;
    double R = norm(pp);
    Point dir_y = dir_z ^ dir_x;
    double a = std::atan2(pp * dir_y, pp * dir_x);
    u = (a >= .0 ? a : 2. * M_PI + a) / (2. * M_PI);
    /*
    std::ofstream of("project.txt");
    of << "vectors: pp\n";
    of << o << ' ' << o + pp << '\n';
    of << o << ' ' << o + dir_x << " (1,0,0)" << '\n';
    of << o << ' ' << o + dir_y << " (0,1,0)" << '\n';
    of << o << ' ' << o + dir_z << " (0,0,1)" << '\n';
    of.close();*/
    v = (h-f*R+f*r) / (1.+f*f);
  }

  std::string typeName() const { return "Conical";} 

};

struct RevolutionSurface : public Surface {
  Point o;
  std::shared_ptr<Curve> generatrix;
  
  RevolutionSurface(const Point& dir) : dir_z(dir) {
    ucyclic = true;
    update_local_coordinates();
  }
  
  void setDir_z(const Point& _dir_z) {
    dir_z = _dir_z;
    loc_coords_valid = false;
  }
  
  void update_local_coordinates() const {
    if(loc_coords_valid)
      return;
    Point x = std::abs(Point{1,0,0}*dir_z) > std::abs(Point{0,1,0}*dir_z) ? Point{0,1,0} : Point{1,0,0};
    dir_y = normalize(dir_z ^ x); 
    dir_x = dir_y ^ dir_z;
    loc_coords_valid = true;
  }
  
  Point rotate(const Point& _r, double u) const {
    Point r = _r - o;
    Point rz = (r * dir_z) * dir_z;
    Point rp = r - rz;
    //rotate rp
    update_local_coordinates();
    double x_loc = rp * dir_x;
    double y_loc = rp * dir_y;
    double a = u * 2. * M_PI;
    double x_loc_ = x_loc * std::cos(a) - y_loc * std::sin(a);
    double y_loc_ = y_loc * std::cos(a) + x_loc * std::sin(a);
    rp = x_loc_ * dir_x + y_loc_ * dir_y;
    return o + rp + rz;
  }
  
  Point pointOn(double u, double v) const { // u is for agnle v is for curve parameter
    Point r = generatrix->pointOn(v);
    return rotate(r, u);
  }
  
  void project(const Point& p, double& u, double& v) const {  
    //find 2 closest
    const double da = 1. / 32.;
    double r2min = std::numeric_limits<double>::max();
    double a0;
    double v0;
    for(double a = 0; a < 1.; a += da) {
      v = generatrix->project(rotate(p, -a));
      Point pp = pointOn(a, v);
      double r2 = norm2(p - pp);
      if(r2 < r2min) {
        v0 = v;
        a0 = a;
        r2min = r2;
      }
    }
    double v_1 = generatrix->project(rotate(p, -(a0-da)));
    double v1 = generatrix->project(rotate(p, -(a0+da)));
    double a1 = a0+da;
    if(norm2(pointOn(a0-da, v_1)-p) < norm2(pointOn(a0+da, v1)-p)) {
      a1 = a0-da;
      v1 = v_1;
    }
    a1 = a1 > 1. ? a1-1. : a1;
    int count = 0;
    while(true) {
      double amid = .5*(a0+a1);
      double vmid = generatrix->project(rotate(p, -amid));
      if(norm2(pointOn(a0, v0)-p) < norm2(pointOn(a1, v1)-p)) {
        a1 = amid;
        v1 = vmid;
      } else {
        a0 = amid;
        v0 = vmid;
      }
      count++;
      if(count == 13)
        break;
    }
    u = .5*(a0+a1);
    v = .5*(v0+v1);
  }

  std::string typeName() const { return "Revolution";} 

private:
  Point dir_z; //normalized (axis of rotation)
  mutable Point dir_x{};
  mutable Point dir_y{};
  mutable bool loc_coords_valid{};
};

struct NurbsSurface : public Surface {
  tinynurbs::Surface<double> nurbsSurf{};
  
  NurbsSurface(int deg_u, int deg_v, const std::vector<double>& _knots_u, const std::vector<double>& _knots_v, const std::vector<std::vector<Point>>& pts) {
    nurbsSurf.degree_u = deg_u;
    nurbsSurf.degree_v = deg_v;
    nurbsSurf.knots_u = _knots_u;
    nurbsSurf.knots_v = _knots_v;
    nurbsSurf.control_points.resize(pts[0].size(), pts.size());
    
    vmin = std::numeric_limits<double>::max();
    vmax = -std::numeric_limits<double>::max();
    umin = std::numeric_limits<double>::max();
    umax = -std::numeric_limits<double>::max();
    
    for(auto& k : _knots_u) {
      umin = std::min(umin, k);
      umax = std::max(umax, k);
    }
    
    for(auto& k : _knots_v) {
      vmin = std::min(vmin, k);
      vmax = std::max(vmax, k);
    }
      
    for(int j=0; j<pts.size(); j++) {
      for(int i=0; i<pts[j].size(); i++) {
        nurbsSurf.control_points(i,j) = {pts[j][i][0], pts[j][i][1], pts[j][i][2]};
      }
    }
  }
  
  Point pointOn(double u, double v) const {
    const auto p = tinynurbs::surfacePoint(nurbsSurf, u, v);
    return Point{p[0], p[1], p[2]};
  }
  
  void project(const Point& p, double& u, double& v) const {
  //find closest u,v over knots
    const auto& s = nurbsSurf;
    double r2min = std::numeric_limits<double>::max();
    const int nv = s.knots_v.size();
    const int nu = s.knots_u.size();
    int i0, j0;
    for(int j=s.degree_v; j < nv-s.degree_v; j++) {
      for(int i=s.degree_u; i < nu-s.degree_u; i++) {
        Point pp = pointOn(s.knots_u[i], s.knots_v[j]);
        //of << p << ' ' << pp << " (" << s.knots_u[i] << ',' << s.knots_v[j] << ",0)\n";
        double r2 = norm2(pp - p);
        if(r2 < r2min) {
          r2min = r2;
          i0 = i;
          j0 = j;
        }
      }
    }

    //find neighboring quads in uv
    auto range = [](int i, int i0, int i1) {
      return std::min(std::max(i, i0), i1);
    };
    
    auto rangeU = [&](int i) {
      return std::min(std::max(i, 0), nu-1);
    };
    
    auto rangeV = [&](int i) {
      return std::min(std::max(i, 0), nv-1);
    };
    
    auto half=[&](double& u0, double& v0, double& u1, double& v1) {
      //A-0,0 B-0,1 C-1,1 D-1,0
      /*
      D------CD------C
      |      |       |
      |      |       |
      DA-----o------BC
      |      |       |
      |      |       |
      A------AB------B
      */
      int count = 0;
      double d = std::numeric_limits<double>::max();
      struct quad {
        quad() = default;
        quad(double _r, double i) : r(_r), id(i) {}
        double r{};
        int id{};
      };
      std::array<quad, 25> nbrs;
      while(true) {
        double du = u1 - u0;
        double dv = v1 - v0;
        for(int j=0;j<=4;j++) {
          for(int i=0;i<=4;i++)
            nbrs[j*5+i] = quad(norm2(pointOn(u0+(double)i*du*.2, v0+(double)j*dv*.2)-p), j*5+i);
        }
        std::sort(nbrs.begin(), nbrs.end(), [](const quad& q0, const quad& q1) {return q0.r < q1.r;});
                
        int i = nbrs[0].id % 5;
        int j = nbrs[0].id / 5;
        
        double uc = u0+(double)i*du*.2;
        double vc = v0+(double)j*dv*.2;
        
        u0 = uc - du*.25;
        u1 = uc + du*.25;
        v0 = vc - dv*.25;
        v1 = vc + dv*.25;
        d = nbrs[0].r;
        
        count++;
        if(count == 7)
          break;
      }
      return d;
    };

    double dmin = std::numeric_limits<double>::max();
    auto test=[&](int i, int j) {
      double u0 = s.knots_u[rangeU(i-1)]; 
      double v0 = s.knots_v[rangeV(j-1)];
      double u1 = s.knots_u[rangeU(i)]; 
      double v1 = s.knots_v[rangeU(j)];
      double d = half(u0,v0,u1,v1);
      if(d < dmin) {
        dmin = d;
        u = .5*(u0+u1);
        v = .5*(v0+v1);
      }
    };

    test(i0,j0);
    test(i0+1,j0);
    test(i0+1,j0+1);
    test(i0,j0+1);
    
  }

  std::string typeName() const { return "NURBS";} 

};

struct LinearExtrusionSurface : public Surface {
  Point extr_vec;
  std::shared_ptr<Curve> generatrix;
  
  LinearExtrusionSurface(const Point& dir) : extr_vec(dir) {}
  
  Point pointOn(double u, double v) const { // u is for extrusion depth v is for curve parameter
    return generatrix->pointOn(v) + u * extr_vec;
  }
  
  void project(const Point& p, double& u, double& v) const {  
    v = generatrix->project(p);
    Point pp = generatrix->pointOn(v);
    u = (p - pp) * extr_vec;
    u /= norm2(extr_vec);
  }

  std::string typeName() const { return "LinearExtrusion";} 
};

struct ToroidalSurface : public Surface {
  Point o;
  double R;
  double r;
  
  void setDir_z(const Point& _dir_z) {
    z0 = normalize(_dir_z);
    update_local_coordinates();
  }
  
  void update_local_coordinates() const {
    x0[0]=1;
    x0[1]=0;
    x0[2]=0;
    if(std::abs(x0*z0) > .8) {
      x0[0]=0;
      x0[1]=1;
    }
    y0 = normalize(x0^z0);
    x0 = z0 ^ y0;
  }
  
  ToroidalSurface(const Point& _o, const Point& z, double _R, double _r) : o(_o), z0(normalize(z)), R(_R), r(_r) {
    ucyclic = true;
    vcyclic = true;
    update_local_coordinates();
  }
  
  Point pointOn(double u, double v) const { // u is for travel along R v is for travel along r
    Point xloc = x0 * std::cos(u*2.*M_PI) + y0 * std::sin(u*2.*M_PI);
    return o + R*xloc + r*(xloc * std::cos(v*2.*M_PI) + z0*std::sin(v*2*M_PI));
  }
  
  void project(const Point& p, double& u, double& v) const {  
    Point po = p-o;
    u = std::atan2(po*y0, po*x0);
    u = u < .0 ? 2.*M_PI + u : u;
    double por = norm(po - (po*z0)*z0);
    double poz = po * z0;
    v = std::atan2(poz, por - R);
    
    if(R + r*std::cos(v) < .0) { // degenerated case
      double z = std::sqrt(r*r - R*R);
      z = poz < .0 ? -z : z; 
      v = std::atan2(z, -R);
    }
    
    v = v < .0 ? 2.*M_PI + v : v;

    u /= 2.*M_PI;
    v /= 2.*M_PI;
  }

  std::string typeName() const { return "LinearExtrusion";} 
  private:
  Point z0; // normalized
  mutable Point x0; // normalized
  mutable Point y0; // normalized
};
