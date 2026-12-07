#include "brep_curve.h"
#include "brep_surface.h"
#include <vector>

double urand() {
  return (double) rand() / (double) RAND_MAX;
}

double curand() {
  return 1. - 2. * urand();
}

int main() {
  std::ofstream of("test.txt");

  of << "lines: o\n";
  of << "(0,0,0) (11,0,0) (1,0,0)\n";
  of << "(0,0,0) (0,11,0) (0,1,0)\n";
  of << "(0,0,0) (0,0,11) (0,0,1)\n";

  Point q{2, 4, 1.3};
  of << "points: q\n";
  of << q << " 3.3 (0,1,0)\n";

  std::vector<double> knots{.0,.0,.0,.0,.4,.6,1.,1.,1.,1.};
  std::vector<Point> pts{{0,0,0},{0,0,0},{1,2,1},{3,3,-1},{5,1,0},{5,1,0}};
    
  NurbsCurve nb(3, knots, pts);
  of << "points: n\n";
  for(double t=0;t<1.;t+=0.02) {
    auto p = nb.pointOn(t);
    of << p << '\n';
  }

  of << "points: c\n";
  for(auto p : pts)
    of << p << " 3.3 (1,0,0)\n";
  for(auto k : knots)
    of << nb.pointOn(k) << " 4.2 (0,0,1)\n";


  of << "lines: qn\n";
  Point pp = nb.pointOn(nb.project(q));
  of << q << ' ' << pp << " (0,1,0)\n";
  of << "vectors: qqn\n";
  for(double t=0;t<1;t+=0.01) {
    Point qq = nb.pointOn(t);
    qq = qq + 0.22 * Point{curand(), curand(), curand()};
    Point pp = nb.pointOn(nb.project(qq));
    of << qq << ' ' << pp << " (.7,.7,0)\n";
  }

//  of.close();
//  return 0;

  CircleCurve c({5.3,3.3,2.3}, {0,0,1}, {0,1,0}, 2.2);
  of << "points: c\n";
  for(double t=0;t<1.;t+=0.02) {
    auto p = c.pointOn(t);
    of << p << '\n';
  }  
  of << "lines: qc\n";
  pp = c.pointOn(c.project(q));
  of << q << ' ' << pp << " (0,1,0)\n";
  

  LineCurve s({1.3,2.3,-3.3}, {7.3,1.1,-2.3});
  of << "points: s\n";
  for(double t=0;t<1.;t+=0.02) {
    auto p = s.pointOn(t);
    of << p << '\n';
  }  
  of << "lines: qs\n";
  pp = s.pointOn(s.project(q));
  of << q << ' ' << pp << " (0,1,0)\n";

//surfaces
//plane
  PlaneSurface pl;
  pl.v0 = {1.3,.3,.2};
  normalize(pl.v0);
  pl.v0 = pl.v0 * 3.3;
  pl.v1 = {0,1,0};
  pl.v1 = normalize(pl.v0^(pl.v0 ^ pl.v1));
  pl.v1 = pl.v1 * 2.2;
  pl.o = {-.2, 4.1, 7.};
  of << "points: pl\n";
  for(double v=0; v<1.; v+=0.03) {
    for(double u=0; u<1.; u+=0.03)
      of << pl.pointOn(u, v) << " 1.3 (" << u << "," << v << ",.5)\n";
  }
  double u,v;
  pl.project(q,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = pl.pointOn(u,v);
  of << "lines: qpl\n";
  of << q << ' ' << pp << " (0,1,1)\n";

//conical
  ConicalSurface cone;
  cone.o = {-.2, 8.1, -5.};
  cone.dir_z = {-.1,-1.3,-.3};
  normalize(cone.dir_z);
  cone.dir_x = {1,0,0};
  cone.dir_x = normalize(cone.dir_z^(cone.dir_z^cone.dir_x));
  cone.r = 3.3;
  cone.f = 0.4;

  of << "points: cone\n";
  for(double v=0; v<3.; v+=0.1) {
    for(double u=0; u<1.; u+=0.01)
      of << cone.pointOn(u, v) << " 1.3 (.5,.5," << u << ")\n";
  }
  cone.project(q,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = cone.pointOn(u,v);
  of << "lines: qcone\n";
  of << q << ' ' << pp << " (0,1,1)\n";

//revolution
  std::shared_ptr<RevolutionSurface> rev;
  {
    rev = std::shared_ptr<RevolutionSurface>(new RevolutionSurface(normalize(Point{1,-.3,.2})));
    rev->o = {0,11,0};
  }
  {
    std::vector<double> knots{.0,.0,.0,.0,.4,.6,1.,1.,1.,1.};
    std::vector<Point> pts{{0,11,4},{0,11,4},{1,11,5},{3,11,0},{5,11,3},{5,11,3}};
    
    rev->generatrix = std::shared_ptr<Curve>(new NurbsCurve(3, knots, pts));
    of << "points: rev_gen\n";
    for(double t=0;t<1.;t+=0.02) {
      auto p = rev->generatrix->pointOn(t);
      of << p << '\n';
    }
  }
  of << "points: rev_surf\n";
  for(double v=0; v<1.; v+=0.01) {
    for(double u=0; u<1.; u+=0.01)
      of << rev->pointOn(u, v) << " 1.3 (" << u << ',' << v << ",.5)\n";
  }
  
  rev->project(q,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = rev->pointOn(u,v);
  of << "lines: qrev\n";
  of << q << ' ' << pp << " (0,1,1)\n";

//nurbs
  std::shared_ptr<Surface> nbs;
  
  {
    std::vector<double> knots_u{.0,.0,.0,.0,.4,.6,1.,1.,1.,1.};
    std::vector<double> knots_v{.0,.0,.0,.0,.3,.5,.7,1.,1.,1.,1.};
    std::vector<std::vector<Point>> pts{{{0,0,0},{0,0,0},{1,-1,0},{3,3,0},{5,1,0},{5,1,0}},
                                        {{0,0,0},{0,0,0},{1,-1,0},{3,3,0},{5,1,0},{5,1,0}},

                                        {{0,1,1},{0,1,1},{1,-1.7,1},{3,3.1,1},{5,1,1},{5,1,1}},
                                        {{0,-1.3,2},{0,-1.3,2},{1,-1.3,2},{3,2.2,2},{5,1,2},{5,1,2}},
                                        {{0,.3,3},{0,.3,3},{1,-1,3},{3,3.5,3},{5,1.3,3},{5,1,3}},

                                        {{0,0,3},{0,0,3},{1,-1,3},{3,3,3},{5,1,3},{5,1,3}},
                                        {{0,0,3},{0,0,3},{1,-1,3},{3,3,3},{5,1,3},{5,1,3}}
                                        };
    nbs = std::shared_ptr<Surface>(new NurbsSurface(3,3,knots_u,knots_v, pts));
  }

  of << "points: nurbs_surf\n";
  for(double v=0; v<1.; v+=0.01) {
    for(double u=0; u<1.; u+=0.01)
      of << nbs->pointOn(u, v) << " 1.3 (" << u << ',' << v << ",.5)\n";
  }
  
  NurbsSurface* nbs_ = (NurbsSurface*) nbs.get();
  for(double u : nbs_->nurbsSurf.knots_u) {
    for(double v=0;v<1;v+=0.01)
      of << nbs->pointOn(u,v) << " 2.2 (1,1,1)\n";
  }

  for(double v : nbs_->nurbsSurf.knots_v) {
    for(double u=0;u<1;u+=0.01)
      of << nbs->pointOn(u,v) << " 2.2 (1,1,1)\n";
  }

 
  of << "lines: qqnbs\n";
  for(double v=.0; v<1.; v+=0.011) {
    for(double u=.0; u<1.; u+=0.011) {
      Point pt = nbs->pointOn(u, v) + .22 * Point{curand(), curand(), curand()};
      double uu, vv;
      nbs->project(pt, uu, vv);
      Point ppt = nbs->pointOn(uu, vv);
      of << pt << ' ' << ppt << " (.7,.7,.1)\n";
    }
  }
  

  nbs->project(q,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = nbs->pointOn(u,v);
  of << "lines: qnbs\n";
  of << q << ' ' << pp << " (0,1,1)\n";

/*
  Point qq = nbs->pointOn(.73,.4);
  nbs->project(qq,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = nbs->pointOn(u,v);
  of << "vectors: qnbs\n";
  of << qq << ' ' << pp << " (0,1,1)\n";
*/


//linear extrusion
  std::shared_ptr<LinearExtrusionSurface> linex;
  {
    linex = std::shared_ptr<LinearExtrusionSurface>(new LinearExtrusionSurface(Point{.0,1.3,.0}));
  }
  {
    std::vector<double> knots{.0,.0,.0,.0,.4,.6,1.,1.,1.,1.};
    std::vector<Point> pts{{0,-3,4},{0,-3,4},{1,-3,5},{3,-3,0},{5,-3,3},{5,-3,3}};
    
    linex->generatrix = std::shared_ptr<Curve>(new NurbsCurve(3, knots, pts));
    of << "points: linex_gen\n";
    for(double t=0;t<1.;t+=0.02) {
      auto p = linex->generatrix->pointOn(t);
      of << p << '\n';
    }
  }
  of << "points: linex_surf\n";
  for(double v=0; v<1.; v+=0.01) {
    for(double u=0; u<1.; u+=0.01)
      of << linex->pointOn(u, v) << " 1.3 (" << u << ',' << v << ",.5)\n";
  }
  
  linex->project(q,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = linex->pointOn(u,v);
  of << "lines: qlinex\n";
  of << q << ' ' << pp << " (0,1,1)\n";

  of << "lines: qqlinex\n";
  for(double v=0; v<1.; v+=0.01) {
    for(double u=0; u<1.; u+=0.01) {
      Point pt = linex->pointOn(u, v) + .22 * Point{curand(), curand(), curand()};
      double uu, vv;
      linex->project(pt, uu, vv);
      Point ppt = linex->pointOn(uu, vv);
      of << pt << ' ' << ppt << " (.7,.7,.1)\n";
    }
  }


//toroidal
  std::shared_ptr<ToroidalSurface> tor;
  {
    tor = std::shared_ptr<ToroidalSurface>(new ToroidalSurface(Point{-1.3,-1.3,-2.2}, Point{.3,.3,1.}, 1.7, 2.2));
  }
  of << "points: tor_surf\n";
  for(double v=0; v<1.; v+=0.01) {
    for(double u=0; u<1.; u+=0.01)
      of << tor->pointOn(u, v) << " 1.3 (" << u << ',' << v << ",.5)\n";
  }
  
  tor->project(q,u,v);
  std::cout << "u=" << u << " v=" << v << '\n';
  pp = tor->pointOn(u,v);
  of << "lines: qtor\n";
  of << q << ' ' << pp << " (0,1,1)\n";

  of << "lines: qqtor\n";
  for(double v=0; v<1.; v+=0.01) {
    for(double u=0; u<1.; u+=0.01) {
      Point pt = tor->pointOn(u, v) + .22 * Point{curand(), curand(), curand()};
      double uu, vv;
      tor->project(pt, uu, vv);
      Point ppt = tor->pointOn(uu, vv);
      of << pt << ' ' << ppt << " (.7,.7,.1)\n";
    }
  }

  of.close();
  return 0;
}
