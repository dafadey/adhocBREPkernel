#pragma once

#include <memory>
#include <vector>
#include <array>

#include <step.h>
#include <point.h>
#include <brep_curve.h>
#include <shared_edge.h>
#include <oriented_edge.h>
#include <brep_surface.h>
#include <face.h>

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
struct Converter {
  step_type stepTokens;
  void readSTEP(const char* filename);
  std::vector<std::shared_ptr<Face_type>> shell;
  
  //mandatory data
  std::map<int, std::shared_ptr<Point_type>> STEPid_2_point;
  std::map<int, std::shared_ptr<SharedEdge_type>> STEPid_2_sharedEdge;
  //misc data
  std::map<int, std::shared_ptr<Edge_type>> STEPid_2_edge;
  std::map<int, std::shared_ptr<Face_type>> STEPid_2_face;
  
  std::shared_ptr<Point_type> makePoint(const vertex_token* v);
  Point_type rawPoint(int pid);
  Point_type rawDir(int dir_id);
  Point_type rawVector(int vid);
  std::array<Point_type, 3> rawAxes(int aid); // o x y (?)
  std::array<Point_type, 2> rawAxis(int aid); // o x
  
  std::shared_ptr<Curve> makeLine(const line_token* c);
  std::shared_ptr<Curve> makeCircle(const circle_token* c);
  std::shared_ptr<Curve> makeNurbsCurve(const nurbs_curve_token* c);
  std::shared_ptr<Curve> makeCurve(int curve_id);
  
  std::shared_ptr<Surface> makePlane(const plane_surf_token* s);
  std::shared_ptr<Surface> makeCylinder(const cyl_surf_token* s);
  std::shared_ptr<Surface> makeCone(const conical_surf_token* s);
  std::shared_ptr<Surface> makeRev(const rev_surf_token* s);
  std::shared_ptr<Surface> makeNurbs(const nurbs_surf_token* s);
  std::shared_ptr<Surface> makeLinExtr(const lin_extr_surf_token* s);
  std::shared_ptr<Surface> makeToroidal(const toroidal_surf_token* s);
};

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Point_type> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makePoint(const vertex_token* v) {
  int pid = v->point_id;
  if(STEPid_2_point.find(pid) != STEPid_2_point.end())
    return STEPid_2_point[pid];

  auto STEPpoint = dynamic_cast<cartpoint_token*>(stepTokens[pid].get());
  if(!STEPpoint) {
    std::cerr << "ERROR: expected point with id " << pid << " got something else\n";
    return std::shared_ptr<Point_type>();
  }
  
  std::shared_ptr<Point_type> point(new Point_type{STEPpoint->coords[0], STEPpoint->coords[1], STEPpoint->coords[2]});
  STEPid_2_point[pid] = point;
  return point;
};

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
Point_type Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::rawPoint(int pid) {
  auto STEPpoint = dynamic_cast<cartpoint_token*>(stepTokens[pid].get());
  if(!STEPpoint) {
    std::cerr << "ERROR: expected point with id " << pid << " got something else\n";
    return Point_type{0,0,0};
  }
  return Point_type{STEPpoint->coords[0], STEPpoint->coords[1], STEPpoint->coords[2]};
};

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
Point_type Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::rawDir(int dir_id) {
  auto STEPdir = dynamic_cast<direction_token*>(stepTokens[dir_id].get());
  if(!STEPdir) {
    std::cerr << "ERROR: expected direction with id " << dir_id << " got something else\n";
    return Point_type{0,0,0};
  }
  return Point_type{STEPdir->coords[0], STEPdir->coords[1], STEPdir->coords[2]};
};

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
Point_type Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::rawVector(int vid) {
  auto STEPvector = dynamic_cast<vector_token*>(stepTokens[vid].get());
  if(!STEPvector) {
    std::cerr << "ERROR: expected vector with id " << vid << " got something else\n";
    return Point_type{0,0,0};
  }
  return STEPvector->len * rawDir(STEPvector->direction_id);
};

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::array<Point_type, 3> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::rawAxes(int aid) {
  std::array<Point_type, 3> res;
  auto STEPaxes = dynamic_cast<axes_token*>(stepTokens[aid].get());
  if(!STEPaxes) {
    std::cerr << "ERROR: expected axes with id " << aid << " got something else\n";
    return res;
  }
  Point_type o = rawPoint(STEPaxes->origin_id);  
  Point_type d0 = rawDir(STEPaxes->direction0_id);  
  Point_type d1 = rawDir(STEPaxes->direction1_id);  
  res[0] = o;
  res[1] = d0;
  res[2] = d1;
  return res;
};

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::array<Point_type, 2> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::rawAxis(int aid) {
  std::array<Point_type, 2> res;
  auto STEPaxes = dynamic_cast<axis_token*>(stepTokens[aid].get());
  if(!STEPaxes) {
    std::cerr << "ERROR: expected axes with id " << aid << " got something else\n";
    return res;
  }
  Point_type o = rawPoint(STEPaxes->origin_id);  
  Point_type d0 = rawDir(STEPaxes->direction_id);  
  res[0] = o;
  res[1] = d0;
  return res;
};

// curve makers

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Curve> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeLine(const line_token* c) {
  auto p0 = rawPoint(c->origin_id);
  auto  p1 = p0 + rawVector(c->vector_id);
  return std::shared_ptr<Curve>(new LineCurve(p0, p1));
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Curve> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeCircle(const circle_token* c) {
  auto axx = rawAxes(c->axes_id);
  Point_type x0 = normalize(axx[1]);
  Point_type z0 = normalize(axx[2]);
  Point_type y0 = normalize(x0 ^ z0);
  return std::shared_ptr<Curve>(new CircleCurve(axx[0], z0, y0, c->r));
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Curve> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeNurbsCurve(const nurbs_curve_token* c) {
  int deg = c->deg;
  std::vector<double> knots;
  std::vector<Point_type> pts;
  for(int i=0;i<c->knot_orders.size();i++)
  {
    for(int j = 0; j < c->knot_orders[i]; j++)
      knots.push_back(c->knots[i]);
  }
  for(int i : c->control_pts_ids)
    pts.push_back(rawPoint(i));
    
  return std::shared_ptr<Curve>(new NurbsCurve(deg, knots, pts));
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Curve> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeCurve(int curve_id) {
  auto trimmed_curve = dynamic_cast<trimmed_curve_token*>(stepTokens[curve_id].get());
  if(trimmed_curve)
    curve_id = trimmed_curve->curve_id; // we treat trimmed curve as just a proxy for real curve
  //TO DO: direction?
  
  auto STEPline = dynamic_cast<line_token*>(stepTokens[curve_id].get());
  auto STEPcircle = dynamic_cast<circle_token*>(stepTokens[curve_id].get());
  auto STEPnurbs = dynamic_cast<nurbs_curve_token*>(stepTokens[curve_id].get());
  std::shared_ptr<Curve> curve{};
  if(STEPline)
    curve = makeLine(STEPline);
  else if(STEPcircle)
    curve = makeCircle(STEPcircle);
  else if(STEPnurbs)
    curve = makeNurbsCurve(STEPnurbs);
  return curve;
}

//surface makers
template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makePlane(const plane_surf_token* Ss) {
  auto axes = rawAxes(Ss->axes_id);
  auto s = new PlaneSurface;
  s->o = axes[0];
  s->v0 = axes[2];
  s->v1 = axes[2] ^ axes[1];
  return std::shared_ptr<Surface>(s);
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeCylinder(const cyl_surf_token* Ss) {
  auto axes = rawAxes(Ss->axes_id);
  auto s = new ConicalSurface;
  s->o = axes[0];
  s->dir_x = axes[2];
  s->dir_z = axes[1];
  s->r = Ss->r;
  s->f = .0;
  return std::shared_ptr<Surface>(s);
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeCone(const conical_surf_token* Ss) {
  auto axes = rawAxes(Ss->axes_id);
  auto s = new ConicalSurface;
  s->o = axes[0];
  s->dir_x = axes[2];
  s->dir_z = axes[1];
  s->r = Ss->r;
  s->f = Ss->f;
  return std::shared_ptr<Surface>(s);
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeRev(const rev_surf_token* Ss) {
  auto axis = rawAxis(Ss->axis_id);
  auto s = new RevolutionSurface(axis[1]);
  s->o = axis[0];
  s->generatrix = makeCurve(Ss->curve_id);
  return std::shared_ptr<Surface>(s);
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeNurbs(const nurbs_surf_token* Ss) { 
  
  int nu = Ss->control_pts_ids.size();
  int nv = Ss->control_pts_ids[0].size();
  
  std::vector<std::vector<Point>> pts(nv);
  for(int i=0;i<nv;i++) {
    pts[i].resize(nu);
    for(int j=0;j<nu;j++)
      pts[i][j] = rawPoint(Ss->control_pts_ids[j][i]);
  }
  
  auto unroll_knots = [&](const std::vector<int>& knot_orders, const std::vector<double>& knots) {
    std::vector<double> unrolled_knots;
    for(int i=0;i<knots.size();i++) {
      for(int j=0;j<knot_orders[i];j++)
        unrolled_knots.push_back(knots[i]);
    }
    return unrolled_knots;
  };
  
  std::vector<double> u_knots = unroll_knots(Ss->u_knot_orders, Ss->u_knots);
  std::vector<double> v_knots = unroll_knots(Ss->v_knot_orders, Ss->v_knots);

  return std::shared_ptr<Surface>(new NurbsSurface(Ss->deg_u, Ss->deg_v, u_knots, v_knots, pts));
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeLinExtr(const lin_extr_surf_token* Ss) {
  auto extr_vec = rawVector(Ss->vector_id);
  auto s = new LinearExtrusionSurface(extr_vec);
  s->generatrix = makeCurve(Ss->curve_id);
  return std::shared_ptr<Surface>(s);
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
std::shared_ptr<Surface> Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::makeToroidal(const toroidal_surf_token* Ss) {
  auto axes = rawAxes(Ss->axes_id);
  return std::shared_ptr<Surface>(new ToroidalSurface(axes[0], axes[1], Ss->R, Ss->r));
}

template <typename Point_type, typename SharedEdge_type, typename Edge_type, typename Face_type>
void Converter<Point_type, SharedEdge_type, Edge_type, Face_type>::readSTEP(const char* filename) {
  stepTokens = read_step_tokens(filename);
  //for each face create it will all stuff needed  
  for(auto& it : stepTokens) {
    aface_token* STEPface = dynamic_cast<aface_token*>(it.second.get());
    if(!STEPface)
      continue;
    auto face = std::shared_ptr<Face_type>(new Face_type);
    STEPid_2_face[it.first] = face; //misc
    std::cout << "found face with id " << it.first << '\n';
    for(int bid : STEPface->bound_ids) {
      auto STEPbound = dynamic_cast<bound_token*>(stepTokens[bid].get());
      if(!STEPbound) {
        std::cerr << "ERROR: expected bound with id " << bid << " got something else\n";
        continue;
      }
      int lid = STEPbound->eloop_id;
      auto STEPloop = dynamic_cast<eloop_token*>(stepTokens[lid].get());
      if(!STEPloop) {
        std::cerr << "ERROR: expected loop with id " << lid << " got something else\n";
        continue;
      }
      auto loop = std::shared_ptr<Loop<Edge_type>>(new Loop<Edge_type>);
      for(int eid : STEPloop->e_ids) {
        auto STEPedge = dynamic_cast<oriented_edge_token*>(stepTokens[eid].get());
        if(!STEPedge) {
          std::cerr << "ERROR: expected edge with id " << eid << " got something else\n";
          continue;
        }

        int se_id = STEPedge->se_id;
        auto STEPshared_edge = dynamic_cast<edge_token*>(stepTokens[se_id].get());
        if(!STEPshared_edge) {
          std::cerr << "ERROR: expected shared_edge with id " << se_id << " got something else\n";
          continue;
        }
        
        //read geometry
        //read vertices
        int v0_id = STEPshared_edge->v0_id;
        int v1_id = STEPshared_edge->v1_id;
        int curve_id = STEPshared_edge->curve_id;
        
        auto STEPv0 = dynamic_cast<vertex_token*>(stepTokens[v0_id].get());
        auto STEPv1 = dynamic_cast<vertex_token*>(stepTokens[v1_id].get());
        if(!STEPv0 || !STEPv1) {
          std::cerr << "ERROR: either " << v0_id << " or " << v1_id << " are not indexes of STEP vertices\n";
          continue;
        }
        
        auto v0 = makePoint(STEPv0);
        auto v1 = makePoint(STEPv1);

        std::shared_ptr<Curve> curve = makeCurve(curve_id);
        
        if(!curve) {
          std::cerr << "ERROR(soft): curve with id " << curve_id << " is not line/circle/nurbs\n";
          continue;
        }
        
        std::shared_ptr<SharedEdge_type> sharedEdge{};
        if(STEPid_2_sharedEdge.find(se_id) != STEPid_2_sharedEdge.end())
          sharedEdge = STEPid_2_sharedEdge[se_id];
        else {
          sharedEdge = std::shared_ptr<SharedEdge_type>(new SharedEdge_type(curve, v0, v1, STEPshared_edge->dir));
          sharedEdge->printMe(std::cout);
          STEPid_2_sharedEdge[se_id] = sharedEdge;
        }
        
        auto edge = std::shared_ptr<Edge_type>(new Edge_type(sharedEdge, STEPedge->dir));
        edge->STEPid = STEPedge->id;
        if(STEPbound->dir == false) {
          std::cout << "face#" << STEPface->id << " \treversing edge " << STEPedge->id << " with original direction " << (STEPedge->dir ? 'T' : 'F') << "!\n";
          edge->direction = !edge->direction;
        }
        
        STEPid_2_edge[eid] = edge; // misc
        loop->push_back(edge);      
      
      }
      
      if(!STEPbound->dir && loop->size() > 1) {
        std::cout << "face#" << STEPface->id << " reversing boundary!\n";
        for(int i = 0; i < loop->size() / 2; i++)
          std::swap((*loop)[i],(*loop)[loop->size()-1-i]);
      }
      
      face->loops.push_back(loop);
    }
    face->STEPid = STEPface->id;
    
    const int surf_id = STEPface->surf_id;
    
    auto STEPplane = dynamic_cast<plane_surf_token*>(stepTokens[surf_id].get());
    auto STEPcyl = dynamic_cast<cyl_surf_token*>(stepTokens[surf_id].get());
    auto STEPconincal = dynamic_cast<conical_surf_token*>(stepTokens[surf_id].get());
    auto STEPrev = dynamic_cast<rev_surf_token*>(stepTokens[surf_id].get());
    auto STEPnurbs = dynamic_cast<nurbs_surf_token*>(stepTokens[surf_id].get());
    auto STEPlinextr = dynamic_cast<lin_extr_surf_token*>(stepTokens[surf_id].get());
    auto STEPtoroidal = dynamic_cast<toroidal_surf_token*>(stepTokens[surf_id].get());
    std::shared_ptr<Surface> surf;
    if(STEPplane)
      surf = makePlane(STEPplane);
    else if(STEPcyl)
      surf = makeCylinder(STEPcyl);
    else if(STEPconincal)
      surf = makeCone(STEPconincal);
    else if(STEPrev)
      surf = makeRev(STEPrev);
    else if(STEPnurbs)
      surf = makeNurbs(STEPnurbs);
    else if(STEPlinextr)
      surf = makeLinExtr(STEPlinextr);
    else if(STEPtoroidal)
      surf = makeToroidal(STEPtoroidal);
    else {
      std::cerr << "ERROR(soft): surface with id " << surf_id << " is not plane/cylinder/cone/revolution_surface/nurbs\n";
      continue;
    }
    
    face->surf = surf;
    
    shell.push_back(face);
  }
}
