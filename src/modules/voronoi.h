#ifndef _H_VORONOI
#define _H_VORONOI

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "core/lj2d.h"


// 精确二维周期性半平面裁剪 Voronoi 剖分
// 返回每个粒子的 Voronoi 配位数 z_out[i] 与局域六次键取向序参量:
//   ψ_6(r_i) = (1 / z_i) * sum_{m=1}^{z_i} exp(i 6 θ_m^i)
struct _VorCand {
  double   dx, dy, r2;
  uint32_t id;
};

struct _VorVert {
  double  x, y;
  int32_t edge_id; // 从当前顶点出发到下一顶点的边对应的邻居 id (-1 为初始边界)
};

static inline void calc_voronoi_psi6(const LJ2D &sys, double *psi6_re, double *psi6_im,
                                     uint32_t *z_out) {
  constexpr uint32_t    MAX_V = 64;
  _VorVert              poly[MAX_V], next_poly[MAX_V];
  std::vector<_VorCand> cands;
  cands.reserve(128);

  const double   half_box = .5 * std::min(sys.Lx, sys.Ly);
  const uint32_t max_rx   = sys.ncx / 2;
  const uint32_t max_ry   = sys.ncy / 2;

  for (uint32_t i = 0; i < sys.N; i++) {
    double   xi = sys.xs[i];
    double   yi = sys.ys[i];
    uint32_t ci = (uint32_t)sys.cell_of[i];
    uint32_t cx = ci % sys.ncx;
    uint32_t cy = ci / sys.ncx;

    // 从小邻格半径开始收集候选邻居; 若稀薄气体导致截断圆未包住 2 R_max 则自动扩圈
    uint32_t rx = (sys.ncx == 1) ? 0u : 1u;
    uint32_t ry = (sys.ncy == 1) ? 0u : 1u;
    uint32_t nv = 0;

    for (;;) {
      cands.clear();
      if (sys.ncells == 1 || (rx >= max_rx && ry >= max_ry)) {
        for (uint32_t j = 0; j < sys.N; j++) {
          if (j == i)
            continue;
          double dx = min_img(sys.xs[j] - xi, sys.Lx);
          double dy = min_img(sys.ys[j] - yi, sys.Ly);
          cands.push_back({dx, dy, dx * dx + dy * dy, j});
        }
      } else {
        int32_t ix_max = (int32_t)rx;
        int32_t iy_max = (int32_t)ry;
        for (int32_t doy = -iy_max; doy <= iy_max; doy++) {
          uint32_t ny_i = (uint32_t)(((int32_t)cy + doy + (int32_t)sys.ncy) % (int32_t)sys.ncy);
          for (int32_t dox = -ix_max; dox <= ix_max; dox++) {
            uint32_t nx_i = (uint32_t)(((int32_t)cx + dox + (int32_t)sys.ncx) % (int32_t)sys.ncx);
            for (int32_t j = sys.head[nx_i + ny_i * sys.ncx]; j >= 0; j = sys.next[j]) {
              if ((uint32_t)j == i)
                continue;
              double dx = min_img(sys.xs[j] - xi, sys.Lx);
              double dy = min_img(sys.ys[j] - yi, sys.Ly);
              cands.push_back({dx, dy, dx * dx + dy * dy, (uint32_t)j});
            }
          }
        }
      }

      std::sort(cands.begin(), cands.end(),
                [](const _VorCand &a, const _VorCand &b) { return a.r2 < b.r2; });

      // 初始化以粒子 i 为中心的正方形 [-half_box, half_box]^2 (逆时针顶点序)
      nv      = 4;
      poly[0] = {-half_box, -half_box, -1};
      poly[1] = {half_box, -half_box, -1};
      poly[2] = {half_box, half_box, -1};
      poly[3] = {-half_box, half_box, -1};

      double rmax2 = 2. * half_box * half_box;
      bool   done  = false;

      for (size_t k = 0; k < cands.size(); k++) {
        // 中垂线距原点 r_k / 2 > R_max 时, 后续所有邻居均不可能再裁剪多边形
        if (cands[k].r2 > 4. * rmax2 + 1e-11) {
          done = true;
          break;
        }

        double ax  = cands[k].dx;
        double ay  = cands[k].dy;
        double rhs = .5 * cands[k].r2;

        // Sutherland-Hodgman 半平面裁剪: ax * x + ay * y <= rhs
        uint32_t n_next = 0;
        for (uint32_t v = 0; v < nv; v++) {
          uint32_t vn = (v + 1 == nv) ? 0 : v + 1;
          double   fa = ax * poly[v].x + ay * poly[v].y - rhs;
          double   fb = ax * poly[vn].x + ay * poly[vn].y - rhs;
          bool     ia = (fa <= 1e-12);
          bool     ib = (fb <= 1e-12);

          if (ia && ib) {
            if (n_next < MAX_V)
              next_poly[n_next++] = poly[v];
          } else if (ia && !ib) {
            if (n_next < MAX_V)
              next_poly[n_next++] = poly[v];
            double t = fa / (fa - fb);
            if (n_next < MAX_V) {
              next_poly[n_next++] = {poly[v].x + t * (poly[vn].x - poly[v].x),
                                     poly[v].y + t * (poly[vn].y - poly[v].y), (int32_t)k};
            }
          } else if (!ia && ib) {
            double t = fa / (fa - fb);
            if (n_next < MAX_V) {
              next_poly[n_next++] = {poly[v].x + t * (poly[vn].x - poly[v].x),
                                     poly[v].y + t * (poly[vn].y - poly[v].y), poly[v].edge_id};
            }
          }
        }

        nv = n_next;
        if (nv < 3)
          break;

        rmax2 = 0.;
        for (uint32_t v = 0; v < nv; v++) {
          poly[v]   = next_poly[v];
          double d2 = poly[v].x * poly[v].x + poly[v].y * poly[v].y;
          if (d2 > rmax2)
            rmax2 = d2;
        }
      }

      // 检查当前搜索半径是否已严格覆盖 2 R_max (或已覆盖全盒)
      double safe_r = std::min((double)rx * sys.cell_lx, (double)ry * sys.cell_ly);
      bool   full   = (sys.ncells == 1) || (rx >= max_rx && ry >= max_ry);
      if (done || full || 4. * rmax2 < safe_r * safe_r)
        break;

      if (rx < max_rx)
        rx++;
      if (ry < max_ry)
        ry++;
    }

    // 遍历 Voronoi 边统计有效最近邻与 ψ_6
    uint32_t z  = 0;
    double   re = 0., im = 0.;
    for (uint32_t v = 0; v < nv; v++) {
      int32_t k = poly[v].edge_id;
      if (k < 0)
        continue;
      uint32_t vn = (v + 1 == nv) ? 0 : v + 1;
      double   ex = poly[vn].x - poly[v].x;
      double   ey = poly[vn].y - poly[v].y;
      if (ex * ex + ey * ey < 1e-22)
        continue; // 忽略数值退化零长度边

      double theta = std::atan2(cands[(size_t)k].dy, cands[(size_t)k].dx);
      re += std::cos(6. * theta);
      im += std::sin(6. * theta);
      z++;
    }

    z_out[i] = z;
    if (z > 0) {
      psi6_re[i] = re / (double)z;
      psi6_im[i] = im / (double)z;
    } else {
      psi6_re[i] = 0.;
      psi6_im[i] = 0.;
    }
  }
}

#endif
