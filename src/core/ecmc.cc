#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

#include "lj2d.h"


LJ2D::LJ2D(uint32_t nx, uint32_t ny, double rho, double T, uint64_t seed, double chain_len_in)
    : nx(nx), ny(ny), N(nx * ny), rho(rho), T(T), seed(seed) {
  this->area   = (double)this->N / this->rho;
  // 矩形盒长宽比 Lx : Ly = 2 : sqrt(3), 适配 nx 行 x ny 列三角晶格
  // 当 nx == ny 时严格满足 Lx / Ly = 2 / sqrt(3)
  double ratio = (2. * (double)this->nx) / (SQRT3 * (double)this->ny);
  this->Lx     = std::sqrt(this->area * ratio);
  this->Ly     = this->area / this->Lx;

  if (chain_len_in > 0.)
    this->chain_len = chain_len_in;
  else
    this->chain_len = std::max(2., .25 * std::max(this->Lx, this->Ly));

  // 每个等效 sweep 累计推进总链长约 0.5 * N (平均每粒子位移 0.5 σ)
  double n_ch            = std::llround(.5 * (double)this->N / this->chain_len);
  this->chains_per_sweep = (n_ch < 1.) ? 1u : (uint32_t)n_ch;

  // 仅当两方向均能划分至少 3 格时启用多格 Cell List, 避免 3x3 邻格取模重复
  if (this->Lx >= 3. * LJ_RC && this->Ly >= 3. * LJ_RC) {
    this->ncx = (uint32_t)std::floor(this->Lx / LJ_RC);
    this->ncy = (uint32_t)std::floor(this->Ly / LJ_RC);
  } else {
    this->ncx = 1;
    this->ncy = 1;
  }
  this->ncells  = this->ncx * this->ncy;
  this->cell_lx = this->Lx / (double)this->ncx;
  this->cell_ly = this->Ly / (double)this->ncy;

  this->xs      = (double *)std::malloc(this->N * sizeof(double));
  this->ys      = (double *)std::malloc(this->N * sizeof(double));
  this->head    = (int32_t *)std::malloc(this->ncells * sizeof(int32_t));
  this->next    = (int32_t *)std::malloc(this->N * sizeof(int32_t));
  this->prev    = (int32_t *)std::malloc(this->N * sizeof(int32_t));
  this->cell_of = (int32_t *)std::malloc(this->N * sizeof(int32_t));
}

LJ2D::LJ2D(const LJ2D &self)
    : LJ2D(self.nx, self.ny, self.rho, self.T, self.seed, self.chain_len) {}

LJ2D::~LJ2D() {
  std::free(this->xs);
  std::free(this->ys);
  std::free(this->head);
  std::free(this->next);
  std::free(this->prev);
  std::free(this->cell_of);
}

void LJ2D::cell_insert(uint32_t i, uint32_t c) {
  int32_t h     = this->head[c];
  this->next[i] = h;
  this->prev[i] = -1;
  if (h >= 0)
    this->prev[h] = (int32_t)i;
  this->head[c]    = (int32_t)i;
  this->cell_of[i] = (int32_t)c;
}

void LJ2D::cell_remove(uint32_t i) {
  int32_t c = this->cell_of[i];
  int32_t p = this->prev[i];
  int32_t n = this->next[i];
  if (p >= 0)
    this->next[p] = n;
  else
    this->head[c] = n;
  if (n >= 0)
    this->prev[n] = p;
}

void LJ2D::cell_move(uint32_t i, uint32_t c_new) {
  if ((uint32_t)this->cell_of[i] == c_new)
    return;
  this->cell_remove(i);
  this->cell_insert(i, c_new);
}

void LJ2D::rebuild_cells() {
  for (uint32_t c = 0; c < this->ncells; c++)
    this->head[c] = -1;
  for (uint32_t i = 0; i < this->N; i++)
    this->cell_insert(i, this->cell_idx_xy(this->xs[i], this->ys[i]));
}

void LJ2D::set_lattice() {
  double   ax  = this->Lx / (double)this->nx;
  double   ay  = this->Ly / (double)this->ny;
  uint32_t idx = 0;
  for (uint32_t iy = 0; iy < this->ny; iy++) {
    double shift = (iy & 1u) ? .5 * ax : 0.;
    double y     = ((double)iy + .5) * ay;
    for (uint32_t ix = 0; ix < this->nx; ix++) {
      double x      = wrap_coord(((double)ix + .25) * ax + shift, this->Lx);
      this->xs[idx] = x;
      this->ys[idx] = wrap_coord(y, this->Ly);
      idx++;
    }
  }
  this->rebuild_cells();
}

void LJ2D::set_random() {
  // 最小硬核间距拒绝采样, 避免初始极端重叠导致数值溢出;
  //   高密度无法随机放入时自动回退至微扰晶格.
  double min_r2 = .64; // r_min = 0.8 σ
  for (uint32_t i = 0; i < this->N; i++) {
    bool placed = false;
    for (uint32_t trial = 0; trial < 2000; trial++) {
      double x  = randd(this->seed, this->counter++) * this->Lx;
      double y  = randd(this->seed, this->counter++) * this->Ly;
      bool   ok = true;
      for (uint32_t j = 0; j < i; j++) {
        double dx = min_img(x - this->xs[j], this->Lx);
        double dy = min_img(y - this->ys[j], this->Ly);
        if (dx * dx + dy * dy < min_r2) {
          ok = false;
          break;
        }
      }
      if (ok) {
        this->xs[i] = x, this->ys[i] = y;
        placed = true;
        break;
      }
    }
    if (!placed) {
      this->set_lattice();
      return;
    }
  }
  this->rebuild_cells();
}

// 截断平移 LJ 势沿 +x 直线路径的解析事件距离求解
// 目标方程: integral_0^s [dU(r(s')) / ds']^+ ds' = dE
double LJ2D::pair_event_dist(double dx, double dy, double dE) {
  constexpr double INF = std::numeric_limits<double>::infinity();
  double           dy2 = dy * dy;
  if (dy2 >= LJ_RC2)
    return INF;

  double hc    = std::sqrt(LJ_RC2 - dy2);
  double s_out = dx + hc;
  if (s_out <= 0.)
    return INF;

  double r2_now = dx * dx + dy2;

  // 第一段: 排斥爬坡段 (s < dx 且 r(s) < r0)
  if (dy2 < LJ_R02 && dx > 0.) {
    double h0   = std::sqrt(LJ_R02 - dy2);
    double s_in = dx - h0;
    double u_start;
    if (s_in >= 0.) {
      u_start = LJ_UMIN;
    } else {
      u_start = lj_u(r2_now);
    }

    // 排斥峰顶位于 s = dx (r = |dy|), |dy| == 0 时 U_peak = +inf 必碰撞
    bool   hit_rep = (dy2 == 0.);
    double dU_rep  = 0.;
    if (!hit_rep) {
      double u_peak = lj_u(dy2);
      dU_rep        = u_peak - u_start;
      hit_rep       = (dE <= dU_rep);
    }

    if (hit_rep) {
      // 4 (w^2 - w + C) = U*, 排斥支 w = r^(-6) >= 1/2
      double u_star = u_start + dE;
      double disc   = std::max(0., 1. + u_star - LJ_4C);
      double w      = .5 * (1. + std::sqrt(disc));
      double r2_evt = std::cbrt(1. / w);
      double h_evt  = std::sqrt(std::max(0., r2_evt - dy2));
      return std::max(0., dx - h_evt);
    }
    // 翻越排斥峰后扣减已消耗能量, 继续检查吸引爬坡段
    dE -= dU_rep;
  }

  // 第二段: 吸引爬坡段 (s >= dx 且 r0 <= r(s) < r_c)
  double s_att_begin = (dy2 < LJ_R02) ? (dx + std::sqrt(LJ_R02 - dy2)) : dx;
  double u_att_start;
  if (s_att_begin >= 0.) {
    u_att_start = (dy2 < LJ_R02) ? LJ_UMIN : lj_u(dy2);
  } else {
    u_att_start = lj_u(r2_now);
  }

  // 截断处 U(r_c) = 0, 若目标势能 u_star < 0 则在逃出 r_c 前触发吸引事件
  double u_star = u_att_start + dE;
  if (u_star < 0.) {
    // 吸引支 w = r^(-6) <= 1/2
    double disc   = std::max(0., 1. + u_star - LJ_4C);
    double w      = .5 * (1. - std::sqrt(disc));
    double r2_evt = std::cbrt(1. / w);
    double h_evt  = std::sqrt(std::max(0., r2_evt - dy2));
    return std::max(0., dx + h_evt);
  }

  return INF;
}

double LJ2D::run_chain(uint32_t axis) {
  constexpr double EPS = 1e-12;

  uint32_t      active = randu(this->seed, this->counter++, this->N);
  double        rem    = this->chain_len;
  double        excess = 0.; // 事件链超额位移总和 sum (x_j* - x_i)
  const int32_t dmin_x = (this->ncx == 1) ? 0 : -1;
  const int32_t dmax_x = (this->ncx == 1) ? 0 : 1;
  const int32_t dmin_y = (this->ncy == 1) ? 0 : -1;
  const int32_t dmax_y = (this->ncy == 1) ? 0 : 1;

  while (rem > 0.) {
    double   xi = this->xs[active];
    double   yi = this->ys[active];
    uint32_t ci = (uint32_t)this->cell_of[active];
    uint32_t cx = ci % this->ncx;
    uint32_t cy = ci / this->ncx;

    // 虚拟跨格事件距离 (单格退化时限步 <= L / 4 以保证最小镜像连续)
    double s_cell;
    if (axis == 0) {
      if (this->ncx > 1)
        s_cell = ((double)(cx + 1) * this->cell_lx - xi) + EPS;
      else
        s_cell = .25 * this->Lx;
    } else {
      if (this->ncy > 1)
        s_cell = ((double)(cy + 1) * this->cell_ly - yi) + EPS;
      else
        s_cell = .25 * this->Ly;
    }

    double  s_min   = std::min(rem, s_cell);
    int32_t hit_j   = -1;
    double  hit_par = 0.; // 触发粒子相对活跃粒子沿链方向的初始最小镜像位移

    for (int32_t doy = dmin_y; doy <= dmax_y; doy++) {
      uint32_t ncy_i = (uint32_t)(((int32_t)cy + doy + (int32_t)this->ncy) % (int32_t)this->ncy);
      for (int32_t dox = dmin_x; dox <= dmax_x; dox++) {
        uint32_t ncx_i = (uint32_t)(((int32_t)cx + dox + (int32_t)this->ncx) % (int32_t)this->ncx);
        int32_t  j     = this->head[ncx_i + ncy_i * this->ncx];
        while (j >= 0) {
          if ((uint32_t)j != active) {
            double dx   = min_img(this->xs[j] - xi, this->Lx);
            double dy   = min_img(this->ys[j] - yi, this->Ly);
            double par  = (axis == 0) ? dx : dy;
            double perp = (axis == 0) ? dy : dx;

            // 先用垂直距离与最大前进包络快速剪枝, 减少无意义的随机数消耗
            if (perp * perp < LJ_RC2) {
              double hc = std::sqrt(LJ_RC2 - perp * perp);
              if (par + hc > 0. && par - hc < s_min) {
                // u ∈ (0, 1], ΔE* = -T ln(u)
                double u = randd(this->seed, this->counter++);
                if (u < 1e-300)
                  u = 1e-300;
                double dE = -this->T * std::log(u);
                double s  = LJ2D::pair_event_dist(par, perp, dE);
                if (s < s_min) {
                  s_min   = s;
                  hit_j   = j;
                  hit_par = par;
                }
              }
            }
          }
          j = this->next[j];
        }
      }
    }

    // 推进活跃粒子位移 s_min
    if (axis == 0)
      this->xs[active] = wrap_coord(xi + s_min, this->Lx);
    else
      this->ys[active] = wrap_coord(yi + s_min, this->Ly);

    uint32_t c_new = this->cell_idx_xy(this->xs[active], this->ys[active]);
    this->cell_move(active, c_new);
    rem -= s_min;

    if (hit_j >= 0) {
      // 碰撞瞬间新活跃粒子 j 相对旧活跃粒子 i 的有符号位移: par_before - s_min
      excess += (hit_par - s_min);
      active = (uint32_t)hit_j;
      this->total_events++;
    } else if (rem <= 1e-14) {
      break;
    }
  }

  // Michel, Kapfer & Krauth (JCP 2014) Eq. (17):
  // P_ecmc = ρ T * (l_chain + sum (x_j* - x_i)) / l_chain
  return this->rho * this->T * (this->chain_len + excess) / this->chain_len;
}

double LJ2D::sweep() {
  double p_sum = 0.;
  for (uint32_t k = 0; k < this->chains_per_sweep; k++) {
    uint32_t axis = randu(this->seed, this->counter++, 2);
    p_sum += this->run_chain(axis);
  }
  return p_sum / (double)this->chains_per_sweep;
}

void LJ2D::calc_thermo(double *u_out, double *P_out) const {
  double U = 0., W = 0.;

  if (this->ncells == 1) {
    for (uint32_t i = 0; i < this->N; i++) {
      for (uint32_t j = i + 1; j < this->N; j++) {
        double dx = min_img(this->xs[j] - this->xs[i], this->Lx);
        double dy = min_img(this->ys[j] - this->ys[i], this->Ly);
        double r2 = dx * dx + dy * dy;
        if (r2 < LJ_RC2) {
          U += lj_u(r2);
          W += lj_w(r2);
        }
      }
    }
  } else {
    // 仅遍历每格内部 (j > i) 及 4 个前向邻格, 每对恰好统计一次
    static constexpr int32_t nb_dx[4] = {1, -1, 0, 1};
    static constexpr int32_t nb_dy[4] = {0, 1, 1, 1};
    for (uint32_t cy = 0; cy < this->ncy; cy++) {
      for (uint32_t cx = 0; cx < this->ncx; cx++) {
        uint32_t c1 = cx + cy * this->ncx;
        // 同格粒子对
        for (int32_t i = this->head[c1]; i >= 0; i = this->next[i]) {
          for (int32_t j = this->next[i]; j >= 0; j = this->next[j]) {
            double dx = min_img(this->xs[j] - this->xs[i], this->Lx);
            double dy = min_img(this->ys[j] - this->ys[i], this->Ly);
            double r2 = dx * dx + dy * dy;
            if (r2 < LJ_RC2) {
              U += lj_u(r2);
              W += lj_w(r2);
            }
          }
        }
        // 前向邻格粒子对
        for (uint32_t d = 0; d < 4; d++) {
          uint32_t nx_i =
              (uint32_t)(((int32_t)cx + nb_dx[d] + (int32_t)this->ncx) % (int32_t)this->ncx);
          uint32_t ny_i =
              (uint32_t)(((int32_t)cy + nb_dy[d] + (int32_t)this->ncy) % (int32_t)this->ncy);
          uint32_t c2 = nx_i + ny_i * this->ncx;
          for (int32_t i = this->head[c1]; i >= 0; i = this->next[i]) {
            for (int32_t j = this->head[c2]; j >= 0; j = this->next[j]) {
              double dx = min_img(this->xs[j] - this->xs[i], this->Lx);
              double dy = min_img(this->ys[j] - this->ys[i], this->Ly);
              double r2 = dx * dx + dy * dy;
              if (r2 < LJ_RC2) {
                U += lj_u(r2);
                W += lj_w(r2);
              }
            }
          }
        }
      }
    }
  }

  *u_out = U / (double)this->N;
  *P_out = this->rho * this->T + W / (2. * this->area);
}

bool LJ2D::verify() const {
  uint32_t cnt = 0;
  for (uint32_t i = 0; i < this->N; i++) {
    if (!std::isfinite(this->xs[i]) || !std::isfinite(this->ys[i]))
      return false;
    if (this->xs[i] < 0. || this->xs[i] >= this->Lx || this->ys[i] < 0. || this->ys[i] >= this->Ly)
      return false;
    if ((uint32_t)this->cell_of[i] != this->cell_idx_xy(this->xs[i], this->ys[i]))
      return false;
  }
  for (uint32_t c = 0; c < this->ncells; c++) {
    int32_t p = -1;
    for (int32_t i = this->head[c]; i >= 0; i = this->next[i]) {
      if (this->prev[i] != p || (uint32_t)this->cell_of[i] != c)
        return false;
      p = i;
      cnt++;
      if (cnt > this->N)
        return false;
    }
  }
  return cnt == this->N;
}
