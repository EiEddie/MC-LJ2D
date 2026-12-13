#ifndef _H_MOD_ORDER
#define _H_MOD_ORDER

#include <cstdint>

#include "core/lj2d.h"


// 序参量分布统计模块:
//   1. 粗粒化局域密度分布 p(ρ_loc), ρ_loc(r_i) = sum_j H(r_l - |r_i - r_j|) / (π r_l^2)
//   2. 局域六次键取向序参量分布 p(q_6), q_6(r_i) = |ψ_6(r_i)|
//   3. Voronoi 拓扑缺陷比例 (z_i != 6) 与全局键取向序 |Ψ_6|
struct OrderDist {
  double   rl, rho_max, drho;
  uint32_t rho_step; // 每箱合并的整数粒子数 m, 保证箱宽 Δρ = m / (π r_l^2) 无空箱拍频
  uint32_t n_rho_bins, n_q6_bins;
  uint32_t n_frames  = 0;
  uint64_t def_total = 0;
  uint64_t par_total = 0;

  uint64_t *rho_hist = nullptr;
  uint64_t *q6_hist  = nullptr;

public:
  OrderDist(double rl = 5., double rho_max = 1.5, double target_drho = .01,
            uint32_t n_q6_bins = 100);
  ~OrderDist();

  // 采样一帧; psi6_re, psi6_im, z_vor 由外部 (或本模块) 通过 Voronoi 预计算传入
  // 返回本帧全局 |Ψ_6| 与缺陷比例 def_frac
  void sample(const LJ2D &sys, const double *psi6_re, const double *psi6_im, const uint32_t *z_vor,
              double *psi6_abs_out, double *def_frac_out);

  // 输出 order_rho-<tag>.csv 与 order_q6-<tag>.csv
  bool save(const char *outdir, const char *tag, const LJ2D &sys) const;
};

#endif
