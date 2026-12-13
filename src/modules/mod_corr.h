#ifndef _H_MOD_CORR
#define _H_MOD_CORR

#include <cstdint>

#include "core/lj2d.h"


// 空间关联函数统计模块:
//   1. 径向分布函数 g(r)
//   2. 键取向关联函数 g_6(r) = <ψ_6(r_i) ψ_6*(r_j)>
//   3. 平动关联函数 c(r) = <cos(G · (r_k - r_l))>, 其中 G 由静态结构因子 S(k) 第一 Bragg 峰定位
struct CorrCalc {
  double   r_max, dr;
  uint32_t n_bins;
  uint32_t corr_ref; // 0 = 全粒子对统计; > 0 = 每帧确定性抽取参考粒子数
  uint32_t n_frames = 0;
  uint64_t ref_sum  = 0; // 累计参考粒子对归一化权重

  uint64_t *pairs  = nullptr;
  double   *g6_sum = nullptr;
  double   *c_sum  = nullptr;

  double last_Gx = 0., last_Gy = 0., last_Sk = 0.; // 最近一帧第一 Bragg 峰记录

private:
  // 在理论第一倒格矢模长 k0 邻域圆环搜索离散周期波矢 k, 定位 S(k) 最大峰 G
  void find_bragg_G(const LJ2D &sys, double *Gx, double *Gy, double *Sk_max) const;

public:
  CorrCalc(const LJ2D &sys, double dr = .05, uint32_t corr_ref = 0);
  ~CorrCalc();

  void sample(const LJ2D &sys, const double *psi6_re, const double *psi6_im);
  bool save(const char *outdir, const char *tag, const LJ2D &sys) const;
};

#endif
