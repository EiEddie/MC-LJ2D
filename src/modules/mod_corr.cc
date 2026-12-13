#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "mod_corr.h"


CorrCalc::CorrCalc(const LJ2D &sys, double dr_in, uint32_t corr_ref)
    : dr(dr_in), corr_ref(corr_ref) {
  this->r_max  = .5 * std::min(sys.Lx, sys.Ly);
  this->n_bins = (uint32_t)std::floor(this->r_max / this->dr);
  if (this->n_bins < 1)
    this->n_bins = 1;
  this->r_max = (double)this->n_bins * this->dr;

  this->pairs  = (uint64_t *)std::calloc(this->n_bins, sizeof(uint64_t));
  this->g6_sum = (double *)std::calloc(this->n_bins, sizeof(double));
  this->c_sum  = (double *)std::calloc(this->n_bins, sizeof(double));
}

CorrCalc::~CorrCalc() {
  std::free(this->pairs);
  std::free(this->g6_sum);
  std::free(this->c_sum);
}

void CorrCalc::find_bragg_G(const LJ2D &sys, double *Gx, double *Gy, double *Sk_max) const {
  // 三角晶格最近邻间距 a0 = sqrt(2 / (sqrt(3) ρ)), 第一倒格矢模长 k0 = 4π / (sqrt(3) a0)
  double a0    = std::sqrt(2. / (SQRT3 * sys.rho));
  double k0    = 4. * PI_VAL / (SQRT3 * a0);
  double kmin  = .75 * k0;
  double kmax  = 1.25 * k0;
  double kmin2 = kmin * kmin;
  double kmax2 = kmax * kmax;

  double  dkx   = 2. * PI_VAL / sys.Lx;
  double  dky   = 2. * PI_VAL / sys.Ly;
  int32_t m_max = (int32_t)std::ceil(kmax / dkx);
  int32_t n_max = (int32_t)std::ceil(kmax / dky);

  double best_sk = -1.;
  double best_kx = k0, best_ky = 0.;

  // 仅搜半平面 (n > 0 或 n == 0, m > 0), 因 S(-k) == S(k)
  for (int32_t n = 0; n <= n_max; n++) {
    double  ky    = (double)n * dky;
    int32_t m_beg = (n == 0) ? 1 : -m_max;
    for (int32_t m = m_beg; m <= m_max; m++) {
      double kx = (double)m * dkx;
      double k2 = kx * kx + ky * ky;
      if (k2 < kmin2 || k2 > kmax2)
        continue;

      double sum_c = 0., sum_s = 0.;
      for (uint32_t i = 0; i < sys.N; i++) {
        double phase = kx * sys.xs[i] + ky * sys.ys[i];
        sum_c += std::cos(phase);
        sum_s += std::sin(phase);
      }
      double sk = (sum_c * sum_c + sum_s * sum_s) / (double)sys.N;
      if (sk > best_sk) {
        best_sk = sk;
        best_kx = kx;
        best_ky = ky;
      }
    }
  }

  *Gx     = best_kx;
  *Gy     = best_ky;
  *Sk_max = best_sk;
}

void CorrCalc::sample(const LJ2D &sys, const double *psi6_re, const double *psi6_im) {
  double Gx = 0., Gy = 0., Sk = 0.;
  this->find_bragg_G(sys, &Gx, &Gy, &Sk);
  this->last_Gx = Gx;
  this->last_Gy = Gy;
  this->last_Sk = Sk;

  const double r_max2 = this->r_max * this->r_max;
  const double inv_dr = 1. / this->dr;

  if (this->corr_ref == 0 || this->corr_ref >= sys.N) {
    // 全粒子对精确统计 (i < j, 对称加倍计入)
    for (uint32_t i = 0; i < sys.N; i++) {
      double xi = sys.xs[i], yi = sys.ys[i];
      double ri6 = psi6_re[i], ii6 = psi6_im[i];
      for (uint32_t j = i + 1; j < sys.N; j++) {
        double dx = min_img(sys.xs[j] - xi, sys.Lx);
        double dy = min_img(sys.ys[j] - yi, sys.Ly);
        double r2 = dx * dx + dy * dy;
        if (r2 >= r_max2)
          continue;

        uint32_t b = (uint32_t)(std::sqrt(r2) * inv_dr);
        if (b >= this->n_bins)
          continue;

        this->pairs[b] += 2;
        this->g6_sum[b] += 2. * (ri6 * psi6_re[j] + ii6 * psi6_im[j]);
        this->c_sum[b] += 2. * std::cos(Gx * dx + Gy * dy);
      }
    }
    this->ref_sum += sys.N;
  } else {
    // 确定性等步长抽取 corr_ref 个参考粒子, 避免大体系 O(N^2) 过慢
    uint32_t stride = sys.N / this->corr_ref;
    if (stride < 1)
      stride = 1;
    uint32_t offset = this->n_frames % stride;
    uint32_t used   = 0;

    for (uint32_t i = offset; i < sys.N && used < this->corr_ref; i += stride, used++) {
      double xi = sys.xs[i], yi = sys.ys[i];
      double ri6 = psi6_re[i], ii6 = psi6_im[i];
      for (uint32_t j = 0; j < sys.N; j++) {
        if (j == i)
          continue;
        double dx = min_img(sys.xs[j] - xi, sys.Lx);
        double dy = min_img(sys.ys[j] - yi, sys.Ly);
        double r2 = dx * dx + dy * dy;
        if (r2 >= r_max2)
          continue;

        uint32_t b = (uint32_t)(std::sqrt(r2) * inv_dr);
        if (b >= this->n_bins)
          continue;

        this->pairs[b] += 1;
        this->g6_sum[b] += ri6 * psi6_re[j] + ii6 * psi6_im[j];
        this->c_sum[b] += std::cos(Gx * dx + Gy * dy);
      }
    }
    this->ref_sum += used;
  }

  this->n_frames++;
}

bool CorrCalc::save(const char *outdir, const char *tag, const LJ2D &sys) const {
  char path[512];
  std::snprintf(path, sizeof(path), "%s/corr-%s.csv", outdir, tag);
  FILE *fp = std::fopen(path, "w");
  if (!fp)
    return false;

  std::fprintf(fp,
               "# {"
               "\"N\":%u,\"rho\":%.6f,\"T\":%.6f,\"seed\":\"0x%" PRIx64 "\","
               "\"n_frames\":%u,\"r_max\":%.6f,\"dr\":%.6f,\"corr_ref\":%u,"
               "\"last_G\":[%.6f,%.6f],\"last_Sk\":%.4f"
               "}\n",
               sys.N, sys.rho, sys.T, sys.seed, this->n_frames, this->r_max, this->dr,
               this->corr_ref, this->last_Gx, this->last_Gy, this->last_Sk);
  std::fprintf(fp, "r,pairs,g_r,g6_r,c_r\n");

  for (uint32_t b = 0; b < this->n_bins; b++) {
    double r1    = (double)b * this->dr;
    double r2    = (double)(b + 1) * this->dr;
    double r_mid = .5 * (r1 + r2);
    double shell = PI_VAL * (r2 * r2 - r1 * r1);
    double ideal = (double)this->ref_sum * sys.rho * shell;
    double g_r   = (ideal > 0.) ? (double)this->pairs[b] / ideal : 0.;
    double g6_r  = (this->pairs[b] > 0) ? this->g6_sum[b] / (double)this->pairs[b] : 0.;
    double c_r   = (this->pairs[b] > 0) ? this->c_sum[b] / (double)this->pairs[b] : 0.;
    std::fprintf(fp, "%.6f,%" PRIu64 ",%.8f,%.8f,%.8f\n", r_mid, this->pairs[b], g_r, g6_r, c_r);
  }

  std::fclose(fp);
  return true;
}
