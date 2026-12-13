#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "mod_order.h"


OrderDist::OrderDist(double rl, double rho_max, double target_drho, uint32_t n_q6_bins)
    : rl(rl), rho_max(rho_max), n_q6_bins(n_q6_bins) {
  // 按离散步长 δρ = 1 / (π r_l^2) 的整数倍对齐箱宽 Δρ = m * δρ, 消除整数计数空箱拍频
  double area_l    = PI_VAL * this->rl * this->rl;
  long   m         = std::lround(target_drho * area_l);
  this->rho_step   = (m < 1) ? 1u : (uint32_t)m;
  this->drho       = (double)this->rho_step / area_l;
  this->n_rho_bins = (uint32_t)std::ceil(this->rho_max / this->drho);
  if (this->n_rho_bins < 1)
    this->n_rho_bins = 1;
  this->rho_max = (double)this->n_rho_bins * this->drho;

  this->rho_hist = (uint64_t *)std::calloc(this->n_rho_bins, sizeof(uint64_t));
  this->q6_hist  = (uint64_t *)std::calloc(this->n_q6_bins, sizeof(uint64_t));
}

OrderDist::~OrderDist() {
  std::free(this->rho_hist);
  std::free(this->q6_hist);
}

void OrderDist::sample(const LJ2D &sys, const double *psi6_re, const double *psi6_im,
                       const uint32_t *z_vor, double *psi6_abs_out, double *def_frac_out) {
  const double   rl2     = this->rl * this->rl;
  const double   dq6     = 1. / (double)this->n_q6_bins;
  const uint32_t max_rx  = sys.ncx / 2;
  const uint32_t max_ry  = sys.ncy / 2;
  const uint32_t rx      = (sys.ncx == 1) ? 0u : (uint32_t)std::ceil(this->rl / sys.cell_lx);
  const uint32_t ry      = (sys.ncy == 1) ? 0u : (uint32_t)std::ceil(this->rl / sys.cell_ly);
  const bool     use_all = (sys.ncells == 1) || (rx >= max_rx) || (ry >= max_ry);

  double   g_re = 0., g_im = 0.;
  uint32_t n_def = 0;

  for (uint32_t i = 0; i < sys.N; i++) {
    // 1. 统计半径 r_l 内的粒子数 (含自身) 得局域密度 ρ_loc(r_i)
    uint32_t cnt = 1;
    double   xi  = sys.xs[i];
    double   yi  = sys.ys[i];

    if (use_all) {
      for (uint32_t j = 0; j < sys.N; j++) {
        if (j == i)
          continue;
        double dx = min_img(sys.xs[j] - xi, sys.Lx);
        double dy = min_img(sys.ys[j] - yi, sys.Ly);
        if (dx * dx + dy * dy <= rl2)
          cnt++;
      }
    } else {
      uint32_t ci = (uint32_t)sys.cell_of[i];
      uint32_t cx = ci % sys.ncx;
      uint32_t cy = ci / sys.ncx;
      for (int32_t doy = -(int32_t)ry; doy <= (int32_t)ry; doy++) {
        uint32_t ny_i = (uint32_t)(((int32_t)cy + doy + (int32_t)sys.ncy) % (int32_t)sys.ncy);
        for (int32_t dox = -(int32_t)rx; dox <= (int32_t)rx; dox++) {
          uint32_t nx_i = (uint32_t)(((int32_t)cx + dox + (int32_t)sys.ncx) % (int32_t)sys.ncx);
          for (int32_t j = sys.head[nx_i + ny_i * sys.ncx]; j >= 0; j = sys.next[j]) {
            if ((uint32_t)j == i)
              continue;
            double dx = min_img(sys.xs[j] - xi, sys.Lx);
            double dy = min_img(sys.ys[j] - yi, sys.Ly);
            if (dx * dx + dy * dy <= rl2)
              cnt++;
          }
        }
      }
    }

    // cnt >= 1 (含自身), 按整数步长 rho_step 精确分箱
    uint32_t br = (cnt - 1) / this->rho_step;
    if (br < this->n_rho_bins)
      this->rho_hist[br]++;

    // 2. 统计 q_6 = |ψ_6(r_i)|, 全局 Ψ_6 与 Voronoi 拓扑缺陷 (z_i != 6)
    double re = psi6_re[i];
    double im = psi6_im[i];
    g_re += re;
    g_im += im;
    if (z_vor[i] != 6)
      n_def++;

    double  q6 = std::sqrt(re * re + im * im);
    int32_t bq = (int32_t)(q6 / dq6);
    if (bq >= (int32_t)this->n_q6_bins)
      bq = (int32_t)this->n_q6_bins - 1;
    if (bq >= 0)
      this->q6_hist[bq]++;
  }

  this->n_frames++;
  this->def_total += n_def;
  this->par_total += sys.N;

  if (psi6_abs_out)
    *psi6_abs_out = std::sqrt(g_re * g_re + g_im * g_im) / (double)sys.N;
  if (def_frac_out)
    *def_frac_out = (double)n_def / (double)sys.N;
}

bool OrderDist::save(const char *outdir, const char *tag, const LJ2D &sys) const {
  char path[512];

  // 1. 写入 order_rho-<tag>.csv
  std::snprintf(path, sizeof(path), "%s/order_rho-%s.csv", outdir, tag);
  FILE *fp = std::fopen(path, "w");
  if (!fp)
    return false;

  double area_l   = PI_VAL * this->rl * this->rl;
  double norm_rho = (this->par_total > 0) ? 1. / ((double)this->par_total * this->drho) : 0.;
  double def_mean = (this->par_total > 0) ? (double)this->def_total / (double)this->par_total : 0.;

  std::fprintf(fp,
               "# {"
               "\"N\":%u,\"rho\":%.6f,\"T\":%.6f,\"seed\":\"0x%" PRIx64 "\","
               "\"rl\":%.4f,\"n_frames\":%u,\"bins\":%u,\"rho_step\":%u,\"drho\":%.8f,"
               "\"rho_max\":%.4f,\"def_frac\":%.8f"
               "}\n",
               sys.N, sys.rho, sys.T, sys.seed, this->rl, this->n_frames, this->n_rho_bins,
               this->rho_step, this->drho, this->rho_max, def_mean);
  std::fprintf(fp, "rho_loc,count,pdf\n");
  for (uint32_t b = 0; b < this->n_rho_bins; b++) {
    // 第 b 箱覆盖整数粒子数 [b*m + 1, (b+1)*m], 中心为 (b*m + (m+1)/2) / (π r_l^2)
    double cnt_mid = (double)(b * this->rho_step) + .5 * (double)(this->rho_step + 1);
    double center  = cnt_mid / area_l;
    std::fprintf(fp, "%.6f,%" PRIu64 ",%.8f\n", center, this->rho_hist[b],
                 (double)this->rho_hist[b] * norm_rho);
  }
  std::fclose(fp);

  // 2. 写入 order_q6-<tag>.csv
  std::snprintf(path, sizeof(path), "%s/order_q6-%s.csv", outdir, tag);
  fp = std::fopen(path, "w");
  if (!fp)
    return false;

  double dq6     = 1. / (double)this->n_q6_bins;
  double norm_q6 = (this->par_total > 0) ? 1. / ((double)this->par_total * dq6) : 0.;

  std::fprintf(fp,
               "# {"
               "\"N\":%u,\"rho\":%.6f,\"T\":%.6f,\"seed\":\"0x%" PRIx64 "\","
               "\"n_frames\":%u,\"bins\":%u,\"def_frac\":%.8f"
               "}\n",
               sys.N, sys.rho, sys.T, sys.seed, this->n_frames, this->n_q6_bins, def_mean);
  std::fprintf(fp, "q6,count,pdf\n");
  for (uint32_t b = 0; b < this->n_q6_bins; b++) {
    double center = ((double)b + .5) * dq6;
    std::fprintf(fp, "%.6f,%" PRIu64 ",%.8f\n", center, this->q6_hist[b],
                 (double)this->q6_hist[b] * norm_q6);
  }
  std::fclose(fp);
  return true;
}
