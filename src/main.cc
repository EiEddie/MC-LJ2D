#include <cinttypes>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>

#include "core/lj2d.h"

#ifdef ENABLE_SNAPSHOT
#include "modules/mod_snap.h"
#endif

#if defined(ENABLE_ORDER_DIST) || defined(ENABLE_CORR)
#include "modules/voronoi.h"
#endif

#ifdef ENABLE_ORDER_DIST
#include "modules/mod_order.h"
#endif

#ifdef ENABLE_CORR
#include "modules/mod_corr.h"
#endif


static void tee_printf(FILE *fp, const char *fmt, ...) {
  va_list ap1, ap2;
  va_start(ap1, fmt);
  va_copy(ap2, ap1);
  std::vprintf(fmt, ap1);
  if (fp) {
    std::vfprintf(fp, fmt, ap2);
    std::fflush(fp);
  }
  va_end(ap2);
  va_end(ap1);
}

static void clear_file(const char *path) {
  FILE *fp = std::fopen(path, "wb");
  if (fp)
    std::fclose(fp);
}

static void print_usage() {
  std::fprintf(stderr, "usage: mc_lj2d [outdir=.] [N=32,rho=0.25,T=0.45] "
                       "[init=lattice,burn=2000,interval=20,datas=100,seed=0] "
                       "[rl=5.0,snap_dtype=4,corr_ref=0,corr_dr=0.05]\n");
}

int main(int argc, char *argv[]) {
  using namespace std;

  char     outdir[384] = ".";
  uint32_t N_side      = 32; // N := nx == ny, 总粒子数为 N * N
  double   rho         = .25;
  double   T           = .45;

  char     init[16] = "lattice";
  uint32_t burn     = 2000;
  uint32_t interval = 20;
  uint32_t datas    = 100;
  uint64_t seed_in  = 0;

  double   rl         = 5.;
  uint32_t snap_dtype = 4;
  uint32_t corr_ref   = 0;
  double   corr_dr    = .05;

  if (argc >= 2) {
    // if (strncmp(argv[1], "outdir=", 7) == 0)
    //   snprintf(outdir, sizeof(outdir), "%s", argv[1] + 7);
    // else
    //   snprintf(outdir, sizeof(outdir), "%s", argv[1]);
    if (sscanf(argv[1], "outdir=%s", outdir) != 1) {
      fprintf(stderr, "invalid argv[1]: %s\n", argv[1]);
      print_usage();
      return 1;
    }
  }
  if (argc >= 3) {
    if (sscanf(argv[2], "N=%u,rho=%lf,T=%lf", &N_side, &rho, &T) != 3) {
      fprintf(stderr, "invalid argv[2]: %s\n", argv[2]);
      print_usage();
      return 1;
    }
  }
  if (argc >= 4) {
    if (sscanf(argv[3], "init=%15[^,],burn=%u,interval=%u,datas=%u,seed=%" SCNu64, init, &burn,
               &interval, &datas, &seed_in) != 5) {
      fprintf(stderr, "invalid argv[3]: %s\n", argv[3]);
      print_usage();
      return 1;
    }
  }
  if (argc >= 5) {
    if (sscanf(argv[4], "rl=%lf,snap_dtype=%u,corr_ref=%u,corr_dr=%lf", &rl, &snap_dtype, &corr_ref,
               &corr_dr) != 4) {
      fprintf(stderr, "invalid argv[4]: %s\n", argv[4]);
      print_usage();
      return 1;
    }
  }

  const uint64_t seed = (seed_in != 0) ? seed_in : time_us();

  LJ2D sys(N_side, N_side, rho, T, seed);
  if (strcmp(init, "random") == 0)
    sys.set_random();
  else
    sys.set_lattice();

  char tag[128];
  snprintf(tag, sizeof(tag), "N%u,T%.6g,rho%.6g", N_side, T, rho);

  // 确保输出目录存在, 启动时先清空本次运行对应的全部目标文件, 防止中断导致新旧数据混杂
  filesystem::create_directories(outdir);
  char thermo_path[512];
  snprintf(thermo_path, sizeof(thermo_path), "%s/thermo-%s.csv", outdir, tag);
  clear_file(thermo_path);
  FILE *thermo_fp = fopen(thermo_path, "w");
  if (!thermo_fp) {
    fprintf(stderr, "[error] failed to open %s\n", thermo_path);
    return 1;
  }
  (void)rl;
  (void)snap_dtype;
  (void)corr_ref;
  (void)corr_dr;

#ifdef ENABLE_SNAPSHOT
  SnapWriter snap;
  char       snap_path[512];
  snprintf(snap_path, sizeof(snap_path), "%s/snap-%s.bin", outdir, tag);
  clear_file(snap_path);
  if (!snap.open(snap_path, sys, snap_dtype)) {
    fprintf(stderr, "[error] failed to open %s\n", snap_path);
    return 1;
  }
#endif

#if defined(ENABLE_ORDER_DIST) || defined(ENABLE_CORR)
  double   *psi6_re = (double *)malloc(sys.N * sizeof(double));
  double   *psi6_im = (double *)malloc(sys.N * sizeof(double));
  uint32_t *z_vor   = (uint32_t *)malloc(sys.N * sizeof(uint32_t));
#endif

#ifdef ENABLE_ORDER_DIST
  char order_path[512];
  snprintf(order_path, sizeof(order_path), "%s/order_rho-%s.csv", outdir, tag);
  clear_file(order_path);
  snprintf(order_path, sizeof(order_path), "%s/order_q6-%s.csv", outdir, tag);
  clear_file(order_path);
  OrderDist order_mod(rl);
#endif

#ifdef ENABLE_CORR
  char corr_path[512];
  snprintf(corr_path, sizeof(corr_path), "%s/corr-%s.csv", outdir, tag);
  clear_file(corr_path);
  CorrCalc corr_mod(sys, corr_dr, corr_ref);
#endif

  // 1. 平衡阶段 (burn sweeps)
  for (uint32_t s = 0; s < burn; s++)
    sys.sweep();

  const int32_t mod_snap =
#ifdef ENABLE_SNAPSHOT
      1;
#else
      0;
#endif
  const int32_t mod_order =
#ifdef ENABLE_ORDER_DIST
      1;
#else
      0;
#endif
  const int32_t mod_corr =
#ifdef ENABLE_CORR
      1;
#else
      0;
#endif

  tee_printf(thermo_fp,
             "# {"
             "\"nx\":%u,\"ny\":%u,\"N\":%u,\"rho\":%.6f,\"T\":%.6f,"
             "\"Lx\":%.8f,\"Ly\":%.8f,\"chain_len\":%.6f,\"chains_per_sweep\":%u,"
             "\"init\":\"%s\",\"burn\":%u,\"interval\":%u,\"datas\":%u,"
             "\"seed\":\"0x%" PRIx64 "\","
             "\"modules\":{\"snap\":%d,\"order\":%d,\"corr\":%d}"
             "}\n",
             sys.nx, sys.ny, sys.N, sys.rho, sys.T, sys.Lx, sys.Ly, sys.chain_len,
             sys.chains_per_sweep, init, burn, interval, datas, sys.seed, mod_snap, mod_order,
             mod_corr);

#ifdef ENABLE_ORDER_DIST
  tee_printf(thermo_fp, "sample,u,P_vir,P_ecmc,psi6_abs,def_frac\n");
#else
  tee_printf(thermo_fp, "sample,u,P_vir,P_ecmc\n");
#endif

  // 2. 采样阶段
  for (uint32_t d = 0; d < datas; d++) {
    double p_ecmc_sum = 0.;
    for (uint32_t s = 0; s < interval; s++)
      p_ecmc_sum += sys.sweep();
    double p_ecmc = (interval > 0) ? (p_ecmc_sum / (double)interval) : 0.;

    double u = 0., p_vir = 0.;
    sys.calc_thermo(&u, &p_vir);

#ifdef ENABLE_SNAPSHOT
    snap.write_frame(sys);
#endif

#if defined(ENABLE_ORDER_DIST) || defined(ENABLE_CORR)
    calc_voronoi_psi6(sys, psi6_re, psi6_im, z_vor);
#endif

#ifdef ENABLE_CORR
    corr_mod.sample(sys, psi6_re, psi6_im);
#endif

#ifdef ENABLE_ORDER_DIST
    double psi6_abs = 0., def_frac = 0.;
    order_mod.sample(sys, psi6_re, psi6_im, z_vor, &psi6_abs, &def_frac);
    tee_printf(thermo_fp, "%u,%.8f,%.8f,%.8f,%.8f,%.8f\n", d, u, p_vir, p_ecmc, psi6_abs, def_frac);
#else
    tee_printf(thermo_fp, "%u,%.8f,%.8f,%.8f\n", d, u, p_vir, p_ecmc);
#endif
  }
  fflush(stdout);
  fclose(thermo_fp);

#ifdef ENABLE_SNAPSHOT
  snap.close();
#endif

#ifdef ENABLE_ORDER_DIST
  if (!order_mod.save(outdir, tag, sys)) {
    fprintf(stderr, "[error] failed to save order distribution CSVs\n");
    return 1;
  }
#endif

#ifdef ENABLE_CORR
  if (!corr_mod.save(outdir, tag, sys)) {
    fprintf(stderr, "[error] failed to save correlation CSV\n");
    return 1;
  }
#endif

#if defined(ENABLE_ORDER_DIST) || defined(ENABLE_CORR)
  free(psi6_re);
  free(psi6_im);
  free(z_vor);
#endif

  if (!sys.verify()) {
    fprintf(stderr, "[error] state verification failed!\n");
    return 2;
  }

  return 0;
}
