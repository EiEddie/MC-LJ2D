#ifndef _H_LJ2D
#define _H_LJ2D

#include <cmath>
#include <cstdint>

#include "rand.h"


// 截断平移 Lennard-Jones 势常数 (约化单位: σ = 1, ε = 1, k_B = 1)
// U(r) = 4 [ r^(-12) - r^(-6) + C ], r <= r_c; 0, r > r_c
// 其中 C = r_c^(-6) - r_c^(-12), 保证 U(r_c) = 0
static constexpr double LJ_RC   = 2.5;
static constexpr double LJ_RC2  = LJ_RC * LJ_RC;
static constexpr double LJ_RC6  = 1. / (LJ_RC2 * LJ_RC2 * LJ_RC2);
static constexpr double LJ_C    = LJ_RC6 - LJ_RC6 * LJ_RC6;
static constexpr double LJ_4C   = 4. * LJ_C;
static constexpr double LJ_R02  = 1.25992104989487316477; // 2^(1/3), 势阱极小值距离平方 r0^2
static constexpr double LJ_UMIN = -1. + LJ_4C;            // U(r0) = -1 + 4 C
static constexpr double PI_VAL  = 3.14159265358979323846;
static constexpr double SQRT3   = 1.73205080756887729353;

static inline double wrap_coord(double x, double L) {
  while (x >= L)
    x -= L;
  while (x < 0.)
    x += L;
  return x;
}

static inline double min_img(double dx, double L) {
  double half = .5 * L;
  if (dx > half)
    dx -= L;
  else if (dx < -half)
    dx += L;
  return dx;
}

static inline double lj_u(double r2) {
  double inv2 = 1. / r2;
  double inv6 = inv2 * inv2 * inv2;
  return 4. * (inv6 * (inv6 - 1.) + LJ_C);
}

// 二维 LJ 粒子对维里贡献: r · f = -r dU/dr = 24 (2 r^(-12) - r^(-6))
static inline double lj_w(double r2) {
  double inv2 = 1. / r2;
  double inv6 = inv2 * inv2 * inv2;
  return 24. * inv6 * (2. * inv6 - 1.);
}


// 二维截断平移 LJ 粒子体系与 Event-Chain Monte Carlo (ECMC) 模拟核心
// 矩形周期盒长宽比 Lx : Ly = 2 : sqrt(3), 适配无畸变三角晶格
struct LJ2D {
  uint32_t nx, ny, N;        // 晶格行列数与总粒子数 N = nx * ny
  double   rho, T;           // 全局数密度 ρ = N / A, 温度 T
  double   Lx, Ly, area;     // 模拟盒尺寸 Lx, Ly 与面积 A = Lx * Ly
  double   chain_len;        // 单条直线事件链总位移长度 l_chain
  uint32_t chains_per_sweep; // 每个等效 sweep 执行的事件链条数

  double *xs = nullptr; // 粒子 x 坐标 [0, Lx)
  double *ys = nullptr; // 粒子 y 坐标 [0, Ly)

  // Cell List 空间网格 (双向数组链表, 零动态分配)
  uint32_t ncx = 1, ncy = 1, ncells = 1;
  double   cell_lx = 0., cell_ly = 0.;
  int32_t *head    = nullptr; // 每格首粒子索引 (-1 表示空)
  int32_t *next    = nullptr; // 链表后继
  int32_t *prev    = nullptr; // 链表前驱
  int32_t *cell_of = nullptr; // 粒子所属网格编号

  uint64_t seed, counter = 0; // 确定性 SplitMix64 种子与计数器
  uint64_t total_events = 0;  // 累计碰撞转移事件数

private:
  void cell_insert(uint32_t i, uint32_t c);
  void cell_remove(uint32_t i);
  void cell_move(uint32_t i, uint32_t c_new);
  void rebuild_cells();

  // 粒子 i 沿 +x 移动时, 相对位置 (dx, dy) 的粒子 j 触发事件的距离
  // 由 Factorized Metropolis 准则精确解析求解排斥与吸引双爬坡分支
  static double pair_event_dist(double dx, double dy, double dE);

  // 执行单条沿 axis (0: +x, 1: +y) 方向的直线事件链, 返回链压强估计 P_ecmc
  double run_chain(uint32_t axis);

public:
  LJ2D(uint32_t nx, uint32_t ny, double rho, double T, uint64_t seed, double chain_len = 0.);
  LJ2D(const LJ2D &self);
  ~LJ2D();

  uint32_t cell_idx_xy(double x, double y) const {
    uint32_t cx = (uint32_t)(x / this->cell_lx);
    uint32_t cy = (uint32_t)(y / this->cell_ly);
    if (cx >= this->ncx)
      cx = this->ncx - 1;
    if (cy >= this->ncy)
      cy = this->ncy - 1;
    return cx + cy * this->ncx;
  }

  void set_lattice();
  void set_random();

  // 执行 1 个等效 sweep (chains_per_sweep 条随机方向事件链), 返回平均链压强 P_ecmc
  double sweep();

  // 计算当前构型单粒子势能 u = U / N 与维里压强 P_vir = ρ T + W / (2 A)
  void calc_thermo(double *u_out, double *P_out) const;

  // 校验坐标范围、Cell List 双向链表完整性与粒子数守恒
  bool verify() const;
};

#endif
