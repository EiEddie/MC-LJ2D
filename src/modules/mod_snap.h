#ifndef _H_MOD_SNAP
#define _H_MOD_SNAP

#include <cstdint>
#include <cstdio>

#include "core/lj2d.h"


// 固定 72 字节自描述二进制快照文件头 (无隐式填充, Python struct: '<8s6I4dQ')
// 随后连续存储 n_frames 帧, 每帧为 SoA 布局: x[0..N-1], y[0..N-1]
struct SnapHeader {
  char     magic[8]; // "LJ2DSNP\0"
  uint32_t version;  // 1
  uint32_t N;        // 粒子数
  uint32_t n_frames; // 实际写入帧数 (close 时 seek 回填)
  uint32_t dtype;    // 4 = float32 (默认), 8 = float64
  uint32_t flags;    // 0 = 仅坐标 (x, y)
  uint32_t reserved; // 对齐占位
  double   Lx, Ly;   // 模拟盒尺寸
  double   T, rho;   // 温度与全局数密度
  uint64_t seed;     // 随机数种子
};

static_assert(sizeof(SnapHeader) == 72, "SnapHeader must be 72 bytes");


struct SnapWriter {
  FILE      *fp   = nullptr;
  float     *fbuf = nullptr; // dtype == 4 时的转换缓冲
  SnapHeader hdr{};

public:
  SnapWriter() = default;
  ~SnapWriter();

  bool open(const char *path, const LJ2D &sys, uint32_t dtype = 4);
  void write_frame(const LJ2D &sys);
  void close();
};

#endif
