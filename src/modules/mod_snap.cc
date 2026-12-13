#include <cstdlib>
#include <cstring>

#include "mod_snap.h"


SnapWriter::~SnapWriter() { this->close(); }

bool SnapWriter::open(const char *path, const LJ2D &sys, uint32_t dtype) {
  this->close();
  this->fp = std::fopen(path, "wb");
  if (!this->fp)
    return false;

  std::memset(&this->hdr, 0, sizeof(SnapHeader));
  std::memcpy(this->hdr.magic, "LJ2DSNP", 7);
  this->hdr.version  = 1;
  this->hdr.N        = sys.N;
  this->hdr.n_frames = 0;
  this->hdr.dtype    = (dtype == 8) ? 8u : 4u;
  this->hdr.flags    = 0;
  this->hdr.Lx       = sys.Lx;
  this->hdr.Ly       = sys.Ly;
  this->hdr.T        = sys.T;
  this->hdr.rho      = sys.rho;
  this->hdr.seed     = sys.seed;

  if (this->hdr.dtype == 4)
    this->fbuf = (float *)std::malloc(sys.N * sizeof(float));

  std::fwrite(&this->hdr, sizeof(SnapHeader), 1, this->fp);
  return true;
}

void SnapWriter::write_frame(const LJ2D &sys) {
  if (!this->fp)
    return;

  if (this->hdr.dtype == 4) {
    for (uint32_t i = 0; i < sys.N; i++)
      this->fbuf[i] = (float)sys.xs[i];
    std::fwrite(this->fbuf, sizeof(float), sys.N, this->fp);
    for (uint32_t i = 0; i < sys.N; i++)
      this->fbuf[i] = (float)sys.ys[i];
    std::fwrite(this->fbuf, sizeof(float), sys.N, this->fp);
  } else {
    std::fwrite(sys.xs, sizeof(double), sys.N, this->fp);
    std::fwrite(sys.ys, sizeof(double), sys.N, this->fp);
  }
  this->hdr.n_frames++;
}

void SnapWriter::close() {
  if (this->fp) {
    // 回填实际写入帧数
    std::fseek(this->fp, 0, SEEK_SET);
    std::fwrite(&this->hdr, sizeof(SnapHeader), 1, this->fp);
    std::fclose(this->fp);
    this->fp = nullptr;
  }
  if (this->fbuf) {
    std::free(this->fbuf);
    this->fbuf = nullptr;
  }
}
