#ifndef _H_RAND
#define _H_RAND

#include <chrono>
#include <cstdint>


#define map_rand_to_unif(r) ((double)((r) >> 11) * 0x1.0p-53)

static inline uint64_t _splitmix_final(uint64_t z) {
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static inline uint64_t rand64(uint64_t seed, uint64_t counter) {
  constexpr uint64_t golden = 0x9e3779b97f4a7c15ULL;
  return _splitmix_final(seed + counter * golden);
}

static inline double randd(uint64_t seed, uint64_t counter) {
  return map_rand_to_unif(rand64(seed, counter));
}

static inline uint32_t randu(uint64_t seed, uint64_t counter, uint32_t bound) {
  uint64_t hi = rand64(seed, counter) >> 32;
  return (uint32_t)((hi * bound) >> 32);
}

static inline uint64_t time_us() {
  using namespace std::chrono;
  using Clock = high_resolution_clock;
  return (uint64_t)duration_cast<microseconds>(Clock::now().time_since_epoch()).count();
}

#endif
