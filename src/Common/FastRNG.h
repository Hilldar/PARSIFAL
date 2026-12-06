#ifndef PARSIFAL_FASTRNG_H
#define PARSIFAL_FASTRNG_H

#include <cmath>
#include <cstdint>
#include <limits>

namespace PARSIFAL2 {

// Fast, high-quality 64-bit PRNG (xoshiro256++ by Blackman & Vigna)
// with SplitMix64 seeding and Marsaglia-polar Gaussian sampling.
// Satisfies C++ UniformRandomBitGenerator so it can be passed directly
// to std::gamma_distribution and other <random> distributions.
class FastRNG {
public:
  using result_type = uint64_t;

  static constexpr uint64_t min() { return 0; }
  static constexpr uint64_t max() { return std::numeric_limits<uint64_t>::max(); }

  explicit FastRNG(uint64_t seed = 0x9e3779b97f4a7c15ULL) {
    Seed(seed);
  }

  void Seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; ++i) {
      z += 0x9e3779b97f4a7c15ULL;
      uint64_t x = z;
      x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
      x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
      s_[i] = x ^ (x >> 31);
    }
    has_spare_ = false;
    spare_ = 0.0;
  }

  inline uint64_t operator()() {
    const uint64_t result = rotl(s_[0] + s_[3], 23) + s_[0];
    const uint64_t t = s_[1] << 17;
    s_[2] ^= s_[0];
    s_[3] ^= s_[1];
    s_[1] ^= s_[2];
    s_[0] ^= s_[3];
    s_[2] ^= t;
    s_[3] = rotl(s_[3], 45);
    return result;
  }

  // Uniform double in [0, 1)
  inline double Uniform() {
    return static_cast<double>((*this)() >> 11) * (1.0 / 9007199254740992.0);
  }

  // Uniform double in [a, b)
  inline double Uniform(double a, double b) {
    return a + (b - a) * Uniform();
  }

  // Standard normal N(mean, sigma^2) via Marsaglia polar method with spare cache
  inline double Gaus(double mean = 0.0, double sigma = 1.0) {
    if (has_spare_) {
      has_spare_ = false;
      return mean + sigma * spare_;
    }
    double u, v, s;
    do {
      u = 2.0 * Uniform() - 1.0;
      v = 2.0 * Uniform() - 1.0;
      s = u * u + v * v;
    } while (s >= 1.0 || s == 0.0);
    const double mul = std::sqrt(-2.0 * std::log(s) / s);
    spare_ = v * mul;
    has_spare_ = true;
    return mean + sigma * (u * mul);
  }

private:
  static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
  }

  uint64_t s_[4];
  bool has_spare_ = false;
  double spare_ = 0.0;
};

}  // namespace PARSIFAL2

#endif  // PARSIFAL_FASTRNG_H
