#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
bool check(const std::vector<std::uint32_t>& v);
int main(int argc, char** argv)
{
  for (int n : {814, 1614, 6456})
  {
    std::vector<std::uint32_t> v(n);
    std::iota(v.begin(), v.end(), 7u);
    const long reps = 2000000;
    long ok = 0;
    for (int trial = 0; trial < 3; ++trial)
    {
      const auto t0 = std::chrono::steady_clock::now();
      for (long r = 0; r < reps; ++r)
      {
        v[r % n] += 0; // keep the compiler from hoisting the call
        ok += check(v);
      }
      const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::printf("n=%d  %.3f us per call  %.3f ns per entry\n", n, 1e6 * dt / reps, 1e9 * dt / reps / n);
    }
    if (ok == 0) std::abort();
  }
}
