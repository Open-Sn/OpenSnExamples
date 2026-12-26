// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

// Response to flat angular moment sources in an axially invariant white
// cylinder. The unit incoming solution occupies the last column. The returned
// current closes the diffuse boundary exactly for each group before source
// iteration.
#include <algorithm>
#include <cmath>
#include <vector>
extern "C" void response(int ng, int nr, int nm, int nt, const int *offset,
                         const double *current, const int *ring,
                         const double *length, const double *basis,
                         const double *volume, const double *total,
                         double *output) {
  const int n = nr * nm, ld = n + 1;
#pragma omp parallel for schedule(static)
  for (int g = 0; g < ng; ++g) {
    std::vector<double> F(n * ld), edge(ld), psi(ld), integral(ld);
    double incident = 0.;
    for (int a = 0; a < nt; ++a) {
      std::fill(psi.begin(), psi.end(), 0.);
      psi[n] = 1.;
      const double w = current[a];
      incident += w;
      for (int i = offset[a]; i < offset[a + 1]; ++i) {
        const int r = ring[i], j0 = r * nm;
        const double *Y = basis + i * nm;
        const double d = length[i], tau = total[g * nr + r] * d;
        const double loss = -std::expm1(-tau), avg = loss / tau;
        const double c =
            tau < 1e-4 ? (0.5 + tau * (-1. / 6 + tau * (1. / 24 - tau / 120)))
                       : (1 - avg) / tau;
#pragma omp simd
        for (int j = 0; j < ld; ++j) {
          integral[j] = psi[j] * avg;
          psi[j] *= (1 - loss);
        }
        for (int k = 0; k < nm; ++k) {
          integral[j0 + k] += Y[k] * d * c;
          psi[j0 + k] += Y[k] * d * avg;
        }
        for (int k = 0; k < nm; ++k) {
          double *row = F.data() + (j0 + k) * ld;
          const double coef = w * d * Y[k];
#pragma omp simd
          for (int j = 0; j < ld; ++j)
            row[j] += coef * integral[j];
        }
      }
      for (int j = 0; j < ld; ++j)
        edge[j] += w * psi[j];
    }
    for (int j = 0; j < n; ++j)
      edge[j] /= (incident - edge[n]);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        output[(g * n + i) * n + j] =
            (F[i * ld + j] + F[i * ld + n] * edge[j]) / volume[i / nm];
  }
}
