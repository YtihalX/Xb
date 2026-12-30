/* Matrix sampling for baseline_2pp_projection.py. Uses xb2c's continued OME
 * kernel, not its loop weights, determinant, or root solver. */
#include "impl.h"

static inline double complex cx(xb_cplx z) {
  return __builtin_complex(z.re, z.im);
}

void projection_forms(const xb_model *m, size_t nq, const xb_cplx q[static nq],
                      size_t nb, xb_cplx f[static nq * nb]) {
  double complex row[XB_MAX_BARE];
  for (size_t i = 0; i < nq; ++i) {
    xb_form_factors(m, cx(q[i]), nb, row);
    for (size_t k = 0; k < nb; ++k)
      f[i * nb + k] = (xb_cplx){creal(row[k]), cimag(row[k])};
  }
}

/* H_OME(E)-E in the quadrature basis, column-major for LAPACK. s contains
 * sqrt(w q^2/(2 pi^2)); use the transpose, including on a bent contour. */
xb_status projection_matrix(const xb_model *m, xb_ws *ws, xb_cplx e, size_t nq,
                            const xb_cplx q[static nq], const xb_cplx s[static nq],
                            int32_t real_path, void *matrix) {
  const size_t nc = (size_t)m->n_ch, n = nq * nc;
  xb_cplx block[36];
  for (size_t j = 0; j < nq; ++j) {
    for (size_t i = 0; i <= j; ++i) {
      const xb_status status = xb_ome_block(m, ws, cx(q[i]), cx(q[j]), cx(e),
                                           XB_ALL_SPECIES, XB_ALL_SPECIES, nc * nc, block, nullptr);
      if (status != XB_OK)
        return status;
      const double complex weight = cx(s[i]) * cx(s[j]);
      for (size_t c = 0; c < nc; ++c) {
        for (size_t r = 0; r < nc; ++r) {
          const size_t row = i * nc + r, col = j * nc + c;
          double complex value = weight * cx(block[r * nc + c]);
          if (row == col) {
            const int t = m->species[r];
            value += cx(q[i]) * cx(q[i]) / (2 * m->mu[t]) + m->delta[t] - cx(e);
          }
          if (real_path) {
            double *a = matrix;
            a[row + col * n] = creal(value);
            if (i != j)
              a[col + row * n] = creal(value);
          } else {
            xb_cplx *a = matrix;
            a[row + col * n] = (xb_cplx){creal(value), cimag(value)};
            if (i != j)
              a[col + row * n] = a[row + col * n];
          }
        }
      }
    }
  }
  return XB_OK;
}
