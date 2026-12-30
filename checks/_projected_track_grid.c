/* Reuse the plan's own path, on-shell weights and OME matrix. This bridge
 * is compiled only for the projected 2++ trajectory check. */
#include "lse.c"
#include "_projection_2pp_grid.c"

/* Reflect one fresh certified lower-half-plane S40 plan into the upper half
 * plane in place. The upper principal root of k^2 lies in Q1. node_log adds
 * +i pi when flip is set and -i pi when it is clear, but continuing the same
 * sheet requires -i pi for a flipped threshold and +i pi for an unflipped one.
 * usable() and assemble() read flip only through node_log, so inverting it
 * restores the sheet while cert.node still marks the same thresholds. */
xb_status track_upper_plan(xb_plan *plan) {
  if (plan == nullptr || plan->magic != plan_magic || plan->cert.failed != 0 ||
      !(plan->rect.im_hi <= 0) || !(plan->rect.im_lo < 0))
    return XB_ENOCERT;
  const double im_lo = plan->rect.im_lo, im_hi = plan->rect.im_hi;
  plan->rect.im_lo = -im_hi;
  plan->rect.im_hi = -im_lo;
  for (size_t i = 0; i < plan->n_vertex; ++i)
    plan->vertex[i] = conj(plan->vertex[i]);
  const size_t nq = plan->n_q, nb = (size_t)plan->model->p.n_bare;
  double complex *q = plan->data, *w = q + nq, *f = w + nq;
  for (size_t j = 0; j < nq; ++j) {
    q[j] = conj(q[j]);
    w[j] = conj(w[j]);
    xb_form_factors(plan->model, q[j], nb, f + j * nb);
  }
  for (int s = 0; s < 3; ++s)
    plan->flip[s] = !plan->flip[s];
  return XB_OK;
}

xb_status track_path(const xb_plan *plan, size_t *nq, size_t *dim,
                     const double complex **data) {
  if (plan->magic != plan_magic || plan->cert.failed)
    return XB_ENOCERT;
  const xb_model *m = plan->model;
  /* PP and PV have only D waves: their homogeneous equations have no bare
   * or contact source. A VV node would need the additional S-wave terms. */
  if (m->p.sector != XB_2PP || plan->cert.node[XB_VV])
    return XB_EARG;
  *nq = plan->n_q;
  *dim = 6 * plan->n_q + plan->cert.node[XB_PP] + plan->cert.node[XB_PV];
  *data = plan->data;
  return XB_OK;
}

/* Hand A = 1 + V_OME G back as a borrowed row-major matrix in ws, along
 * with its weights and the unweighted path + node sources in channel order. */
xb_status track_matrix(const xb_model *m, xb_ws *ws, const xb_plan *plan,
                       xb_cplx z, size_t nq, size_t dim, size_t ncols,
                       const double complex columns[static nq][6][ncols],
                       const double energies[static 2], double complex g[static dim],
                       double complex x[static dim][ncols], double complex **matrix) {
  xb_status status = usable(m, plan, z);
  if (status != XB_OK)
    return status;
  if (nq != plan->n_q || ncols != (size_t)m->p.n_bare + 3 || m->p.sector != XB_2PP ||
      plan->cert.node[XB_VV])
    return XB_EARG;
  onshell o;
  size_t n;
  status = assemble(m, ws, plan, as_complex(z), false, false, &o, &n);
  if (status != XB_OK)
    return status;
  if (n != dim)
    return XB_EARG;
  *matrix = ws->a;
  const double complex *q = plan->data, *w = q + nq;
  for (size_t r = 0; r < 6; ++r) {
    const int s = m->species[r];
    const double complex *weights = ws->g + (size_t)s * (nq + 1);
    memcpy(g + r * nq, weights, nq * sizeof *g);
    for (size_t j = 0; j < nq; ++j)
      memcpy(x[r * nq + j], columns[j][r], ncols * sizeof **x);
    if (!plan->cert.node[s])
      continue;
    const size_t row = o.entry[r];
    g[row] = weights[nq];
    memset(x[row], 0, ncols * sizeof **x);
    /* Evaluate Psi(k(z)) at its own bound-state energy E_p, NOT at z.
     * The free denominator at this node is z - E_p. */
    for (size_t p = 0; p < 2; ++p) {
      const size_t col = ncols - 2 + p;
      double complex sum = 0;
      for (size_t j = 0; j < nq; ++j) {
        xb_cplx v[36];
        status = xb_ome_block(m, ws, o.k[s], q[j], energies[p], s,
                              XB_ALL_SPECIES, 36, v, nullptr);
        if (status != XB_OK)
          return status;
        double complex block = 0;
        for (size_t c = 0; c < 6; ++c)
          block += as_complex(v[r * 6 + c]) * columns[j][c][col];
        sum += w[j] * q[j] * q[j] * block;
      }
      x[row][col] = -sum / (2 * xb_pi * xb_pi * (as_complex(z) - energies[p]));
    }
  }
  return XB_OK;
}
