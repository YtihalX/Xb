/* Per-cell certificate bounds for plot_shallow_mm_stop.py. It includes lse.c,
 * so the trial paths, the verdicts and every bound are the library's own; only
 * the bookkeeping by energy cell is new. */
#include "lse.c"

/* One trial path of certify_s40: the library's verdict on the whole rectangle
 * and, per energy cell c = i n_sub + j (i along Re E, j along Im E), the
 * smallest bounds over the node channels: the (C4) window, and (C5) split into
 * the node rows and columns along the path and the node-node pairs, whose
 * minimum is the library's (C5). Unlike certify_s40_path, (C5) is bounded even
 * where (C4) fails. GeV. */
typedef struct s40_trial {
  xb_cplx vertex[5];
  double margin[5];
  double c4[n_sub * n_sub], rows[n_sub * n_sub], pairs[n_sub * n_sub];
  int32_t n_vertex, failed;
} s40_trial;

/* The energy cells per rectangle side, n_sub of lse.c, for the caller's layout
 * of s40_trial. */
size_t s40_cells_per_side(void) { return n_sub; }

/* certify_s40_path's (C4) and (C5) loops, minimised per energy cell. */
static void cell_bounds(const xb_model *m, xb_rect r, const xb_plan *plan,
                        const int8_t node[static 3], s40_trial t[static 1]) {
  const double complex *v = plan->vertex;
  const size_t n = plan->n_vertex;
  const double vscale = vertex_scale(n, v);
  double xs[n_sub + 1], ys[n_sub + 1];
  cell_edges(r, xs, ys);
  box e[n_sub * n_sub][3][2];
  for (size_t c = 0; c < n_sub * n_sub; c++) {
    t->c4[c] = t->rows[c] = t->pairs[c] = INFINITY;
    const xb_rect cell = {.re_lo = xs[c / n_sub],
                          .re_hi = xs[c / n_sub + 1],
                          .im_lo = ys[c % n_sub],
                          .im_hi = ys[c % n_sub + 1]};
    for (int s = 0; s < 3; s++)
      if (node[s]) {
        node_boxes(cell, m->delta[s], m->mu[s], n, v, vscale, e[c][s]);
        t->c4[c] =
            fmin(t->c4[c],
                 down(m->p.m_pi - absmax(sub(e[c][s][1].y, e[c][s][0].y))));
      }
  }
  for (size_t g = 0; g + 1 < n; g++) {
    const double complex a = v[g], b = v[g + 1];
    const double count = fmax(1, ceil(cabs(b - a) / q_spacing));
    for (size_t i = 0; (double)i < count; i++) {
      const double t0 = (double)i / count, t1 = (double)(i + 1) / count;
      const double complex pa = (1 - t0) * a + t0 * b,
                           pb = (1 - t1) * a + t1 * b;
      const box p = piece(pa, pb, vscale);
      for (size_t c = 0; c < n_sub * n_sub; c++)
        for (int s = 0; s < 3; s++)
          if (node[s])
            t->rows[c] = fmin(
                t->rows[c],
                node_piece(m, e[c][s], pa, pb, &p,
                           m->order_mask[s][XB_ALL_SPECIES],
                           m->order_mask[XB_ALL_SPECIES][s],
                           (ivl){.lo = xs[c / n_sub], .hi = xs[c / n_sub + 1]},
                           vscale, false));
    }
  }
  const double mass[2] = {m->p.m_pi, m->p.m_eta};
  for (size_t c = 0; c < n_sub * n_sub; c++)
    for (int s = 0; s < 3; s++)
      for (int u = 0; u < 3; u++)
        for (int b = 0; b < 4 && node[s] && node[u]; b++)
          for (int f = 0; f < 2 && (m->order_mask[s][u] >> b & 1u); f++) {
            const query y = {
                .re = {.lo = xs[c / n_sub], .hi = xs[c / n_sub + 1]},
                .t = m->t[b],
                .h = m->h[b],
                .a = m->a[b],
                .mass = mass[f],
                .row = true};
            t->pairs[c] =
                fmin(t->pairs[c], pair_bound(2, e[c][s], 2, e[c][u], &y));
          }
}

/* One call of certify_s40_path on the plan's current path, recorded. */
static unsigned record(const xb_model *m, xb_rect r, const xb_plan *plan,
                       const bool present[static 3],
                       const bool mandatory[static 3], s40_trial t[static 1]) {
  xb_cert cert = {.margin = {NAN, NAN, NAN, NAN, NAN}};
  const unsigned needs =
      certify_s40_path(m, r, plan, present, mandatory, false, &cert);
  t->n_vertex = (int32_t)plan->n_vertex;
  for (size_t i = 0; i < 5; i++) {
    t->vertex[i] = i < plan->n_vertex ? (xb_cplx){creal(plan->vertex[i]),
                                                   cimag(plan->vertex[i])}
                                      : (xb_cplx){NAN, NAN};
    t->margin[i] = cert.margin[i];
  }
  t->failed = cert.failed;
  cell_bounds(m, r, plan, cert.node, t);
  return needs;
}

/* certify_s40's gentle trial sequence on the S40 rectangle r, recorded trial by
 * trial up to the first that certifies: the real path, then the reference
 * polygon at quarter to full depth, first on the failing channels' abscissae
 * and then on all mandatory ones. The steep trials that follow in the library
 * are not replayed. Returns the number of trials, at most 9. */
size_t s40_trials(const xb_model *m, xb_rect r, xb_sheet sheet,
                  s40_trial out[static 9]) {
  const int8_t sign[3] = {sheet.pp, sheet.pv, sheet.vv};
  xb_plan plan = {.model = m,
                  .rect = r,
                  .flip = {sign[0] < 0, sign[1] < 0, sign[2] < 0}};
  bool present[3], mandatory[3];
  unsigned all = 0;
  for (int s = 0; s < 3; s++) {
    present[s] = !isnan(m->delta[s]);
    mandatory[s] = present[s] && (plan.flip[s] || m->delta[s] < r.re_hi);
    if (mandatory[s])
      all |= 1u << s;
  }
  size_t count = 0;
  plan.n_vertex = 2;
  plan.vertex[1] = m->p.cutoff;
  const unsigned needs =
      record(m, r, &plan, present, mandatory, &out[count++]);
  if (needs == 0)
    return count;

  const double re_c = (r.re_lo + r.re_hi) / 2, im_c = (r.im_lo + r.im_hi) / 2;
  const unsigned masks[2] = {needs, all};
  for (size_t i = 0; i < (needs == all ? 1u : 2u); i++) {
    double complex base[5];
    size_t n = 1;
    for (int s = 0; s < 3; s++) {
      if (!(masks[i] >> s & 1u))
        continue;
      const double complex k =
          csqrt(k_squared(re_c, im_c, m->delta[s], m->mu[s]));
      const double x = creal(k);
      if (!(0 < x && x < m->p.cutoff))
        continue;
      size_t j = n++;
      for (; j > 1 && creal(base[j - 1]) > x; j--)
        base[j] = base[j - 1];
      base[j] = __builtin_complex(x, -fmin(fabs(cimag(k)), x));
    }
    if (n == 1)
      continue;
    plan.vertex[n++] = m->p.cutoff;
    plan.n_vertex = n;
    for (int quarter = 1; quarter <= 4; quarter++) {
      for (size_t j = 1; j + 1 < n; j++)
        plan.vertex[j] =
            __builtin_complex(creal(base[j]), cimag(base[j]) * (quarter / 4.0));
      s40_trial *t = &out[count++];
      record(m, r, &plan, present, mandatory, t);
      if (t->failed == 0 || t->failed == 2)
        break;
    }
    if (out[count - 1].failed == 0)
      return count;
  }
  return count;
}
