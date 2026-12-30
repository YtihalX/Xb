## Xb2 todos

- [x] Try to remove the G wave interaction to see if the Lambda dependent pole disappears
  - Spec (user, 2026-12-17): drop the $B^*\bar B^*(^5G_2)$ channel (five-channel $2^{++}$ basis).
  - Inputs: baseline and shallow $C$, $V_0$ at $\Lambda=4$ GeV; baseline also with the fixed-$m_b$ $1^{++}$ refits $C(\Lambda)$, $V_0(\Lambda)$ on the census grid $\Lambda=3$–5 GeV (0.25 GeV steps). $g_{\rm lat}$, $N=4$, physical masses, no projector.
  - Done 2026-12-17: NOTEBOOK.md, Established, "$2^{++}$ bound states without the $G$ wave".
  - Output: bound states below $B\bar B$ (real axis only), compared with the six-channel census; whether the levels at 10547.7 MeV (4 GeV) and 10408.5 MeV (5 GeV) survive; the $(1,3)D$ fraction of every remaining level.
- [x] Let counter term C change to minimize Delta M, see how C changes in this fit
  - Spec (user, 2026-12-17): $C$ alone free; minimize the nearest-pole $2^{++}$ $\Delta M$ (bound pole nearest each PDG $\chi_{b2}(1P,2P,3P)$ central mass) against PDG 2026.
  - Two scans: baseline $V_0=371.47$ MeV from $C=-16.268$, shallow $V_0=361.60$ MeV from $C=2.665\ \text{GeV}^{-2}$. $\Lambda=4$ GeV, $g_{\rm lat}$, $N=4$, six channels, no projector. Independent of the first item.
  - Method: dense scan over a wide $C$ range including $C=\pm\infty$ with the affine contact determinant; refine each local minimum with the full determinant.
  - Done 2026-12-17: NOTEBOOK.md, Established, "$C$ fit of the nearest-pole $2^{++}$ $\Delta M$".
  - Output: $C$ at the minimum, the three signed residuals, and which pole is nearest each mass along the scan.
