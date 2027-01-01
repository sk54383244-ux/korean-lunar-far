"""Step 1. Precession in longitude along the moving ecliptic, from ERFA's long-term model
(Vondrak et al. 2011, 2012; +-200,000 years), refitted with frequencies of Berger (1978)."""
import erfa, numpy as np
from common import BUILD, GRID as T
from berger_precession import TERMS
M = erfa.ltecm(2000 + 100 * T); x, y = M[:, 0], M[:, 1]
r = -np.einsum('ni,ni->n', np.gradient(x, T, axis=0), y)
p = np.concatenate([[0], np.cumsum((r[1:] + r[:-1]) / 2 * (T[1] - T[0]))]); p = np.degrees(p - np.interp(0, T, p))
T, p = T[::50], p[::50]; rate = np.array([t[1] for t in TERMS]) / 36; wt = 1 + 300 * np.exp(-(T / 180) ** 4); g = np.exp(-(T / 300) ** 2)


def fit(s):
    c = [T ** 0, T / 1000] + [g * (T / 100) ** i for i in range(2, 8)]
    for i in s: c += [np.sin(np.radians(rate[i] * T)), np.cos(np.radians(rate[i] * T))]
    B = np.stack(c, 1); co = np.linalg.lstsq(B * wt[:, None], p * wt, rcond=None)[0]
    return co, p - B @ co


sel = []
for _ in range(16):
    sel.append(min((i for i in range(40) if i not in sel), key=lambda i: ((fit(sel + [i])[1] * wt) ** 2).sum()))
co, res = fit(sel); near = abs(T) < 155
print('precession: worst %.2f deg in +-200,000 years, %.1f arcsec in +-15,500 years' % (abs(res).max(), abs(res[near]).max() * 3600))
np.savez(BUILD / 'precession.npz', rate=rate[sel], co=co)
