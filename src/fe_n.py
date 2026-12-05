import numpy as np
from scipy.optimize import fsolve, brentq

R = 8.31451


def ghserfe(T):
    if T < 1811:
        return 1225.7 + 124.134 * T - 23.5143 * T * np.log(T) - 0.00439752 * T**2 - 5.8927e-08 * T**3 + 77359 / T
    return -25383.581 + 299.31255 * T - 46 * T * np.log(T) + 2.29603e31 * T**-9


def ghsernn(T):
    if T < 950:
        return -3750.675 - 9.45425 * T - 12.7819 * T * np.log(T) - 0.00176686 * T**2 + 2.681e-09 * T**3 - 32374 / T
    if T < 3350:
        return -7358.85 + 17.2003 * T - 16.3699 * T * np.log(T) - 6.5107e-04 * T**2 + 3.0097e-08 * T**3 + 563070 / T
    return -16392.8 + 50.26 * T - 20.4695 * T * np.log(T) + 2.39754e-04 * T**2 - 8.333e-09 * T**3 + 4596375 / T


def gfccfe(T):
    if T < 1811:
        return -1462.4 + 8.282 * T - 1.15 * T * np.log(T) + 6.4e-04 * T**2 + ghserfe(T)
    return -1713.815 + 0.940009 * T + ghserfe(T) + 4.9251e30 * T**-9


def ghcpfe(T):
    if T < 1811:
        return -3705.78 + 12.591 * T - 1.15 * T * np.log(T) + 6.4e-04 * T**2 + ghserfe(T)
    return -3957.195 + 5.249009 * T + ghserfe(T) + 4.9251e30 * T**-9


def magnetic(T, tc, beta, p, afm):
    if tc < 0:
        tc, beta = tc / afm, beta / afm
    if tc <= 0 or beta <= 0:
        return 0.0
    t = T / tc
    D = 518 / 1125 + 11692 / 15975 * (1 / p - 1)
    if t < 1:
        g = 1 - (79 / (140 * p * t) + 474 / 497 * (1 / p - 1) * (t**3 / 6 + t**9 / 135 + t**15 / 600)) / D
    else:
        g = -(t**-5 / 10 + t**-15 / 315 + t**-25 / 1500) / D
    return R * T * np.log(beta + 1) * g


class Phase:
    def __init__(self, name, label, a, c, g_fe_n, g_fe_va, L=(), mag=None):
        self.name, self.label, self.a, self.c = name, label, a, c
        self.g_fe_n, self.g_fe_va, self.L, self.mag = g_fe_n, g_fe_va, L, mag
        self.xmax = c / (a + c)

    def gibbs(self, x, T):
        x = np.asarray(x, float)
        y = np.clip(self.a * x / (self.c * (1 - x)), 1e-15, 1 - 1e-15)
        v = 1 - y
        G = y * self.g_fe_n(T) + v * self.g_fe_va(T)
        G = G + self.c * R * T * (y * np.log(y) + v * np.log(v))
        for k, Lk in enumerate(self.L):
            G = G + y * v * Lk(T) * (y - v) ** k
        if self.mag is not None:
            G = G + magnetic(T, *self.mag)
        return G / (self.a + self.c * y)

    def slope(self, x, T, h=1e-8):
        return (self.gibbs(x + h, T) - self.gibbs(x - h, T)) / (2 * h)

    def potentials(self, x, T):
        G, s = self.gibbs(x, T), self.slope(x, T)
        return G - x * s, G + (1 - x) * s


ALPHA = Phase("BCC_A2", "α", 1, 3, lambda T: ghserfe(T) + 3 * ghsernn(T) + 93562 + 165.07 * T, ghserfe,
              mag=(1043, 2.22, 0.4, -1))
GAMMA = Phase("FCC_A1", "γ", 1, 1, lambda T: ghserfe(T) + ghsernn(T) - 20277 + 245.3931 * T - 21.2984 * T * np.log(T), gfccfe,
              L=(lambda T: -26150.0,), mag=(-201, -2.1, 0.28, -3))
GAMMA_P = Phase("FE4N_L1", "γ′", 4, 1, lambda T: 4 * ghserfe(T) + ghsernn(T) - 37744 + 72.786 * T,
                lambda T: 4 * ghserfe(T) + 12066 + 3.691 * T)
EPSILON = Phase("HCP_A3", "ε", 1, 0.5, lambda T: ghserfe(T) + 0.5 * ghsernn(T) - 13863 + 40.2123 * T, ghcpfe,
                L=(lambda T: 8186 - 18.127 * T, lambda T: -24378 + 24.959 * T))
PHASES = [ALPHA, GAMMA, GAMMA_P, EPSILON]


def two_phase(p1, p2, T, guess):
    def eq(z):
        a, b = z
        m1, m2 = p1.potentials(a, T), p2.potentials(b, T)
        return [m1[0] - m2[0], m1[1] - m2[1]]
    sol = fsolve(eq, guess, xtol=1e-11)
    if not (0 < sol[0] < p1.xmax and 0 < sol[1] < p2.xmax) or np.abs(eq(sol)).max() > 1e-4:
        return None
    return sol


def three_phase(p1, p2, p3, guess):
    def eq(z):
        a, b, c, T = z
        m1, m2, m3 = p1.potentials(a, T), p2.potentials(b, T), p3.potentials(c, T)
        return [m1[0] - m2[0], m1[1] - m2[1], m1[0] - m3[0], m1[1] - m3[1]]
    return fsolve(eq, guess, xtol=1e-11)


def congruent(p1, p2, guess):
    def eq(z):
        x, T = z
        return [p1.gibbs(x, T) - p2.gibbs(x, T), p1.slope(x, T) - p2.slope(x, T)]
    return fsolve(eq, guess, xtol=1e-11)


GRIDS = {
    "α": np.concatenate([np.geomspace(1e-7, 0.02, 1500), np.linspace(0.02, 0.1, 300)[1:]]),
    "γ": np.concatenate([np.geomspace(1e-7, 0.02, 1500), np.linspace(0.02, 0.2, 2000)[1:]]),
    "γ′": np.linspace(0.15, 0.2 - 1e-7, 2500),
    "ε": np.linspace(0.1, 1 / 3 - 1e-7, 2500),
}


def lower_hull(T):
    pts = []
    for p in PHASES:
        x = GRIDS[p.label]
        pts += [(xi, gi, p.label) for xi, gi in zip(x, p.gibbs(x, T))]
    pts.sort(key=lambda q: q[0])
    hull = []
    for q in pts:
        while len(hull) >= 2:
            (x1, g1, _), (x2, g2, _) = hull[-2], hull[-1]
            if (x2 - x1) * (q[1] - g1) - (g2 - g1) * (q[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(q)
    return hull


BY_LABEL = {p.label: p for p in PHASES}


def equilibria(T, xmax=0.3):
    hull = lower_hull(T)
    out = []
    for (x1, _, l1), (x2, _, l2) in zip(hull[:-1], hull[1:]):
        if l1 != l2 and x1 < xmax:
            sol = two_phase(BY_LABEL[l1], BY_LABEL[l2], T, [x1, x2])
            if sol is not None and abs(sol[0] - x1) < 0.02 and abs(sol[1] - x2) < 0.02:
                x1, x2 = sol
            out.append((l1, l2, x1, x2))
    return out
