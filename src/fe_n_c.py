import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import ConvexHull
from fe_n import R, ghserfe, ghsernn, gfccfe, ghcpfe, magnetic


def ghsercc(T):
    return (-17368.441 + 170.73 * T - 24.3 * T * np.log(T) - 4.723e-04 * T**2
            + 2562600 / T - 2.643e08 / T**2 + 1.2e10 / T**3)


class Phase:
    def __init__(self, label, a, c, end, L=None, mag=None, species=("N", "C")):
        self.label, self.a, self.c, self.end = label, a, c, end
        self.L = L or {}
        self.mag = mag
        self.species = species

    def gf(self, yN, yC, T):
        yN, yC = np.asarray(yN, float), np.asarray(yC, float)
        y = {"N": yN, "C": yC, "Va": 1 - yN - yC}
        G = sum(y[k] * self.end[k](T) for k in self.end)
        for k in ("N", "C", "Va"):
            yk = np.clip(y[k], 1e-300, None)
            G = G + self.c * R * T * np.where(y[k] > 0, y[k] * np.log(yk), 0.0)
        for (i, j), terms in self.L.items():
            for n, Ln in enumerate(terms):
                G = G + y[i] * y[j] * Ln(T) * (y[i] - y[j]) ** n
        if self.mag is not None:
            G = G + magnetic(T, *self.mag)
        return G

    def atoms(self, yN, yC):
        return self.a + self.c * (yN + yC)

    def composition(self, yN, yC):
        n = self.atoms(yN, yC)
        return self.c * yN / n, self.c * yC / n

    def gm(self, yN, yC, T):
        return self.gf(yN, yC, T) / self.atoms(yN, yC)

    def partials(self, yN, yC, T):
        y = {"N": yN, "C": yC, "Va": 1 - yN - yC}
        d = {k: self.end[k](T) + self.c * R * T * (np.log(max(y[k], 1e-300)) + 1) for k in ("N", "C", "Va")}
        for (i, j), terms in self.L.items():
            for n, Ln in enumerate(terms):
                L, u = Ln(T), y[i] - y[j]
                base = L * u**n
                dn = L * n * u ** (n - 1) if n > 0 else 0.0
                d[i] += y[j] * base + y[i] * y[j] * dn
                d[j] += y[i] * base - y[i] * y[j] * dn
        return d

    def potentials(self, yN, yC, T):
        g = self.gf(yN, yC, T)
        d = self.partials(yN, yC, T)
        dN = d["N"] - d["Va"] if "N" in self.species else 0.0
        dC = d["C"] - d["Va"]
        mu_fe = (g - yN * dN - yC * dC) / self.a
        return mu_fe, dN / self.c, dC / self.c


ALPHA = Phase("α", 1, 3, {"N": lambda T: ghserfe(T) + 3 * ghsernn(T) + 93562 + 165.07 * T,
                          "C": lambda T: ghserfe(T) + 3 * ghsercc(T) + 322050 + 75.667 * T,
                          "Va": ghserfe},
              L={("C", "Va"): [lambda T: -190 * T]}, mag=(1043, 2.22, 0.4, -1))
GAMMA = Phase("γ", 1, 1, {"N": lambda T: ghserfe(T) + ghsernn(T) - 20277 + 245.3931 * T - 21.2984 * T * np.log(T),
                          "C": lambda T: gfccfe(T) + ghsercc(T) + 77207 - 15.877 * T,
                          "Va": gfccfe},
              L={("C", "Va"): [lambda T: -34671.0], ("N", "Va"): [lambda T: -26150.0], ("C", "N"): [lambda T: 8218.0]},
              mag=(-201, -2.1, 0.28, -3))
GAMMA_P = Phase("γ′", 4, 1, {"N": lambda T: 4 * ghserfe(T) + ghsernn(T) - 37744 + 72.786 * T,
                             "C": lambda T: 4 * ghserfe(T) + ghsercc(T) + 20000,
                             "Va": lambda T: 4 * ghserfe(T) + 12066 + 3.691 * T})
EPSILON = Phase("ε", 1, 0.5, {"N": lambda T: ghserfe(T) + 0.5 * ghsernn(T) - 13863 + 40.2123 * T,
                              "C": lambda T: gfccfe(T) + 0.5 * ghsercc(T) + 52905 - 11.9075 * T,
                              "Va": ghcpfe},
                L={("C", "Va"): [lambda T: -53059.0, lambda T: -38756.0],
                   ("N", "Va"): [lambda T: 8186 - 18.127 * T, lambda T: -24378 + 24.959 * T],
                   ("C", "N"): [lambda T: -20772 - 32.504 * T, lambda T: -28839.0]})
CEMENTITE = Phase("θ", 3, 1, {"N": lambda T: 0.0,
                              "C": lambda T: -8983 + 658.38 * T - 113.578 * T * np.log(T) - 0.003059 * T**2 + 610500 / T,
                              "Va": lambda T: 3 * ghserfe(T) + 44782 - 11.59 * T},
                  mag=(485, 1.51, 0.28, -3), species=("C",))
PHASES = [ALPHA, GAMMA, GAMMA_P, EPSILON, CEMENTITE]
BY_LABEL = {p.label: p for p in PHASES}


def sample(p):
    if p.label == "θ":
        yC = np.linspace(0.9, 1 - 1e-9, 200)
        return np.zeros_like(yC), yC
    if p.label == "α":
        g = np.concatenate([[0.0], np.geomspace(1e-7, 0.05, 70)])
    elif p.label == "γ":
        g = np.concatenate([[0.0], np.geomspace(1e-5, 0.02, 40), np.linspace(0.02, 0.4, 260)[1:]])
    else:
        g = np.linspace(0, 1, 321)
    N, C = np.meshgrid(g, g)
    m = N + C <= 1 - 1e-9
    return N[m], C[m]


def section(T, xmax=0.4):
    pts, lab = [], []
    for k, p in enumerate(PHASES):
        yN, yC = sample(p)
        xN, xC = p.composition(yN, yC)
        keep = (xN <= xmax) & (xC <= xmax)
        pts.append(np.column_stack([xN[keep], xC[keep], p.gm(yN[keep], yC[keep], T)]))
        lab.append(np.full(keep.sum(), k))
    pts, lab = np.vstack(pts), np.concatenate(lab)
    scale = np.array([1, 1, 1e-5])
    hull = ConvexHull(pts * scale)
    lower = hull.equations[:, 2] < -1e-12
    return pts, lab, hull.simplices[lower]


def equilibrium(labels, T=None, guess=None):
    ps = [BY_LABEL[l] for l in labels]
    n_var = [1 if p.label == "θ" else 2 for p in ps]

    def unpack(z):
        out, i = [], 0
        for p, n in zip(ps, n_var):
            if n == 1:
                out.append((0.0, z[i])); i += 1
            else:
                out.append((z[i], z[i + 1])); i += 2
        return out, (z[i] if T is None else T)

    def eq(z):
        ys, temp = unpack(z)
        mus = [p.potentials(yN, yC, temp) for p, (yN, yC) in zip(ps, ys)]
        r = []
        for k in range(1, len(ps)):
            r.append((mus[k][0] - mus[0][0]))
            r.append((mus[k][2] - mus[0][2]))
        nb = [m for p, m in zip(ps, mus) if "N" in p.species]
        for k in range(1, len(nb)):
            r.append(nb[k][1] - nb[0][1])
        return r

    nT = 1 if T is None else 0
    q0 = np.concatenate([np.log(np.clip(guess[:len(guess) - nT], 1e-14, None)), guess[len(guess) - nT:]])

    def to_z(q):
        return np.concatenate([np.exp(q[:len(q) - nT]), q[len(q) - nT:]])

    sol = least_squares(lambda q: np.array(eq(to_z(q))) / (R * 800), q0, x_scale="jac", xtol=1e-15, ftol=1e-15, gtol=1e-15)
    z = to_z(sol.x)
    ys, temp = unpack(z)
    return [p.composition(*y) for p, y in zip(ps, ys)], temp, np.abs(eq(z)).max()
