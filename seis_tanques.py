"""
Sistema de 6 tanques esféricos (LIC/EQ/UFRJ), configuração de Johansson com α.

Numeração (Carvalho, 2026): TK1, TK2 no topo; TK3, TK4 no meio; TK5, TK6 na base.
Bomba 1: α1 q1 -> TK1 e (1-α1) q1 -> TK4.  Bomba 2: α2 q2 -> TK2 e (1-α2) q2 -> TK3.
Saída por gravidade através de válvula manual: q_out,i = k_i sqrt(h_i).

Unidades: h [cm], q [cm^3/s], k [cm^2.5/s], t [s].
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla
from scipy.optimize import minimize


# --------------------------------------------------------------------------- #
# Parâmetros e modelo não linear
# --------------------------------------------------------------------------- #
@dataclass
class Params:
    D: np.ndarray = field(default_factory=lambda: np.full(6, 25.0))   # diâmetros [cm]
    k: np.ndarray = field(default_factory=lambda: np.full(6, 33.1))   # coef. de válvula [cm^2.5/s]
    q_max: float = 379.0                                              # vazão máx. de uma bomba [cm^3/s]

    def __post_init__(self):
        self.D = np.asarray(self.D, float)
        self.k = np.asarray(self.k, float)


def area(h, D):
    """Área da seção transversal da esfera no nível h: A(h) = π h (D - h)."""
    return np.pi * h * (D - h)


def volume(h, D):
    """Volume da calota até h: V(h) = π (D h²/2 - h³/3)."""
    return np.pi * (D * h**2 / 2.0 - h**3 / 3.0)


def inflows(h, q, alpha, p: Params):
    """Vazões de entrada em cada tanque [cm^3/s]."""
    a1, a2 = alpha
    q1, q2 = q
    out = p.k * np.sqrt(np.maximum(h, 0.0))
    return np.array([
        a1 * q1,
        a2 * q2,
        out[0] + (1 - a2) * q2,
        out[1] + (1 - a1) * q1,
        out[2],
        out[3],
    ])


def rhs(t, h, q, alpha, p: Params):
    """dh/dt do modelo não linear."""
    out = p.k * np.sqrt(np.maximum(h, 0.0))
    return (inflows(h, q, alpha, p) - out) / area(h, p.D)


# --------------------------------------------------------------------------- #
# Estado estacionário (solução analítica)
# --------------------------------------------------------------------------- #
def steady_state(q, alpha, p: Params):
    """
    No estado estacionário, a vazão de saída de cada tanque é igual à de entrada:
        Q1 = α1 q1,  Q2 = α2 q2,  Q3 = Q5 = α1 q1 + (1-α2) q2,  Q4 = Q6 = α2 q2 + (1-α1) q1
    logo h_i = (Q_i / k_i)².
    """
    a1, a2 = alpha
    q1, q2 = q
    Q = np.array([a1 * q1,
                  a2 * q2,
                  a1 * q1 + (1 - a2) * q2,
                  a2 * q2 + (1 - a1) * q1,
                  a1 * q1 + (1 - a2) * q2,
                  a2 * q2 + (1 - a1) * q1])
    return (Q / p.k) ** 2, Q


# --------------------------------------------------------------------------- #
# Linearização
# --------------------------------------------------------------------------- #
@dataclass
class LinearModel:
    alpha: tuple
    q: tuple
    h: np.ndarray      # níveis estacionários
    K: np.ndarray      # ganhos estáticos locais K_i = 2 sqrt(h_i)/k_i  [cm / (cm^3/s)]
    tau: np.ndarray    # constantes de tempo τ_i = A(h_i) K_i  [s]
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray


def linearize(q, alpha, p: Params, outputs=(2, 3)) -> LinearModel:
    """Matrizes (A, B, C, D) em variáveis-desvio, com estados h1..h6 e entradas (q1, q2)."""
    a1, a2 = alpha
    h, _ = steady_state(q, alpha, p)
    if np.any(h <= 0) or np.any(h >= p.D):
        raise ValueError(f"Estado estacionário fora da esfera: h = {h}")
    Ar = area(h, p.D)
    K = 2.0 * np.sqrt(h) / p.k
    tau = Ar * K

    A = np.diag(-1.0 / tau)
    upstream = {2: 0, 3: 1, 4: 2, 5: 3}            # tanque i recebe a descarga de j
    for i, j in upstream.items():
        A[i, j] = K[i] / (K[j] * tau[i])           # = 1/(K_j A_i)

    B = np.zeros((6, 2))
    B[0, 0] = a1 * K[0] / tau[0]
    B[1, 1] = a2 * K[1] / tau[1]
    B[2, 1] = (1 - a2) * K[2] / tau[2]
    B[3, 0] = (1 - a1) * K[3] / tau[3]

    C = np.zeros((len(outputs), 6))
    for r, i in enumerate(outputs):
        C[r, i] = 1.0
    return LinearModel(tuple(alpha), tuple(q), h, K, tau, A, B, C, np.zeros((len(outputs), 2)))


def numerical_jacobian(q, alpha, p: Params, eps=1e-6):
    """Jacobianos por diferenças centrais, para conferir a linearização analítica."""
    h, _ = steady_state(q, alpha, p)
    n = 6
    A = np.zeros((n, n))
    B = np.zeros((n, 2))
    for j in range(n):
        dh = np.zeros(n); dh[j] = eps * max(1.0, h[j])
        A[:, j] = (rhs(0, h + dh, q, alpha, p) - rhs(0, h - dh, q, alpha, p)) / (2 * dh[j])
    qv = np.asarray(q, float)
    for j in range(2):
        dq = np.zeros(2); dq[j] = eps * max(1.0, qv[j])
        B[:, j] = (rhs(0, h, qv + dq, alpha, p) - rhs(0, h, qv - dq, alpha, p)) / (2 * dq[j])
    return A, B


# --------------------------------------------------------------------------- #
# Ganho estático, matriz de transferência, polos e zeros
# --------------------------------------------------------------------------- #
def static_gain(lm: LinearModel):
    return -lm.C @ np.linalg.solve(lm.A, lm.B) + lm.D


def static_gain_analytic(lm: LinearModel):
    a1, a2 = lm.alpha
    K3, K4 = lm.K[2], lm.K[3]
    return np.array([[a1 * K3, (1 - a2) * K3],
                     [(1 - a1) * K4, a2 * K4]])


def tf_eval(lm: LinearModel, s):
    """G(s) = C (sI - A)^{-1} B + D avaliada em s complexo."""
    return lm.C @ np.linalg.solve(s * np.eye(6) - lm.A, lm.B) + lm.D


def tf_eval_analytic(lm: LinearModel, s):
    a1, a2 = lm.alpha
    K, t = lm.K, lm.tau
    g = lambda i: 1.0 / (t[i] * s + 1.0)
    return np.array([[a1 * K[2] * g(0) * g(2), (1 - a2) * K[2] * g(2)],
                     [(1 - a1) * K[3] * g(3), a2 * K[3] * g(1) * g(3)]])


def eta(alpha):
    a1, a2 = alpha
    return a1 * a2 / ((1 - a1) * (1 - a2))


def poles(lm: LinearModel):
    """Polos de G(s): -1/τ1..-1/τ4 (os modos de TK5 e TK6 não são observáveis em y = (h3, h4))."""
    return np.sort(-1.0 / lm.tau[:4])


def transmission_zeros_analytic(lm: LinearModel):
    """Raízes de τ1 τ2 s² + (τ1 + τ2) s + (1 - η) = 0."""
    t1, t2 = lm.tau[0], lm.tau[1]
    return np.sort(np.roots([t1 * t2, t1 + t2, 1.0 - eta(lm.alpha)]).real)


def invariant_zeros(A, B, C, D):
    """Zeros invariantes: autovalores generalizados finitos do pencil de Rosenbrock."""
    n, m = B.shape
    p_ = C.shape[0]
    M = np.block([[A, B], [-C, D]])
    N = np.block([[np.eye(n), np.zeros((n, m))], [np.zeros((p_, n + m))]])
    w = sla.eigvals(M, N)
    w = w[np.isfinite(w)]
    return np.sort_complex(w)


def minimal_realization_4(lm: LinearModel):
    """Realização mínima de ordem 4: retira h5 e h6, que não afetam y = (h3, h4)."""
    idx = [0, 1, 2, 3]
    return lm.A[np.ix_(idx, idx)], lm.B[idx, :], lm.C[:, idx], lm.D


def zero_output_direction(lm: LinearModel, z):
    """Direção de saída y_z do zero z: y_z^H G(z) = 0, com ||y_z|| = 1."""
    U, s, Vh = np.linalg.svd(tf_eval(lm, z))
    return U[:, -1], s


# --------------------------------------------------------------------------- #
# RGA, escalonamento e condicionamento
# --------------------------------------------------------------------------- #
def rga(G):
    return G * np.linalg.inv(G).T


def cond(G):
    s = np.linalg.svd(G, compute_uv=False)
    return s[0] / s[-1]


def scale(G, e_max, u_max):
    """G~ = De^{-1} G Du  (Skogestad & Postlethwaite, 2005, §1.4)."""
    return np.diag(1.0 / np.asarray(e_max)) @ G @ np.diag(np.asarray(u_max))


def minimized_cond(G):
    """γ*(G) = min_{D1,D2 diagonais} γ(D1 G D2), por otimização sobre log das diagonais."""
    n = G.shape[0]

    def f(x):
        d1 = np.exp(x[:n]); d2 = np.exp(x[n:])
        return np.log(cond(np.diag(d1) @ G @ np.diag(d2)))

    best = None
    rng = np.random.default_rng(0)
    for _ in range(20):
        r = minimize(f, rng.normal(size=2 * n), method="Nelder-Mead",
                     options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000))
        if best is None or r.fun < best.fun:
            best = r
    return float(np.exp(best.fun))


def minimized_cond_2x2(G):
    """Fórmula fechada para 2x2: γ* = σ + sqrt(σ² - 1), com σ = ||Λ||_sum / 2 = |λ11| + |1 - λ11|."""
    L = rga(G)
    m = 0.5 * np.abs(L).sum()
    return m + np.sqrt(m**2 - 1.0)
