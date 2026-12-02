"""
Modelo dos 6 tanques esféricos (configuração de Johansson) e as contas lineares do IHMPC.

Numeração (Carvalho, 2026): TK1, TK2 no topo; TK3, TK4 no meio; TK5, TK6 na base.
Bomba virtual 1: alpha1*q1 -> TK1 e (1-alpha1)*q1 -> TK4.  Bomba virtual 2: alpha2*q2 -> TK2 e (1-alpha2)*q2 -> TK3.

Parâmetros de incerteza (vetor theta completo, nesta ordem):
    f_k1..f_k6  fator do coeficiente de cada válvula   (nominal 1)
    f_b1, f_b2  fator de ganho de cada bomba virtual    (nominal 1)
    delta3, delta4  vazamento saindo de TK3 / TK4 [cm^3/s] (nominal 0)
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

C_SAIDA = np.zeros((2, 6)); C_SAIDA[0, 2] = 1.0; C_SAIDA[1, 3] = 1.0      # y = (h3, h4)

NOMES_THETA = ["f_k1", "f_k2", "f_k3", "f_k4", "f_k5", "f_k6", "f_b1", "f_b2", "delta3", "delta4"]
THETA_NOMINAL = np.array([1.0] * 8 + [0.0, 0.0])


def edos_theta(h, q, alpha, k, D, theta):
    """dh/dt com parâmetros:  A(h_i) dh_i/dt = entra_i - f_ki k_i sqrt(h_i) - vazamento_i."""
    a1, a2 = alpha
    fk, fb1, fb2, d3, d4 = theta[:6], theta[6], theta[7], theta[8], theta[9]
    hp = np.clip(h, 1e-3, D - 1e-3)          # evita a singularidade da esfera em h = 0 e h = D
    A = np.pi * hp * (D - hp)
    qout = fk * k * np.sqrt(hp)
    q1, q2 = fb1 * q[0], fb2 * q[1]
    qin = np.array([a1 * q1, a2 * q2,
                    qout[0] + (1 - a2) * q2, qout[1] + (1 - a1) * q1,
                    qout[2], qout[3]])
    qsai = qout.copy(); qsai[2] += d3; qsai[3] += d4
    return (qin - qsai) / A


def edos(t, h, q, alpha, k, D):
    """dh/dt do modelo nominal (todos os parâmetros no valor nominal)."""
    return edos_theta(h, q, alpha, k, D, THETA_NOMINAL)


def estacionario_theta(q, alpha, k, theta):
    """Estacionário explícito: h_i = (Q_i / (f_ki k_i))^2, com Q_i a vazão que sai pela válvula do tanque i."""
    a1, a2 = alpha
    fk, fb1, fb2, d3, d4 = theta[:6], theta[6], theta[7], theta[8], theta[9]
    Q1 = a1 * fb1 * q[0]
    Q2 = a2 * fb2 * q[1]
    Q3 = Q1 + (1 - a2) * fb2 * q[1] - d3
    Q4 = Q2 + (1 - a1) * fb1 * q[0] - d4
    Q = np.array([Q1, Q2, Q3, Q4, Q3, Q4])
    return (np.maximum(Q, 0.0) / (fk * k)) ** 2


def estacionario(q, alpha, k):
    return estacionario_theta(q, alpha, k, THETA_NOMINAL)


def alvo_theta(sp, alpha, k, theta, u_lo, u_hi):
    """
    Alvo (x_s, u_s) com os parâmetros theta. Impondo h3 = sp3 e h4 = sp4 no estacionário:
        [a1 fb1, (1-a2) fb2; (1-a1) fb1, a2 fb2] u_s = [fk3 k3 sqrt(sp3) + d3; fk4 k4 sqrt(sp4) + d4]
    Se u_s violar os limites, o set-point é inalcançável e o alvo vira o estacionário mais próximo
    (mínimos quadrados nos níveis, com os limites das bombas).
    """
    a1, a2 = alpha
    fk, fb1, fb2, d3, d4 = theta[:6], theta[6], theta[7], theta[8], theta[9]
    M = np.array([[a1 * fb1, (1 - a2) * fb2], [(1 - a1) * fb1, a2 * fb2]])
    rhs = np.array([fk[2] * k[2] * np.sqrt(sp[0]) + d3, fk[3] * k[3] * np.sqrt(sp[1]) + d4])
    u_s = np.linalg.solve(M, rhs)
    if np.all(u_s >= u_lo) and np.all(u_s <= u_hi):
        return estacionario_theta(u_s, alpha, k, theta), u_s, True
    erro = lambda q: np.sum((C_SAIDA @ estacionario_theta(q, alpha, k, theta) - np.asarray(sp)) ** 2)
    r = minimize(erro, np.clip(u_s, u_lo, u_hi), method="L-BFGS-B", bounds=list(zip(u_lo, u_hi)))
    return estacionario_theta(r.x, alpha, k, theta), r.x, False


def linearizar(h_ee, alpha, k, D):
    """Jacobianos A, B do modelo nominal no estado estacionário h_ee."""
    a1, a2 = alpha
    At = np.pi * h_ee * (D - h_ee)
    Kg = 2.0 * np.sqrt(h_ee) / k
    tau = At * Kg
    A = np.diag(-1.0 / tau)
    for i, j in {2: 0, 3: 1, 4: 2, 5: 3}.items():
        A[i, j] = Kg[i] / (Kg[j] * tau[i])
    B = np.zeros((6, 2))
    B[0, 0] = a1 / At[0]
    B[1, 1] = a2 / At[1]
    B[2, 1] = (1 - a2) / At[2]
    B[3, 0] = (1 - a1) / At[3]
    return A, B


def zoh(A, B, dt):
    n, nu = B.shape
    M = np.zeros((n + nu, n + nu))
    M[:n, :n], M[:n, n:] = A, B
    E = expm(M * dt)
    return E[:n, :n], E[:n, n:]


def mincond(G):
    """Escalonamento do slide ([ub, D] = mu(H, ones(2n,2), 'C')): devolve gamma*, L, R (vetores)."""
    n = G.shape[0]
    Ginv = np.linalg.inv(G)

    def ub(z):
        d1, d2 = np.exp(z[:n]), np.exp(z[n:])
        top = np.diag(d1) @ Ginv @ np.diag(1 / d2)
        bot = np.diag(d2) @ G @ np.diag(1 / d1)
        return max(np.linalg.norm(top, 2), np.linalg.norm(bot, 2))

    best = min((minimize(ub, np.random.default_rng(s).normal(size=2 * n), method="Nelder-Mead",
                         options=dict(xatol=1e-12, fatol=1e-14, maxiter=40000)) for s in range(8)),
               key=lambda r: r.fun)
    Dv = np.exp(best.x)
    Dv = Dv / Dv[-1]
    return best.fun ** 2, Dv[n:], 1.0 / Dv[:n]
