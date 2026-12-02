"""
IHMPC (Rawlings e Muske, 1993) com modelo linear fixo, e EKF para estados e parâmetros.

- EKF (classe EKF): estado aumentado z = [h1..h6, parâmetros escolhidos em EKF_PARAMETROS].
  Previsão com o modelo NÃO linear (solve_ivp) e covariância pelo Jacobiano (diferenças centrais) e expm.
  Correção com os níveis listados em EKF_MEDIDAS.  (Seção 13 do notebook.)
- Alvo: estacionário do modelo não linear com os parâmetros estimados (forma fechada; com limites se o
  set-point for inalcançável).
- IHMPC: modelo linear fixo no estacionário de U_REF, discretizado por ZOH; pesos pelo escalonamento ótimo
  (mincond): Q_y = diag(L^2), R_u = rho diag(1/R^2); custo terminal P pela equação de Lyapunov;
  QP condensado minimizado por L-BFGS-B com gradiente analítico.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm, solve_discrete_lyapunov
from scipy.optimize import minimize

import config as cfg
from modelo import (estacionario, linearizar, zoh, mincond, C_SAIDA, edos_theta, alvo_theta,
                    NOMES_THETA, THETA_NOMINAL)


# =============================================================================================
class EKF:
    def __init__(self, x0, alpha=(cfg.ALPHA1, cfg.ALPHA2), k=cfg.K_VALV):
        self.alpha, self.k = alpha, k
        self.idx = [NOMES_THETA.index(p) for p in cfg.EKF_PARAMETROS]       # parâmetros estimados
        self.npar = len(self.idx)
        self.nz = 6 + self.npar
        self.med = list(cfg.EKF_MEDIDAS)
        self.Cz = np.zeros((len(self.med), self.nz))
        for r, i in enumerate(self.med):
            self.Cz[r, i] = 1.0
        tipo = lambda nome: "f_k" if nome.startswith("f_k") else ("f_b" if nome.startswith("f_b") else "delta")
        self.Qw = np.diag([cfg.EKF_Q_H] * 6 + [cfg.EKF_Q_THETA[tipo(p)] for p in cfg.EKF_PARAMETROS])
        self.Rv = cfg.EKF_R * np.eye(len(self.med))
        self.z = np.concatenate([x0, THETA_NOMINAL[self.idx]])
        self.P = np.diag([cfg.EKF_P0_H] * 6 + [cfg.EKF_P0_THETA[tipo(p)] for p in cfg.EKF_PARAMETROS])

    def theta_completo(self, z=None):
        z = self.z if z is None else z
        th = THETA_NOMINAL.copy()
        th[self.idx] = z[6:]
        return th

    def f_aug(self, z, q):
        dh = edos_theta(z[:6], q, self.alpha, self.k, cfg.D, self.theta_completo(z))
        return np.concatenate([dh, np.zeros(self.npar)])        # d(theta)/dt = 0

    def jacobiano(self, z, q, eps=1e-6):
        J = np.zeros((self.nz, self.nz))
        for j in range(self.nz):
            dz = np.zeros(self.nz); dz[j] = eps * max(1.0, abs(z[j]))
            J[:, j] = (self.f_aug(z + dz, q) - self.f_aug(z - dz, q)) / (2 * dz[j])
        return J

    def observabilidade(self, q):
        Phi = expm(self.jacobiano(self.z, q) * cfg.TS)
        O = np.vstack([self.Cz @ np.linalg.matrix_power(Phi, i) for i in range(self.nz)])
        return np.linalg.matrix_rank(O, tol=1e-9), self.nz

    def passo(self, y_todos, q_ant):
        """Previsão de t-Ts a t com a entrada q_ant (constante), depois correção com a medida."""
        Phi = expm(self.jacobiano(self.z, q_ant) * cfg.TS)
        self.z = solve_ivp(lambda t, z: self.f_aug(z, q_ant), (0, cfg.TS), self.z, method="LSODA",
                           rtol=1e-8, atol=1e-10).y[:, -1]
        self.P = Phi @ self.P @ Phi.T + self.Qw
        y = np.asarray(y_todos)[self.med]
        S = self.Cz @ self.P @ self.Cz.T + self.Rv
        K = np.linalg.solve(S, self.Cz @ self.P).T
        self.z = self.z + K @ (y - self.Cz @ self.z)
        self.P = (np.eye(self.nz) - K @ self.Cz) @ self.P
        self.P = 0.5 * (self.P + self.P.T)
        self.z[:6] = np.clip(self.z[:6], 1e-3, cfg.D)
        return self.z[:6].copy(), self.theta_completo()


# =============================================================================================
class IHMPC:
    def __init__(self, u_min, u_max, alpha=(cfg.ALPHA1, cfg.ALPHA2), k=cfg.K_VALV, u_ref=cfg.U_REF):
        self.alpha, self.k = alpha, k
        self.u_ref = np.asarray(u_ref, float)
        self.x_ref = estacionario(self.u_ref, alpha, k)
        self.y_ref = C_SAIDA @ self.x_ref
        self.u_min, self.u_max = np.asarray(u_min, float), np.asarray(u_max, float)
        self.m, self.n, self.nu = cfg.M_HORIZONTE, 6, 2

        # ---- modelo linear fixo ------------------------------------------------------------
        self.A, self.B = linearizar(self.x_ref, alpha, k, cfg.D)
        self.Ad, self.Bu = zoh(self.A, self.B, cfg.TS)
        self.G0 = -C_SAIDA @ np.linalg.solve(self.A, self.B)
        if abs(np.linalg.det(self.G0)) < 1e-6 * np.abs(self.G0).max() ** 2:
            raise ValueError("G(0) quase singular: alpha1 + alpha2 muito perto de 1")

        # ---- pesos pelo escalonamento ótimo ------------------------------------------------
        self.gamma_star, self.Lvec, self.Rvec = mincond(self.G0)
        self.Qy = np.diag(self.Lvec ** 2)
        self.Ru = cfg.RHO * np.diag(1.0 / self.Rvec ** 2)
        Q = C_SAIDA.T @ self.Qy @ C_SAIDA
        self.P = solve_discrete_lyapunov(self.Ad.T, Q)

        # ---- QP condensado: J = 1/2 U'HU + (F x0)'U -----------------------------------------
        n, nu, m = self.n, self.nu, self.m
        Phi = np.vstack([np.linalg.matrix_power(self.Ad, j) for j in range(1, m + 1)])
        Gam = np.zeros((m * n, m * nu))
        for j in range(1, m + 1):
            for i in range(j):
                Gam[(j - 1) * n:j * n, i * nu:(i + 1) * nu] = np.linalg.matrix_power(self.Ad, j - 1 - i) @ self.Bu
        Qbar = np.kron(np.eye(m), Q); Qbar[-n:, -n:] = self.P
        self.H = 2 * (Gam.T @ Qbar @ Gam + np.kron(np.eye(m), self.Ru))
        self.H = 0.5 * (self.H + self.H.T)
        self.F = 2 * Gam.T @ Qbar @ Phi
        self.U_guess = np.zeros(m * nu)

    def alvo(self, sp, theta):
        return alvo_theta(sp, self.alpha, self.k, theta, self.u_min, self.u_max)

    def controle(self, x_hat, theta_hat, sp, u_ant):
        x_s, u_s, alcancavel = self.alvo(sp, theta_hat)
        x0 = x_hat - x_s
        f = self.F @ x0
        lb = np.tile(self.u_min - u_s, self.m)
        ub = np.tile(self.u_max - u_s, self.m)
        # limite de variação só no primeiro movimento (proteção das bombas)
        lb[:2] = np.maximum(lb[:2], u_ant - cfg.DU_MAX - u_s)
        ub[:2] = np.minimum(ub[:2], u_ant + cfg.DU_MAX - u_s)
        lb[:2] = np.minimum(lb[:2], ub[:2])
        guess = np.clip(self.U_guess, lb, ub)
        r = minimize(lambda U: 0.5 * U @ self.H @ U + f @ U, guess, jac=lambda U: self.H @ U + f,
                     method="L-BFGS-B", bounds=list(zip(lb, ub)),
                     options=dict(maxiter=500, ftol=1e-12, gtol=1e-8))
        U = r.x
        self.U_guess = np.concatenate([U[2:], U[-2:]])
        u = np.clip(u_s + U[:2], self.u_min, self.u_max)
        info = dict(x_s=x_s, u_s=u_s, alcancavel=alcancavel, otimo=bool(r.success), nit=r.nit,
                    J=float(0.5 * U @ self.H @ U + f @ U))
        return u, info
