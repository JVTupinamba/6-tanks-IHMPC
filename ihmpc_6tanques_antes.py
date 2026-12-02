# IHMPC (Rawlings & Muske, 1993) para os 6 tanques esféricos, configuração de Johansson
# Estados medidos (sem filtro). Modelo linear obtido no alvo (x_s, u_s), recalculado a cada mudança de set-point.
# Unidades: h [cm], q [cm^3/s], k [cm^2.5/s], t [s]

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.linalg import expm, solve_discrete_lyapunov
from qpsolvers import solve_qp
from scipy.optimize import minimize

from seis_tanques import steady_state

# ---------------------------------------------------------------- parâmetros
D = 25.0
K = np.array([33.1, 33.1, 33.1, 33.1, 33.1, 33.1])
alpha1, alpha2 = 0.3, 0.4
q_min, q_max = 0.0, 379.0
Ts = 5.0                     # período de amostragem [s]
m = 20                       # horizonte de controle (entradas livres)
Qy = np.diag([1.0, 1.0])     # peso nas saídas (h3, h4)
R = np.diag([1e-3, 1e-3])    # peso nas entradas (desvio em relação a u_s)
C = np.zeros((2, 6)); C[0, 2] = 1.0; C[1, 3] = 1.0


# ---------------------------------------------------------------- planta (modelo não linear)
def edos(t, h, q):
    q1, q2 = q
    A = np.pi * h * (D - h)
    qout = k * np.sqrt(h)
    qin = np.array([alpha1 * q1, alpha2 * q2,
                    qout[0] + (1 - alpha2) * q2, qout[1] + (1 - alpha1) * q1,
                    qout[2], qout[3]])
    return (qin - qout) / A


# ---------------------------------------------------------------- Estado Estacionário
def steady_state(q, alpha, k):
    """
    No estado estacionário, a vazão de saída de cada tanque é igual a de entrada:
        Q1 = α1 q1,  Q2 = α2 q2
        Q3 = Q5 = α1 q1 + (1-α2) q2
        Q4 = Q6 = α2 q2 + (1-α1) q1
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
    h_ee = (Q / k) ** 2
    return h_ee
# ---------------------------------------------------------------- 1. alvo (analítico)
def alvo(sp):
    """Dado sp = (h3, h4), resolve M(α) u_s = (Q3, Q4) e devolve (x_s, u_s)."""
    Q3, Q4 = k[2] * np.sqrt(sp[0]), k[3] * np.sqrt(sp[1])
    M = np.array([[alpha1, 1 - alpha2],
                  [1 - alpha1, alpha2]])          # det M = α1 + α2 - 1
    u_s = np.linalg.solve(M, [Q3, Q4])
    Q = np.array([alpha1 * u_s[0], alpha2 * u_s[1], Q3, Q4, Q3, Q4])
    x_s = (Q / k) ** 2
    if np.any(u_s < q_min) or np.any(u_s > q_max) or np.any(x_s >= D):
        raise ValueError(f'Set-point inalcançável: u_s = {u_s}, x_s = {x_s}')
    return x_s, u_s


# ---------------------------------------------------------------- 2. linearização no alvo (estacionário)
def linearizar(x_s):
    A_t = np.pi * x_s * (D - x_s)
    k = 2.0 * np.sqrt(x_s) / K
    tau = A_t * k
    A = np.diag(-1.0 / tau)
    for i, j in {2: 0, 3: 1, 4: 2, 5: 3}.items():
        A[i, j] = k[i] / (k[j] * tau[i])
    B = np.zeros((6, 2))
    B[0, 0] = alpha1 / A_t[0]
    B[1, 1] = alpha2 / A_t[1]
    B[2, 1] = (1 - alpha2) / A_t[2]
    B[3, 0] = (1 - alpha1) / A_t[3]
    return A, B


# ---------------------------------------------------------------- 3. discretização (ZOH exato)
def zoh(A, B, dt):
    n, nu = B.shape
    Maug = np.zeros((n + nu, n + nu))
    Maug[:n, :n], Maug[:n, n:] = A, B
    E = expm(Maug * dt)
    return E[:n, :n], E[:n, n:]


# ---------------------------------------------------------------- 4 e 5. custo terminal e QP condensado
def montar_ihmpc(Ad, Bd):
    n, nu = Bd.shape
    Q = C.T @ Qy @ C                              # Peso para as saídas Qy e matriz C
    P = solve_discrete_lyapunov(Ad.T, Q)          # Ad' P Ad - P + Q = 0  (scipy pede Ad.T)

    # X = Phi*x(atual) + Gamma*U
    Phi = np.vstack([np.linalg.matrix_power(Ad, j) for j in range(1, m + 1)])

    Gam = np.zeros((m * n, m * nu))
    for j in range(1, m + 1):                     # x(k+j) = A^(j)*x(k) + sum(horizonte){ Ad^(j-1-i) Bd u(k+i)}
        for i in range(j):
            Gam[(j - 1) * n:j * n, i * nu:(i + 1) * nu] = np.linalg.matrix_power(Ad, j - 1 - i) @ Bd

    # Daqui pra baixo é deixar no formato {(1/2)U.T*H*U + f.T*U}
    Qbar = np.kron(np.eye(m), Q); Qbar[-n:, -n:] = P   # pesos de x(1)..x(m-1) e P em x(m)
    Rbar = np.kron(np.eye(m), R)
    H = 2 * (Gam.T @ Qbar @ Gam + Rbar)
    # H = 0.5 * (H + H.T)
    F = 2 * Gam.T @ Qbar @ Phi                    # f = F x0
    return H, F

def custo_somatorio(U, x0, Ad, Bd, P):
    """J_k do slide: sum_{j=1}^{m-1} x'Qx + x'(k+m) P x(k+m) + sum_{j=0}^{m-1} u'Ru."""
    Q = C.T @ Qy @ C
    nu = Bd.shape[1]
    u = U.reshape(m, nu)          # u[j] = u(k+j), j = 0..m-1
    x = x0.copy()                 # x = x(k)  (desvio em relação ao alvo)
    J = 0.0
    for j in range(m):
        J += u[j] @ R @ u[j]                  # u'(k+j) R u(k+j),        j = 0..m-1
        x = Ad @ x + Bd @ u[j]                # x(k+j+1) pelo modelo
        if j + 1 < m:
            J += x @ Q @ x                    # x'(k+j) Q x(k+j),        j = 1..m-1
        else:
            J += x @ P @ x                    # x'(k+m) P x(k+m)  (cauda infinita)
    return J

# ---------------------------------------------------------------- 6. malha fechada
t_final = 1500.0
nk = int(t_final / Ts)
sp_hist = lambda t: (12.494, 18.664) if t < 100 else (14.0, 17.0)

x = np.array([1.3883, 2.468, 12.494, 18.664, 12.494, 18.664])   # parte do estado estacionário de q = (130, 130)
X, U, SP = [x.copy()], [], []
sp_atual = None

#Matriz A
A_ref = np.zeros((6, 6)) # matriz A no estado de referencia
A_t = np.pi * x * (D - x) # área superficial do tanque na altura x
# Diagonal: cada tanque esvazia pela própria válvula, ∂f_i/∂h_i = -1/τ_i
A_ref[0, 0] = -1 / (A_t * K)[0]
A_ref[1, 1] = -1 / (A_t * K)[1]
A_ref[2, 2] = -1 / (A_t * K)[2]
A_ref[3, 3] = -1 / (A_t * K)[3]
A_ref[4, 4] = -1 / (A_t * K)[4]
A_ref[5, 5] = -1 / (A_t * K)[5]
# Abaixo da diagonal: cada tanque recebe a descarga do tanque de cima, ∂f_i/∂h_j = K_i / (K_j τ_i)
A_ref[2, 0] = K[2] / (K[0] * (A_t * K)[2])   # TK1 -> TK3
A_ref[3, 1] = K[3] / (K[1] * (A_t * K)[3])   # TK2 -> TK4
A_ref[4, 2] = K[4] / (K[2] * (A_t * K)[4])   # TK3 -> TK5
A_ref[5, 3] = K[5] / (K[3] * (A_t * K)[5])   # TK4 -> TK6

#Matriz B
B_ref = np.zeros((6, 2))
B_ref[0, 0] = alpha1 * K[0] / (A_t * K)[0]
B_ref[1, 1] = alpha2 * K[1] / (A_t * K)[1]
B_ref[2, 1] = (1 - alpha2) * K[2] / (A_t * K)[2]
B_ref[3, 0] = (1 - alpha1) * K[3] / (A_t * K)[3]

x_ref = np.array([1.3883, 2.468, 12.494, 18.664, 12.494, 18.664])
u_ref = np.array([130.0, 130.0])
# x_ref = steady_state(u_ref,alpha,K)
A_ref, B_ref = linearizar(x_ref)                  # fixas, calculadas uma vez
D_ref = np.zeros((2, 2))

for kk in range(nk):
    t = kk * Ts
    sp = sp_hist(t)
    if sp != sp_atual:                            # novo set-point: novo alvo e novo modelo
        #Aqui há opções:
            #1: usar matrizes A e B calculadas em algum estado de referência (deve ser estacionário ou...)
        Ad, Bd = zoh(A_ref, B_ref, Ts)
                             # Y_EE = G(0)*U_EE ; G(0) = [-CA^(-1)B + D]
        A_ref_inv = np.linalg.inv(A_ref)
        G0 = -C @ A_ref_inv @ B_ref + D_ref
        u_s = u_ref + np.linalg.solve(G0, np.asarray(sp) - C @ x_ref)
        x_s = x_ref - A_ref_inv @ B_ref @ (u_s - u_ref)

            #2: A e B fora de EE seria necessário fazer cada estado como um desvio do anterior
        # x_s, u_s = alvo(sp)
        # Ad, Bd = zoh(*linearizar(x_s), Ts)

        Q = C.T @ Qy @ C  # Peso para as saídas Qy e matriz C
        P = solve_discrete_lyapunov(Ad.T, Q)  # Ad' P Ad - P + Q = 0  (scipy pede Ad.T)
        H, F = montar_ihmpc(Ad, Bd)
        lb = np.tile(q_min - u_s, m)
        ub = np.tile(q_max - u_s, m)
        sp_atual = sp

    dx0 = x - x_s

    # du = solve_qp(H, F @ dx0, lb=lb, ub=ub, solver='quadprog')
    r = minimize(custo_somatorio, np.zeros(2 * m), args=(x, Ad, Bd, P),
                 method='L-BFGS-B', bounds=list(zip(lb, ub)))
    du = r.x

    u = u_s + du[:2]                              # aplica só o primeiro movimento

    sol = solve_ivp(edos, (0, Ts), x, args=(u,), method='RK45', rtol=1e-8, atol=1e-10)
    x = sol.y[:, -1]
    X.append(x.copy()); U.append(u); SP.append(sp)

X, U, SP = np.array(X), np.array(U), np.array(SP)
print('x final =', np.round(X[-1], 3), '| alvo =', np.round(x_s, 3))
print('u final =', np.round(U[-1], 2), '| u_s =', np.round(u_s, 2))

# ---------------------------------------------------------------- gráficos
tt = np.arange(nk + 1) * Ts
fig, ax = plt.subplots(2, 2, figsize=(10, 6), sharex=True)
for r, i in enumerate((2, 3)):
    ax[0, r].plot(tt, X[:, i], label=f'$h_{i + 1}$')
    ax[0, r].step(tt[:-1], SP[:, r], 'k--', where='post', label='set-point')
    ax[0, r].set_ylabel('h [cm]'); ax[0, r].legend(); ax[0, r].grid(alpha=.3)
    ax[1, r].step(tt[:-1], U[:, r], where='post')
    ax[1, r].set_ylabel(f'$q_{r + 1}$ [cm³/s]'); ax[1, r].set_xlabel('t [s]'); ax[1, r].grid(alpha=.3)
fig.tight_layout()
plt.show()
