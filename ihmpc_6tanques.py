# IHMPC (Rawlings & Muske, 1993) para os 6 tanques esféricos, configuração de Johansson
# Estados medidos (sem filtro). Modelo linear FIXO, obtido no estado estacionário de referência (x_ref, u_ref).
# Alvo (x_s, u_s) calculado pelo ganho estático G(0) do próprio modelo linear.
# Unidades: h [cm], q [cm^3/s], k [cm^2.5/s], t [s]

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.linalg import expm, solve_discrete_lyapunov
from qpsolvers import solve_qp
from scipy.optimize import minimize


# ---------------------------------------------------------------- parâmetros
D = 25.0                                              # diâmetro das esferas [cm]
k = np.array([33.1, 33.1, 33.1, 33.1, 33.1, 33.1])    # coeficientes das válvulas [cm^2.5/s]
alpha1, alpha2 = 0.3, 0.4
q_min, q_max = 0.0, 379.0
Ts = 5.0                     # período de amostragem [s]
m = 20                       # horizonte de controle (entradas livres)
Qy = np.diag([1.0, 1.0])     # peso nas saídas (h3, h4)
R = np.diag([1e-3, 1e-3])    # peso nas entradas (desvio em relação a u_s)
C = np.zeros((2, 6)); C[0, 2] = 1.0; C[1, 3] = 1.0
D_ss = np.zeros((2, 2))      # matriz D do espaço de estados (não confundir com o diâmetro D)

usar_qp = False              # False: minimiza o somatório (L-BFGS-B); True: QP condensado (quadprog)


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


# ---------------------------------------------------------------- 1. alvo exato (analítico) - não usado aqui
def alvo(sp):
    """Dado sp = (h3, h4), resolve M(α) u_s = (Q3, Q4) e devolve (x_s, u_s). Serve só para comparação."""
    Q3, Q4 = k[2] * np.sqrt(sp[0]), k[3] * np.sqrt(sp[1])
    M = np.array([[alpha1, 1 - alpha2],
                  [1 - alpha1, alpha2]])          # det M = α1 + α2 - 1
    u_s = np.linalg.solve(M, [Q3, Q4])
    x_s = steady_state(u_s, (alpha1, alpha2), k)
    if np.any(u_s < q_min) or np.any(u_s > q_max) or np.any(x_s >= D):
        raise ValueError(f'Set-point inalcançável: u_s = {u_s}, x_s = {x_s}')
    return x_s, u_s


# ---------------------------------------------------------------- 2. linearização (válida só em estado estacionário)
def linearizar(x_ee):
    A_t = np.pi * x_ee * (D - x_ee)        # área da seção no nível estacionário [cm^2]
    Kg = 2.0 * np.sqrt(x_ee) / k            # ganho local nível/vazão K_i = 2 sqrt(h_i)/k_i
    tau = A_t * Kg                          # constante de tempo τ_i = A_i K_i [s]
    A = np.diag(-1.0 / tau)                 # ∂f_i/∂h_i = -1/τ_i
    for i, j in {2: 0, 3: 1, 4: 2, 5: 3}.items():
        A[i, j] = Kg[i] / (Kg[j] * tau[i])  # ∂f_i/∂h_j = K_i/(K_j τ_i): tanque j descarrega em i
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
    H = 0.5 * (H + H.T)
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


# ---------------------------------------------------------------- estado de referência (estacionário de u_ref)
u_ref = np.array([130.0, 130.0])                         # = q0: entrada com que a planta começa
x_ref = steady_state(u_ref, (alpha1, alpha2), k)         # estado estacionário COERENTE com u_ref
y_ref = C @ x_ref

# Conferência: x_ref é mesmo estacionário de u_ref?  (dh/dt deve ser ~0)
assert np.allclose(edos(0, x_ref, u_ref), 0, atol=1e-10), 'x_ref não é estado estacionário de u_ref'

# ---------------------------------------------------------------- modelo linear FIXO na referência (calculado uma vez)
A_ref, B_ref = linearizar(x_ref)
Ad, Bd = zoh(A_ref, B_ref, Ts)
Q = C.T @ Qy @ C
P = solve_discrete_lyapunov(Ad.T, Q)                     # Ad' P Ad - P + Q = 0
if usar_qp:
    H, F = montar_ihmpc(Ad, Bd)

# Ganho estático:  δY_EE = G(0) δU_EE,  G(0) = -C A^{-1} B + D
A_ref_inv_B = np.linalg.solve(A_ref, B_ref)              # A^{-1} B
G0 = -C @ A_ref_inv_B + D_ss
print('G(0) =\n', np.round(G0, 5))

# ---------------------------------------------------------------- 6. malha fechada
t_final = 1500.0
nk = int(t_final / Ts)
def sp_hist(t):
    """Set-points de (h3, h4): começa no estacionário de u_ref, degrau em t = 100 s e outro na metade da simulação."""
    if t < 100:
        return tuple(y_ref)
    elif t < t_final / 2:
        return (14.0, 17.0)
    else:
        return (13.0, 18.5)

x = x_ref.copy()                    # a planta começa no estado estacionário de u_ref = q0
X, U, SP = [x.copy()], [], []
sp_atual = None
U_guess = np.zeros(2 * m)           # chute inicial do otimizador (reaproveitado a cada passo)

for kk in range(nk):
    t = kk * Ts
    sp = sp_hist(t)
    if sp != sp_atual:              # novo set-point: só o alvo muda, o modelo é fixo
        dU = np.linalg.solve(G0, np.asarray(sp) - y_ref)  # δU_EE = G(0)^{-1} (y_sp - y_ref)
        dX = -A_ref_inv_B @ dU                            # δX_EE = -A^{-1} B δU_EE
        u_s = u_ref + dU
        x_s = x_ref + dX
        lb = np.tile(q_min - u_s, m)                      # limites das bombas em desvio de u_s
        ub = np.tile(q_max - u_s, m)
        U_guess = np.zeros(2 * m)
        sp_atual = sp

    dx0 = x - x_s                   # estado medido em desvio em relação ao alvo

    if usar_qp:
        du = solve_qp(H, F @ dx0, lb=lb, ub=ub, solver='quadprog')
    else:
        r = minimize(custo_somatorio, U_guess, args=(dx0, Ad, Bd, P),
                     method='L-BFGS-B', bounds=list(zip(lb, ub)))
        du = r.x
        U_guess = np.concatenate([du[2:], du[-2:]])       # warm start: desloca a solução um passo

    u = u_s + du[:2]                # aplica só o primeiro movimento

    sol = solve_ivp(edos, (0, Ts), x, args=(u,), method='RK45', rtol=1e-8, atol=1e-10)
    x = sol.y[:, -1]
    X.append(x.copy()); U.append(u); SP.append(sp)

X, U, SP = np.array(X), np.array(U), np.array(SP)
x_exato, u_exato = alvo(SP[-1])
print('x final       =', np.round(X[-1], 3))
print('alvo (linear) =', np.round(x_s, 3), '| alvo exato =', np.round(x_exato, 3))
print('u final       =', np.round(U[-1], 2), '| u_s (linear) =', np.round(u_s, 2), '| u_s exato =', np.round(u_exato, 2))
print('offset em (h3, h4) =', np.round(C @ X[-1] - np.asarray(SP[-1]), 4), 'cm')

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
