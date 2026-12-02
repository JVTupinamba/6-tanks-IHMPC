# IHMPC (Rawlings & Muske, 1993) para os 6 tanques esféricos, configuração de Johansson
# Versão enxuta: modelo linear FIXO (A e B calculadas uma vez no estado estacionário de referência),
# alvo pelo ganho estático G(0) e custo avaliado pelo somatório do slide, minimizado com scipy.optimize.minimize.
# Estados medidos (sem filtro). Planta simulada pelo modelo não linear.
# Unidades: h [cm], q [cm^3/s], k [cm^2.5/s], t [s]

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.linalg import expm, solve_discrete_lyapunov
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


# ---------------------------------------------------------------- planta (modelo não linear)
def edos(t, h, q):
    q1, q2 = q
    A = np.pi * h * (D - h)
    qout = k * np.sqrt(h)
    qin = np.array([alpha1 * q1, alpha2 * q2,
                    qout[0] + (1 - alpha2) * q2, qout[1] + (1 - alpha1) * q1,
                    qout[2], qout[3]])
    return (qin - qout) / A


# ---------------------------------------------------------------- estado estacionário (só para a referência)
def steady_state(q, alpha, k):
    """h_i = (Q_i / k_i)², com Q_i a vazão que atravessa cada tanque no estacionário."""
    a1, a2 = alpha
    q1, q2 = q
    Q = np.array([a1 * q1,
                  a2 * q2,
                  a1 * q1 + (1 - a2) * q2,
                  a2 * q2 + (1 - a1) * q1,
                  a1 * q1 + (1 - a2) * q2,
                  a2 * q2 + (1 - a1) * q1])
    return (Q / k) ** 2


# ---------------------------------------------------------------- linearização (válida só em estado estacionário)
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


# ---------------------------------------------------------------- discretização (ZOH exato)
def zoh(A, B, dt):
    n, nu = B.shape
    Maug = np.zeros((n + nu, n + nu))
    Maug[:n, :n], Maug[:n, n:] = A, B
    E = expm(Maug * dt)
    return E[:n, :n], E[:n, n:]


# ---------------------------------------------------------------- custo do slide (somatório)
def custo_somatorio(U, x0, Ad, Bd, P):
    """J_k = sum_{j=1}^{m-1} x'Qx + x'(k+m) P x(k+m) + sum_{j=0}^{m-1} u'Ru  (tudo em desvio do alvo)."""
    Q = C.T @ Qy @ C
    nu = Bd.shape[1]
    u = U.reshape(m, nu)          # u[j] = u(k+j), j = 0..m-1
    x = x0.copy()                 # x = x(k)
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
x_ref = steady_state(u_ref, (alpha1, alpha2), k)         # estado estacionário coerente com u_ref
y_ref = C @ x_ref
assert np.allclose(edos(0, x_ref, u_ref), 0, atol=1e-10), 'x_ref não é estado estacionário de u_ref'

# ---------------------------------------------------------------- modelo linear FIXO (calculado uma vez)
A_ref, B_ref = linearizar(x_ref)
Ad, Bd = zoh(A_ref, B_ref, Ts)
Q = C.T @ Qy @ C
P = solve_discrete_lyapunov(Ad.T, Q)                     # Ad' P Ad - P + Q = 0  (scipy pede Ad.T)

# Ganho estático:  δY_EE = G(0) δU_EE,  G(0) = -C A^{-1} B + D
A_ref_inv_B = np.linalg.solve(A_ref, B_ref)              # A^{-1} B
G0 = -C @ A_ref_inv_B + D_ss
print('G(0) =\n', np.round(G0, 5))

# ---------------------------------------------------------------- malha fechada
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

for kk in range(nk):
    t = kk * Ts
    sp = sp_hist(t)
    if sp != sp_atual:              # novo set-point: só o alvo muda, o modelo é fixo
        dU = np.linalg.solve(G0, np.asarray(sp) - y_ref)  # δU_EE = G(0)^{-1} (y_sp - y_ref)
        dX = -A_ref_inv_B @ dU                            # δX_EE = -A^{-1} B δU_EE
        u_s = u_ref + dU
        x_s = x_ref + dX
        limites = list(zip(np.tile(q_min - u_s, m), np.tile(q_max - u_s, m)))  # bombas, em desvio de u_s
        U_guess = np.zeros(2 * m)
        sp_atual = sp

    dx0 = x - x_s                   # estado medido em desvio em relação ao alvo

    r = minimize(custo_somatorio, U_guess, args=(dx0, Ad, Bd, P),
                 method='L-BFGS-B', bounds=limites)
    du = r.x
    U_guess = np.concatenate([du[2:], du[-2:]])           # warm start: desloca a solução um passo

    u = u_s + du[:2]                # aplica só o primeiro movimento

    sol = solve_ivp(edos, (0, Ts), x, args=(u,), method='RK45', rtol=1e-8, atol=1e-10)
    x = sol.y[:, -1]
    X.append(x.copy()); U.append(u); SP.append(sp)

X, U, SP = np.array(X), np.array(U), np.array(SP)
print('x final       =', np.round(X[-1], 3))
print('alvo (linear) =', np.round(x_s, 3))
print('u final       =', np.round(U[-1], 2), '| u_s (linear) =', np.round(u_s, 2))
print('offset em (h3, h4) =', np.round(C @ X[-1] - np.asarray(SP[-1]), 4), 'cm')

# ---------------------------------------------------------------- gráficos
tt = np.arange(nk + 1) * Ts
fig, ax = plt.subplots(2, 2, figsize=(10, 6), sharex=True)
for r_, i in enumerate((2, 3)):
    ax[0, r_].plot(tt, X[:, i], label=f'$h_{i + 1}$')
    ax[0, r_].step(tt[:-1], SP[:, r_], 'k--', where='post', label='set-point')
    ax[0, r_].set_ylabel('h [cm]'); ax[0, r_].legend(); ax[0, r_].grid(alpha=.3)
    ax[1, r_].step(tt[:-1], U[:, r_], where='post')
    ax[1, r_].set_ylabel(f'$q_{r_ + 1}$ [cm³/s]'); ax[1, r_].set_xlabel('t [s]'); ax[1, r_].grid(alpha=.3)
fig.tight_layout()
plt.show()
