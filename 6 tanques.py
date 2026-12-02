# Simulação dos 6 tanques esféricos (configuração de Johansson) com scipy
# Integra de t0 até tf a partir de uma condição inicial, com entradas constantes.
# Unidades: h [cm], q [cm^3/s], k [cm^2.5/s], t [s]

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# Parâmetros
D = 25.0                                              # diâmetro das esferas [cm]
k = np.array([33.1, 33.1, 33.1, 33.1, 33.1, 33.1])    # coeficientes das válvulas [cm^2.5/s]
alpha1, alpha2 = 0.3, 0.5                             # frações das bombas para TK1 e TK2
q1, q2 = 118.0, 118.0                                 # vazões das bombas [cm^3/s]


def edos(t, h):
    """Lado direito do sistema: dh/dt = (q_in - k sqrt(h)) / A(h)."""
    A = np.pi * h * (D - h)               # área da seção de cada esfera [cm^2]
    qout = k * np.sqrt(h)                 # vazão de saída de cada tanque [cm^3/s]

    qin = np.array([
        alpha1 * q1,                      # TK1
        alpha2 * q2,                      # TK2
        qout[0] + (1 - alpha2) * q2,      # TK3
        qout[1] + (1 - alpha1) * q1,      # TK4
        qout[2],                          # TK5
        qout[3],                          # TK6
    ])
    return (qin - qout) / A


# Eventos: para a integração se algum tanque transbordar ou esvaziar (o modelo é singular em h = 0 e h = D)
def transbordou(t, h):
    return np.max(h) - (D - 1e-3)


def esvaziou(t, h):
    return np.min(h) - 1e-3


transbordou.terminal = True
esvaziou.terminal = True

# Tempo de simulação e condição inicial
t0, tf = 0.0, 300.0
h0 = np.array([5.0, 5.0, 5.0, 5.0, 5.0, 5.0])*2        # [cm]
t_eval = np.linspace(t0, tf, 1000)

sol = solve_ivp(edos, (t0, tf), h0, method='RK45', t_eval=t_eval,
                events=(transbordou, esvaziou), rtol=1e-6, atol=1e-8)

print(sol.message)
if sol.status == 1:
    for nome, te, ye in zip(('transbordo', 'esvaziamento'), sol.t_events, sol.y_events):
        if te.size:
            print(f'Integração interrompida por {nome} em t = {te[0]:.1f} s: h = {np.round(ye[0], 2)} cm')
else:
    print('h(tf) =', np.round(sol.y[:, -1], 3), 'cm')

# Gráficos
fig, ax = plt.subplots(3, 2, figsize=(10, 8), sharex=True)
for i in range(6):
    a = ax[i // 2, i % 2]
    a.plot(sol.t, sol.y[i], color='brown')
    a.axhline(D, color='k', ls='--', lw=0.8)
    a.set_title(f'TK{i + 1}')
    a.set_ylabel('h [cm]')
    a.grid(alpha=0.3)
ax[2, 0].set_xlabel('t [s]')
ax[2, 1].set_xlabel('t [s]')
fig.tight_layout()
plt.show()


# Linearizando em torno de um EE
h0 = np.array([5.0, 5.0, 5.0, 5.0, 5.0, 5.0])*2    # [cm]

A_t = np.pi * h0 * (D - h0)
K = 2.0 * np.sqrt(h0) / k

#Matriz A
A = np.zeros((6, 6))
# Diagonal: cada tanque esvazia pela própria válvula, ∂f_i/∂h_i = -1/τ_i
A[0, 0] = -1 / (A_t * K)[0]
A[1, 1] = -1 / (A_t * K)[1]
A[2, 2] = -1 / (A_t * K)[2]
A[3, 3] = -1 / (A_t * K)[3]
A[4, 4] = -1 / (A_t * K)[4]
A[5, 5] = -1 / (A_t * K)[5]
# Abaixo da diagonal: cada tanque recebe a descarga do tanque de cima, ∂f_i/∂h_j = K_i / (K_j τ_i)
A[2, 0] = K[2] / (K[0] * (A_t * K)[2])   # TK1 -> TK3
A[3, 1] = K[3] / (K[1] * (A_t * K)[3])   # TK2 -> TK4
A[4, 2] = K[4] / (K[2] * (A_t * K)[4])   # TK3 -> TK5
A[5, 3] = K[5] / (K[3] * (A_t * K)[5])   # TK4 -> TK6

#Matriz B
B = np.zeros((6, 2))
B[0, 0] = alpha1 * K[0] / (A_t * K)[0]
B[1, 1] = alpha2 * K[1] / (A_t * K)[1]
B[2, 1] = (1 - alpha2) * K[2] / (A_t * K)[2]
B[3, 0] = (1 - alpha1) * K[3] / (A_t * K)[3]

print(A,B,sep = "\n")