"""Gráficos de um log do rodar_controle.py.   Uso: python plotar_log.py [arquivo.csv]"""
import sys

import numpy as np
import matplotlib.pyplot as plt

import config as cfg

arq = sys.argv[1] if len(sys.argv) > 1 else cfg.ARQUIVO_LOG
dados = np.genfromtxt(arq, delimiter=";", names=True, dtype=None, encoding="utf-8")
t = dados["t"].astype(float)
auto = np.array([m == "auto" for m in dados["modo"]])
t_auto = t[auto][0] if auto.any() else None

fig, ax = plt.subplots(4, 2, figsize=(12, 11), sharex=True)
for c, i in enumerate((3, 4)):
    a = ax[0, c]
    a.plot(t, dados[f"h{i}"], ".", ms=2, color="0.6", label="medido")
    a.plot(t, dados[f"hhat{i}"], label="estimado (EKF)")
    a.step(t, dados[f"sp_h{i}"], "k--", where="post", label="set-point")
    a.set_title(f"$h_{i}$ (controlado)"); a.set_ylabel("cm")
ax[0, 0].legend(fontsize=8)
for c, (i, j) in enumerate(((1, 5), (2, 6))):
    a = ax[1, c]
    a.plot(t, dados[f"h{i}"], label=f"$h_{i}$ (topo)"); a.plot(t, dados[f"h{j}"], label=f"$h_{j}$ (base)")
    a.axhline(cfg.H_ALARME_ALTO, color="r", lw=.8, ls=":"); a.set_ylabel("cm"); a.legend(fontsize=8)
for c in range(2):
    a = ax[2, c]
    a.step(t, dados[f"q{c+1}_cmd"], where="post", label="comando")
    a.plot(t, dados[f"q{c+1}_med"], ".", ms=2, color="0.5", label="medido")
    a.step(t, dados[f"q{c+1}_s"], "k--", where="post", lw=.8, label="alvo $u_s$")
    a.set_ylabel(f"$q_{c+1}$ [cm³/s]"); a.legend(fontsize=8)
nomes_est = [n[4:] for n in dados.dtype.names if n.startswith("est_")]
for c, grupo in enumerate((nomes_est[0::2], nomes_est[1::2])):
    a = ax[3, c]
    for nome in grupo:
        a.plot(t, dados[f"est_{nome}"], label=nome)
    a.set_xlabel("t [s]"); a.legend(fontsize=8)
    a.set_title("parâmetros estimados pelo EKF", fontsize=9)
for a in ax.ravel():
    a.grid(alpha=.3)
    if t_auto is not None:
        a.axvline(t_auto, color="g", lw=.8, ls="--")
plt.tight_layout()
plt.savefig(arq.replace(".csv", ".png"), dpi=110)
plt.show()
