"""
Ensaios de identificação na planta (ou na simulada), antes de ligar o controle.

Uso:
  python identificacao.py monitor
        mostra níveis [cm] e vazões [cm3/s] convertidos, a cada 2 s. Não escreve nada.

  python identificacao.py curva_bomba P1 0 10 20 30 40
        aplica cada comando à bomba P1 (as outras a zero) por T_PATAMAR s e registra a vazão medida.
        Imprime a linha CAL_BOMBA["P1"] para colar em config.py. Uma esfera só escoa ~165 cm3/s com a válvula
        toda aberta: acima disso o tanque enche. Se o nível passar de H_ALARME_ALTO, o ensaio para sozinho.

  python identificacao.py patamar q1 q2 [duracao_s]
        mantém as bombas virtuais em (q1, q2) com os alfas de config.py, grava patamar.csv e, no fim,
        estima k_i = Q_i / sqrt(h_i) com as vazões MEDIDAS e a média dos últimos 25 % do ensaio.
        Rode até os níveis estabilizarem (10 a 20 min). Imprime a linha K_VALV para colar em config.py.

Ctrl+C em qualquer modo: bombas a zero.
"""
import csv
import sys
import time

import numpy as np

import config as cfg
from io_planta import Conversor, abrir_planta, TANQUES, BOMBAS

T_PATAMAR = 20.0          # [s] por ponto da curva da bomba (a vazão responde em segundos; o nível sobe rápido)
DT = 2.0                  # [s] período de leitura


def esperar(planta, dt, t_ini, k):
    planta.avancar(dt)
    if cfg.MODO == "opc" or cfg.TEMPO_REAL:
        time.sleep(max(0.0, t_ini + (k + 1) * dt / cfg.FATOR_TEMPO - time.monotonic()))


def monitor(planta, conv):
    t_ini = time.monotonic()
    k = 0
    while True:
        b = planta.ler()
        h = conv.niveis_cm(b); v = conv.vazoes_cm3s(b)
        print(time.strftime("%H:%M:%S"), "h =", np.round(h, 2), "| F =", {p: round(v[p], 1) for p in BOMBAS},
              "| alpha medido =", np.round(conv.alpha_medido(v), 3))
        esperar(planta, DT, t_ini, k); k += 1


def curva_bomba(planta, conv, bomba, comandos):
    pts = []
    t_ini = time.monotonic(); k = 0
    for c in comandos:
        cmd = {p: 0.0 for p in BOMBAS}; cmd[bomba] = c
        planta.escrever(cmd)
        leituras, alto = [], False
        for _ in range(int(T_PATAMAR / DT)):
            b = planta.ler()
            h = conv.niveis_cm(b)
            leituras.append(conv.vazoes_cm3s(b)[bomba])
            if np.any(h >= cfg.H_ALARME_ALTO):
                alto = True
                break
            esperar(planta, DT, t_ini, k); k += 1
        q = float(np.mean(leituras[len(leituras) // 2:]))
        if alto:
            print(f"nível alto com comando {c}: bomba zerada; ensaio encerrado com os pontos anteriores")
            planta.escrever({p: 0.0 for p in BOMBAS})
            break
        pts.append((q, c))
        print(f"{bomba}: comando {c:6.1f} -> vazão {q:7.2f} cm3/s")
    pts.sort()
    print(f'\nCAL_BOMBA["{bomba}"] = ({[round(float(q), 2) for q, _ in pts]}, {[float(c) for _, c in pts]})')


def patamar(planta, conv, q, duracao):
    planta.escrever(conv.comando(conv.virtual_para_fisicas(q)))
    regs = []
    t_ini = time.monotonic()
    with open("patamar.csv", "w", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["t"] + TANQUES + BOMBAS)
        for k in range(int(duracao / DT)):
            b = planta.ler()
            h = conv.niveis_cm(b); v = conv.vazoes_cm3s(b)
            if np.any(h >= cfg.H_ALARME_ALTO):
                raise RuntimeError(f"nível alto {np.round(h, 2)}")
            regs.append((h, v))
            w.writerow([k * DT, *np.round(h, 3), *[round(v[p], 3) for p in BOMBAS]])
            if k % 30 == 0:
                print(f"t={k*DT:6.0f}s h={np.round(h, 2)}")
            esperar(planta, DT, t_ini, k)
    fim = regs[int(0.75 * len(regs)):]
    h = np.mean([r[0] for r in fim], axis=0)
    F = {p: np.mean([r[1][p] for r in fim]) for p in BOMBAS}
    Q = np.array([F["P1"], F["P2"], F["P1"] + F["PB"], F["P2"] + F["PA"], F["P1"] + F["PB"], F["P2"] + F["PA"]])
    k_est = Q / np.sqrt(np.maximum(h, 1e-3))
    print("\nníveis médios [cm]   =", np.round(h, 3))
    print("vazões por tanque    =", np.round(Q, 2))
    print("deriva no fim [cm]   =", np.round(regs[-1][0] - fim[0][0], 3), " (deve ser ~0: estacionário)")
    print(f"\nK_VALV = np.array({[round(float(x), 2) for x in k_est]})")
    print("Atenção: tanques com nível < ~4 cm podem estar fora da faixa útil do sensor; não confie no k deles.")


def main():
    if len(sys.argv) < 2:
        print(__doc__); return
    conv = Conversor()
    planta = abrir_planta()
    try:
        modo = sys.argv[1]
        if modo == "monitor":
            monitor(planta, conv)
        elif modo == "curva_bomba":
            curva_bomba(planta, conv, sys.argv[2], [float(x) for x in sys.argv[3:]])
        elif modo == "patamar":
            q = np.array([float(sys.argv[2]), float(sys.argv[3])])
            dur = float(sys.argv[4]) if len(sys.argv) > 4 else 1200.0
            patamar(planta, conv, q, dur)
        else:
            print(__doc__)
    except (KeyboardInterrupt, RuntimeError) as e:
        print("\n***", e, "-> bombas a zero ***")
    finally:
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception:
            print("!!! não foi possível zerar as bombas: DESLIGUE NO PAINEL !!!")
        planta.fechar()


if __name__ == "__main__":
    main()
