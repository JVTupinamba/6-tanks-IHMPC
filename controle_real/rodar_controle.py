"""
Laço principal: IHMPC + EKF na planta de 6 tanques (simulada ou real, conforme config.MODO).

Sequência:
  1. MANUAL por T_MANUAL s: bombas no comando de U_REF, estimador já rodando (para o automático entrar sem salto).
  2. AUTOMÁTICO até T_FINAL: a cada TS s lê, estima, calcula o controle, escreve.
  3. Fim normal: bombas voltam a U_REF.  Alarme ou Ctrl+C: bombas a ZERO (estado seguro: os tanques só esvaziam).

Set-point: SP_PROGRAMA em config.py, ou, a qualquer momento, escrever "h3 h4" (em cm) no arquivo sp.txt.
Tudo é gravado em ARQUIVO_LOG (CSV), uma linha por amostra.

Uso:  python rodar_controle.py
"""
import csv
import os
import sys
import time

import numpy as np

import config as cfg
from io_planta import Conversor, abrir_planta, TANQUES, BOMBAS
from controlador import IHMPC, EKF
from modelo import NOMES_THETA


def sp_do_programa(t_auto, sp_inicial):
    sp = sp_inicial
    for t0, h3, h4 in cfg.SP_PROGRAMA:
        if t_auto >= t0 and h3 is not None:
            sp = (h3, h4)
    return sp


def sp_do_arquivo(sp_atual):
    try:
        with open(cfg.SP_ARQUIVO) as f:
            v = [float(s.replace(",", ".")) for s in f.read().split()[:2]]
        if len(v) == 2 and 0 < v[0] < cfg.D and 0 < v[1] < cfg.D:
            return tuple(v), True
    except (FileNotFoundError, ValueError):
        pass
    return sp_atual, False


def main():
    conv = Conversor()
    u_min, u_max = conv.limites_virtuais()
    ctrl = IHMPC(u_min, u_max)
    print(f"Modo: {cfg.MODO} | alpha = ({cfg.ALPHA1}, {cfg.ALPHA2}) | U_REF = {cfg.U_REF} | Ts = {cfg.TS} s")
    print(f"x_ref (modelo) = {np.round(ctrl.x_ref, 2)} cm")
    print(f"gamma* = {ctrl.gamma_star:.3f} | L = {np.round(ctrl.Lvec, 4)} | R = {np.round(ctrl.Rvec, 4)}")
    print(f"Q_y = {np.round(np.diag(ctrl.Qy), 4)} | R_u = {np.round(np.diag(ctrl.Ru), 6)} (rho = {cfg.RHO})")
    print(f"limites das bombas virtuais: q1 <= {u_max[0]:.0f}, q2 <= {u_max[1]:.0f} cm3/s")
    if os.path.exists(cfg.SP_ARQUIVO):
        os.remove(cfg.SP_ARQUIVO)

    print(f"EKF: parâmetros estimados = {cfg.EKF_PARAMETROS} | níveis medidos = {[f'TK{i+1}' for i in cfg.EKF_MEDIDAS]}")

    planta = abrir_planta()
    ekf = None
    cab = (["t", "modo", "sp_h3", "sp_h4"] + [f"h{i+1}" for i in range(6)] + [f"hhat{i+1}" for i in range(6)]
           + [f"est_{p}" for p in cfg.EKF_PARAMETROS] + ["q1_med", "q2_med", "q1_cmd", "q2_cmd", "q1_s", "q2_s", "xs_h3", "xs_h4"]
           + [f"F_{p}" for p in BOMBAS] + [f"cmd_{p}" for p in BOMBAS]
           + ["alpha1_med", "alpha2_med", "alcancavel", "otimo", "nit", "t_calc_ms", "evento"])
    flog = open(cfg.ARQUIVO_LOG, "w", newline="")
    log = csv.writer(flog, delimiter=";")
    log.writerow(cab)

    u_cmd = cfg.U_REF.copy()                 # comando das bombas virtuais
    u_aplicado = cfg.U_REF.copy()            # comando da amostra anterior (entrada do estimador)
    sp, sp_inicial = None, None
    falhas, motivo_fim = 0, "fim normal"
    nk = int(cfg.T_FINAL / cfg.TS)
    t_ini = time.monotonic()

    try:
        for kk in range(nk + 1):
            t = kk * cfg.TS
            evento = ""
            # ---------------------------------------------------------------- leitura
            try:
                bruto = planta.ler()
                falhas = 0
            except Exception as e:
                falhas += 1
                print(f"[t={t:.0f}s] falha de leitura ({falhas}): {e}")
                if falhas >= cfg.MAX_FALHAS_LEITURA:
                    motivo_fim = "ALARME: leituras OPC falhando"
                    raise RuntimeError(motivo_fim)
                time.sleep(0.5)
                continue
            h = conv.niveis_cm(bruto)
            vaz = conv.vazoes_cm3s(bruto)
            q_med = conv.q_virtual_medido(vaz)
            a_med = conv.alpha_medido(vaz)

            # ---------------------------------------------------------------- segurança
            if np.any(h >= cfg.H_ALARME_ALTO):
                motivo_fim = f"ALARME: nível alto {np.round(h, 2)}"
                raise RuntimeError(motivo_fim)
            if np.any(h <= cfg.H_ALARME_BAIXO) or not np.all(np.isfinite(h)):
                motivo_fim = f"ALARME: leitura de nível inválida {np.round(h, 2)}"
                raise RuntimeError(motivo_fim)

            # ---------------------------------------------------------------- estimação
            h_est = np.clip(h, 0.05, cfg.D)
            if ekf is None:                                    # primeira amostra: estado = medida, theta = nominal
                ekf = EKF(h_est)
                posto, nz = ekf.observabilidade(cfg.U_REF)
                print(f"EKF: posto da matriz de observabilidade = {posto} de {nz}"
                      + ("" if posto == nz else "  <-- NÃO OBSERVÁVEL: reveja EKF_PARAMETROS / EKF_MEDIDAS"))
                x_hat, theta_hat = h_est.copy(), ekf.theta_completo()
            else:
                x_hat, theta_hat = ekf.passo(h_est, u_aplicado)
            th_est = theta_hat[[NOMES_THETA.index(p) for p in cfg.EKF_PARAMETROS]]

            # ---------------------------------------------------------------- controle
            t0c = time.perf_counter()
            if t < cfg.T_MANUAL:
                modo = "manual"
                u_cmd = cfg.U_REF.copy()
                info = dict(x_s=ctrl.x_ref, u_s=cfg.U_REF, alcancavel=True, otimo=True, nit=0)
            else:
                modo = "auto"
                if sp_inicial is None:                         # entrada sem salto: segura os níveis atuais
                    sp_inicial = (float(x_hat[2]), float(x_hat[3]))
                    evento = "automatico ligado"
                sp_novo = sp_do_programa(t - cfg.T_MANUAL, sp_inicial)
                sp_novo, do_arquivo = sp_do_arquivo(sp_novo)
                if sp_novo != sp:
                    evento = (evento + " | " if evento else "") + f"sp = {np.round(sp_novo, 2)}" + (" (sp.txt)" if do_arquivo else "")
                sp = sp_novo
                u_cmd, info = ctrl.controle(x_hat, theta_hat, sp, u_cmd)
                if not np.all(np.isfinite(u_cmd)):
                    u_cmd = u_aplicado.copy()
                    evento += " | solução inválida: comando mantido"
                if not info["alcancavel"]:
                    evento += " | sp inalcançável: alvo restrito"
            t_calc = (time.perf_counter() - t0c) * 1e3

            # ---------------------------------------------------------------- escrita
            fis = conv.virtual_para_fisicas(u_cmd)
            cmd = conv.comando(fis)
            planta.escrever(cmd)

            # ---------------------------------------------------------------- registro
            spv = sp if sp is not None else (np.nan, np.nan)
            log.writerow([f"{t:.1f}", modo, *np.round(spv, 3), *np.round(h, 3), *np.round(x_hat, 3),
                          *np.round(th_est, 4), *np.round(q_med, 2), *np.round(u_cmd, 2),
                          *np.round(info["u_s"], 2), *np.round(np.asarray(info["x_s"])[2:4], 3),
                          *[round(vaz[p], 2) for p in BOMBAS], *[round(cmd[p], 2) for p in BOMBAS],
                          *np.round(a_med, 3), int(info["alcancavel"]), int(info["otimo"]), info["nit"],
                          round(t_calc, 1), evento])
            flog.flush()
            if evento or kk % 12 == 0:
                print(f"[t={t:6.0f}s {modo:6s}] h3={h[2]:6.2f} h4={h[3]:6.2f} | sp={np.round(spv, 2)} "
                      f"| q=({u_cmd[0]:6.1f},{u_cmd[1]:6.1f}) | theta^={np.round(th_est, 3)} {evento}")

            # Entrada do EKF = COMANDO das bombas virtuais (não a vazão medida). Assim o erro da curva das bombas
            # também é absorvido pelos parâmetros estimados, e o EKF e o alvo usam a mesma entrada: é essa
            # coerência que faz o alvo calculado com theta^ ser equilíbrio da planta em regime.
            u_aplicado = u_cmd.copy()

            # ---------------------------------------------------------------- tempo
            if cfg.MODO == "simulacao" and not cfg.TEMPO_REAL:
                planta.avancar(cfg.TS)
            else:
                planta.avancar(cfg.TS)
                espera = t_ini + (kk + 1) * cfg.TS / cfg.FATOR_TEMPO - time.monotonic()
                if espera > 0:
                    time.sleep(espera)
                else:
                    print(f"[t={t:.0f}s] atenção: amostra atrasada em {-espera:.2f} s")

        # fim normal: volta para U_REF
        planta.escrever(conv.comando(conv.virtual_para_fisicas(cfg.U_REF)))

    except (KeyboardInterrupt, Exception) as e:
        if isinstance(e, KeyboardInterrupt):
            motivo_fim = "interrompido pelo usuário (Ctrl+C)"
        else:
            motivo_fim = f"ERRO: {type(e).__name__}: {e}"
        print(f"\n*** {motivo_fim}: bombas a ZERO ***")
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception as e2:
            print("!!! não foi possível zerar as bombas pelo OPC:", e2, "-> DESLIGUE NO PAINEL !!!")
    finally:
        flog.close()
        planta.fechar()
        print(f"Encerrado ({motivo_fim}). Log em {cfg.ARQUIVO_LOG}")


if __name__ == "__main__":
    main()
