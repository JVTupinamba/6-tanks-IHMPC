"""
Estimador (EKF), controlador (IHMPC) e laco principal na planta real via OPC DA (v5 — 1 Hz).

Principios operacionais desta versao (v5):
    1. Amostragem direta de segundo em segundo (`TS = 1.0` s):
       - Faz 1 leitura por segundo (`planta.ler()`), sem rajada, sem media aparada,
         sem atraso pos-escrita e sem clip. O proprio EKF filtra o ruido e os picos.
    2. EKF + IHMPC ativos diretamente desde `t = 0.0` s (SEM tempo de aquecimento):
       - Sem etapa previa em malha aberta: o EKF estima estados e integradores de offset
         enquanto o IHMPC ja atua em malha fechada desde o primeiro segundo.
    3. Escolha livre dos tanques controlados via `cfg.TANQUES_CONTROLADOS` (padrao: TK3 e TK4):
       - Matriz C, sensores do EKF, integradores de offset, verificacao de observabilidade e log
         se adaptam automaticamente ao par escolhido.
    4. SEM protecao de transbordamento e SEM parada automatica:
       - O sistema NUNCA para por nivel alto, pico de sensor ou leitura fora da faixa.
       - Quando o nivel estimado (x_hat) de algum tanque vigiado ultrapassar `H_AVISO_ALTO`,
         apenas imprime um aviso no terminal e continua operando normalmente.
       - Se uma leitura falhar ou vier com NaN, o EKF avanca pela previsao do modelo fisico
         e o controle segue rodando sem encerrar o programa.
       - A unica parada antecipada e voluntaria pelo operador (`Ctrl+C`, que zera as bombas).
    5. Bombas boas e bombas quase sem vazao mesmo em 100%:
       - Os limites `u_max` do QP vem diretamente de `CAL_BOMBA` de cada bomba fisica.
    6. Sem identificacao de valvulas (`K_VALV = 33.1` fixo) e sem vazamentos:
       - Os integradores de offset do EKF atuam apenas como termo I do MPC para erro zero.

Uso:
    python controle.py
"""
import csv
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm, solve_discrete_lyapunov
from scipy.optimize import minimize

import config as cfg
from planta import (
    ANCESTRAIS_TANQUE,
    BOMBAS,
    Conversor,
    NOMES_THETA,
    TANQUES,
    THETA_NOMINAL,
    abrir_planta,
    alvo_theta,
    edos_theta,
    estacionario,
    indices_controlados,
    linearizar,
    matriz_saida,
    medidas_ekf,
    mincond,
    nomes_controlados,
    parametros_ekf,
    sensores_aviso_alto,
    zoh,
)


# =============================================================================================
# 1. FILTRO DE KALMAN ESTENDIDO (EKF) COM INTEGRADORES DE OFFSET (d1..d6)
# =============================================================================================
class EKF:
    """
    Estima os 6 niveis [h1..h6] e os integradores de offset configurados em `parametros_ekf()`
    (padrao automatico: `["d<A>", "d<B>"]` dos tanques controlados), mantendo `K_VALV` fixo.

    Tolerante a falhas de leitura: se algum canal de medicao vier NaN em um segundo, faz a
    correcao apenas com os canais validos (ou avanca so pela previsao do modelo fisico).
    """

    def __init__(self, x0, alpha=(cfg.ALPHA1, cfg.ALPHA2), k=cfg.K_VALV):
        self.alpha = alpha
        self.k = np.asarray(k, dtype=float)
        self.nomes_par = parametros_ekf()
        self.idx = [NOMES_THETA.index(p) for p in self.nomes_par]
        self.npar = len(self.idx)
        self.nz = 6 + self.npar
        self.med = medidas_ekf()

        self.Cz = np.zeros((len(self.med), self.nz), dtype=float)
        for linha, idx_tk in enumerate(self.med):
            self.Cz[linha, idx_tk] = 1.0

        def tipo(nome):
            if nome.startswith("f_k"):
                return "f_k"
            if nome.startswith("f_b"):
                return "f_b"
            return "d"

        self.Qw = np.diag(
            [cfg.EKF_Q_H] * 6 + [cfg.EKF_Q_THETA[tipo(p)] for p in self.nomes_par]
        )
        self.Rv = cfg.EKF_R * np.eye(len(self.med), dtype=float)
        self.z = np.concatenate([np.asarray(x0, dtype=float), THETA_NOMINAL[self.idx]])
        self.P = np.diag(
            [cfg.EKF_P0_H] * 6 + [cfg.EKF_P0_THETA[tipo(p)] for p in self.nomes_par]
        )

    def theta_completo(self, z=None):
        """Reconstroi o vetor completo de 14 parametros inserindo os estados auxiliares."""
        z = self.z if z is None else z
        th = THETA_NOMINAL.copy()
        if self.npar > 0:
            th[self.idx] = z[6:]
        if 4 not in self.idx and 2 in self.idx:
            th[4] = th[2]
        if 5 not in self.idx and 3 in self.idx:
            th[5] = th[3]
        return th

    def f_aug(self, z, q):
        """Derivada do estado aumentado: dz/dt = [dh/dt, 0]."""
        dh = edos_theta(z[:6], q, self.alpha, self.k, cfg.D, self.theta_completo(z))
        return np.concatenate([dh, np.zeros(self.npar, dtype=float)])

    def jacobiano(self, z, q, eps=1e-5):
        """Calcula o Jacobiano df_aug/dz por diferencas centrais mantendo h longe dos polos."""
        z_seg = np.asarray(z, dtype=float).copy()
        z_seg[:6] = np.clip(z_seg[:6], 0.5, cfg.D - 0.5)
        J = np.zeros((self.nz, self.nz), dtype=float)
        for j in range(self.nz):
            dz = np.zeros(self.nz, dtype=float)
            dz[j] = eps * max(1.0, abs(z_seg[j]))
            J[:, j] = (self.f_aug(z_seg + dz, q) - self.f_aug(z_seg - dz, q)) / (2.0 * dz[j])
        return J

    def observabilidade(self, q):
        """Verifica o posto de observabilidade do nucleo observavel [ancestrais dos medidos, integradores]."""
        J = self.jacobiano(self.z, q)
        anc = set()
        for idx_m in self.med:
            anc |= ANCESTRAIS_TANQUE[idx_m]
        ativos = sorted(anc) + list(range(6, self.nz))
        J_sub = J[np.ix_(ativos, ativos)]
        Cz_sub = self.Cz[:, ativos]
        Phi = expm(J_sub * cfg.TS)
        O = np.vstack([Cz_sub @ np.linalg.matrix_power(Phi, i) for i in range(len(ativos))])
        return int(np.linalg.matrix_rank(O, tol=1e-9)), len(ativos)

    def passo(self, y_todos, q_ant):
        """
        Executa 1 passo de previsao + correcao do EKF.

        Aceita leituras SEM clip (mesmo que um pico saia da faixa [0, 25] cm) e tolera NaN:
        se algum canal vier NaN, pula apenas a correcao daquele canal sem interromper o filtro.
        """
        # 1) PREVISAO nao linear + propagacao da covariancia
        J = self.jacobiano(self.z, q_ant)
        Phi = expm(J * cfg.TS)
        if not np.all(np.isfinite(Phi)):
            Phi = np.eye(self.nz) + J * cfg.TS
        sol = solve_ivp(
            lambda t, z: self.f_aug(z, q_ant),
            (0.0, cfg.TS),
            self.z,
            method="LSODA",
            rtol=1e-7,
            atol=1e-9,
        )
        self.z = sol.y[:, -1]
        self.P = Phi @ self.P @ Phi.T + self.Qw

        # 2) CORRECAO usando apenas os canais com leitura finita (SEM clip!)
        if y_todos is not None:
            y_full = np.asarray(y_todos, dtype=float)[self.med]
            validos = np.isfinite(y_full)
            if np.any(validos):
                y = y_full[validos]
                Cz_v = self.Cz[validos, :]
                Rv_v = self.Rv[np.ix_(validos, validos)]
                inovacao = y - Cz_v @ self.z
                S = Cz_v @ self.P @ Cz_v.T + Rv_v
                K = np.linalg.solve(S, Cz_v @ self.P).T
                self.z = self.z + K @ inovacao

                # Forma de Joseph (estavel numericamente)
                I_KC = np.eye(self.nz) - K @ Cz_v
                self.P = I_KC @ self.P @ I_KC.T + K @ Rv_v @ K.T
                self.P = 0.5 * (self.P + self.P.T)

        # 3) Travas estritamente numericas no estado interno (mantem sqrt(h) e A(h) validos)
        self.z[:6] = np.clip(self.z[:6], 0.05, cfg.D - 0.05)
        for pos, nome in enumerate(self.nomes_par):
            if nome.startswith("f_k"):
                self.z[6 + pos] = float(np.clip(self.z[6 + pos], cfg.FK_MIN, cfg.FK_MAX))
            elif nome.startswith("d"):
                self.z[6 + pos] = float(
                    np.clip(self.z[6 + pos], cfg.D_INTEGR_MIN, cfg.D_INTEGR_MAX)
                )

        return self.z[:6].copy(), self.theta_completo()


# =============================================================================================
# 2. CONTROLADOR IHMPC (RAWLINGS & MUSKE, 1993)
# =============================================================================================
class IHMPC:
    """
    Controlador preditivo de horizonte infinito com modelo linear fixo, alvo adaptativo
    via integradores de offset e limites exatos [u_min, u_max] das bombas fisicas.
    """

    def __init__(
        self,
        u_min,
        u_max,
        alpha=(cfg.ALPHA1, cfg.ALPHA2),
        k=cfg.K_VALV,
        u_ref=cfg.U_REF,
        idx_ctrl=None,
    ):
        self.alpha = alpha
        self.k = np.asarray(k, dtype=float)
        self.idx_ctrl = indices_controlados() if idx_ctrl is None else list(idx_ctrl)
        self.C = matriz_saida(self.idx_ctrl)
        self.u_min = np.asarray(u_min, dtype=float)
        self.u_max = np.asarray(u_max, dtype=float)
        # Garante que o ponto de linearizacao caiba dentro da capacidade real das bombas
        self.u_ref = np.clip(np.asarray(u_ref, dtype=float), self.u_min, self.u_max)
        self.x_ref = estacionario(self.u_ref, alpha, self.k)
        self.y_ref = self.C @ self.x_ref
        self.m, self.n, self.nu = cfg.M_HORIZONTE, 6, 2

        self.A, self.B = linearizar(self.x_ref, alpha, self.k, cfg.D)
        self.Ad, self.Bu = zoh(self.A, self.B, cfg.TS)
        self.G0 = -self.C @ np.linalg.solve(self.A, self.B)
        if abs(np.linalg.det(self.G0)) < 1e-6 * np.abs(self.G0).max() ** 2:
            raise ValueError(
                "G(0) quase singular para %s: confira TANQUES_CONTROLADOS e alpha1 + alpha2 != 1."
                % ([TANQUES[i] for i in self.idx_ctrl],)
            )

        self.gamma_star, self.Lvec, self.Rvec = mincond(self.G0)
        self.Qy = np.diag(self.Lvec ** 2)
        self.Ru = cfg.RHO * np.diag(1.0 / self.Rvec ** 2)
        Q = self.C.T @ self.Qy @ self.C
        self.P = solve_discrete_lyapunov(self.Ad.T, Q)

        n, nu, m = self.n, self.nu, self.m
        Phi = np.vstack([np.linalg.matrix_power(self.Ad, j) for j in range(1, m + 1)])
        Gam = np.zeros((m * n, m * nu), dtype=float)
        for j in range(1, m + 1):
            for i in range(j):
                Gam[(j - 1) * n:j * n, i * nu:(i + 1) * nu] = (
                    np.linalg.matrix_power(self.Ad, j - 1 - i) @ self.Bu
                )
        Qbar = np.kron(np.eye(m), Q)
        Qbar[-n:, -n:] = self.P
        self.H = 2.0 * (Gam.T @ Qbar @ Gam + np.kron(np.eye(m), self.Ru))
        self.H = 0.5 * (self.H + self.H.T)
        self.F = 2.0 * Gam.T @ Qbar @ Phi
        self.U_guess = np.zeros(m * nu, dtype=float)

    def alvo(self, sp, theta):
        return alvo_theta(
            sp, self.alpha, self.k, theta, self.u_min, self.u_max, idx_ctrl=self.idx_ctrl
        )

    def controle(self, x_hat, theta_hat, sp, u_ant):
        x_s, u_s, alcancavel = self.alvo(sp, theta_hat)
        x0 = x_hat - x_s
        f = self.F @ x0

        lb = np.tile(self.u_min - u_s, self.m)
        ub = np.tile(self.u_max - u_s, self.m)
        lb[:2] = np.maximum(lb[:2], u_ant - cfg.DU_MAX - u_s)
        ub[:2] = np.minimum(ub[:2], u_ant + cfg.DU_MAX - u_s)
        lb[:2] = np.minimum(lb[:2], ub[:2])

        guess = np.clip(self.U_guess, lb, ub)
        res = minimize(
            lambda U: 0.5 * U @ self.H @ U + f @ U,
            guess,
            jac=lambda U: self.H @ U + f,
            method="L-BFGS-B",
            bounds=list(zip(lb, ub)),
            options=dict(maxiter=500, ftol=1e-12, gtol=1e-8),
        )
        U = res.x
        self.U_guess = np.concatenate([U[2:], U[-2:]])
        u = np.clip(u_s + U[:2], self.u_min, self.u_max)
        info = dict(
            x_s=x_s,
            u_s=u_s,
            alcancavel=alcancavel,
            otimo=bool(res.success),
            nit=int(res.nit),
            J=float(0.5 * U @ self.H @ U + f @ U),
        )
        return u, info


# =============================================================================================
# 3. FUNCOES AUXILIARES DE SET-POINT E AVISO DE NIVEL ALTO (APENAS PRINT!)
# =============================================================================================
def sp_do_programa(t, sp_inicial):
    """Retorna o set-point (sp_a, sp_b) programado em `cfg.SP_PROGRAMA` para o instante `t` [s]."""
    sp = sp_inicial
    for t0, ha, hb in cfg.SP_PROGRAMA:
        if t >= t0 and ha is not None and hb is not None:
            sp = (float(ha), float(hb))
    return sp


def sp_do_arquivo(sp_atual):
    """Le set-point ao vivo de `cfg.SP_ARQUIVO` (ex.: `sp.txt` com `13.5 15.0`)."""
    try:
        with open(cfg.SP_ARQUIVO, "r", encoding="utf-8") as f:
            vals = [float(s.replace(",", ".")) for s in f.read().split()[:2]]
        if len(vals) == 2 and 0.5 < vals[0] < cfg.D - 0.5 and 0.5 < vals[1] < cfg.D - 0.5:
            return (vals[0], vals[1]), True
    except (FileNotFoundError, ValueError, OSError):
        pass
    return sp_atual, False


def checar_aviso_nivel_alto(t, x_hat):
    """
    Verifica se o nivel estimado (x_hat) de algum tanque vigiado passou de `cfg.H_AVISO_ALTO`.

    REGRA ABSOLUTA: apenas imprime um aviso no terminal e devolve texto para o log.
    NUNCA para o sistema e NUNCA zera ou reduz as bombas!
    """
    altos = [
        "%s=%.2f cm" % (TANQUES[i], x_hat[i])
        for i in sensores_aviso_alto()
        if x_hat[i] >= cfg.H_AVISO_ALTO
    ]
    if altos:
        msg = "AVISO NIVEL ALTO (>= %.1f cm): %s" % (cfg.H_AVISO_ALTO, ", ".join(altos))
        print("[t=%5.0fs] *** %s (apenas aviso - sistema segue operando) ***" % (t, msg))
        return msg
    return ""


# =============================================================================================
# 4. LACO PRINCIPAL DE EXECUCAO NA PLANTA REAL (IHMPC + EKF DESDE t = 0.0 s EM 1 Hz)
# =============================================================================================
def main():
    idx_ctrl = indices_controlados()
    i_a, i_b = idx_ctrl
    tk_a, tk_b = nomes_controlados()
    num_a, num_b = i_a + 1, i_b + 1
    med_ekf = medidas_ekf()
    par_ekf = parametros_ekf()

    conv = Conversor()
    u_min, u_max = conv.limites_virtuais()
    diag = conv.diagnostico_bombas()

    # Garante que o ponto de linearizacao (U_REF) caiba na capacidade real das bombas fracas
    u_ref_efetivo = np.asarray(cfg.U_REF, dtype=float).copy()
    if np.any(u_ref_efetivo > u_max):
        print("AVISO: U_REF %s excede o teto real das bombas %s -> ponto de linearizacao ajustado para 85%% do teto."
              % (np.round(u_ref_efetivo, 1).tolist(), np.round(u_max, 1).tolist()))
        u_ref_efetivo = np.minimum(u_ref_efetivo, 0.85 * u_max)

    ctrl = IHMPC(u_min, u_max, u_ref=u_ref_efetivo, idx_ctrl=idx_ctrl)

    print("=== IHMPC 6 Tanques (Versao KISS v5 — Planta Real OPC DA / 1.0 s) ===")
    print("Servidor OPC: %s (%s) | Controlados: %s | alpha=(%.2f, %.2f) | TS=%.1f s"
          % (cfg.OPC_SERVER, cfg.OPC_HOST or "local", [tk_a, tk_b], cfg.ALPHA1, cfg.ALPHA2, cfg.TS))
    print("Capacidade real das 4 bombas (CAL_BOMBA em 100%%): %s cm3/s"
          % {p: round(v, 1) for p, v in diag["q_max_fisicas"].items()})
    print("Limites bombas virtuais: q1 <= %.1f (gargalo: %s) | q2 <= %.1f (gargalo: %s) cm3/s"
          % (u_max[0], diag["gargalo_q1"], u_max[1], diag["gargalo_q2"]))
    print("Niveis maximos nominais alcancaveis com essas bombas: %s <= %.1f cm | %s <= %.1f cm"
          % (tk_a, diag["h_max_nominal"][i_a], tk_b, diag["h_max_nominal"][i_b]))
    print("Modo de operacao: IHMPC + EKF ativos desde t = 0.0 s (sem aquecimento previo)")
    print("EKF: medidas=%s | integradores=%s | sigma_R=%.2f cm | K_VALV fixo=%.1f"
          % ([TANQUES[i] for i in med_ekf], par_ekf,
             np.sqrt(cfg.EKF_R), float(cfg.K_VALV[i_a])))
    print("Protecao de transbordamento: DESATIVADA | Aviso nivel alto (>= %.1f cm): APENAS PRINT"
          % cfg.H_AVISO_ALTO)

    if os.path.exists(cfg.SP_ARQUIVO):
        os.remove(cfg.SP_ARQUIVO)

    planta = abrir_planta()

    ekf = EKF(ctrl.x_ref.copy())
    posto, dim = ekf.observabilidade(u_ref_efetivo)
    aviso_obs = "" if posto == dim else "  <-- ATENCAO: NAO OBSERVAVEL!"
    print("EKF: posto de observabilidade do nucleo = %d de %d%s" % (posto, dim, aviso_obs))

    cabecalho = (
        ["t", "modo", "sp_h%d" % num_a, "sp_h%d" % num_b]
        + ["h%d" % (i + 1) for i in range(6)]
        + ["hhat%d" % (i + 1) for i in range(6)]
        + ["est_%s" % p for p in par_ekf]
        + ["q1_med", "q2_med", "q1_cmd", "q2_cmd", "q1_s", "q2_s", "xs_h%d" % num_a, "xs_h%d" % num_b]
        + ["F_%s" % p for p in BOMBAS]
        + ["cmd_%s" % p for p in BOMBAS]
        + ["alpha1_med", "alpha2_med", "alcancavel", "otimo", "nit", "t_calc_ms", "evento"]
    )
    flog = open(cfg.ARQUIVO_LOG, "w", newline="", encoding="utf-8")
    log = csv.writer(flog, delimiter=";")
    log.writerow(cabecalho)

    u_cmd = u_min.copy()
    u_aplicado = u_min.copy()
    sp, sp_inicial = None, None
    motivo_fim = "fim normal"
    nk = int(round(cfg.T_FINAL / cfg.TS))
    passo_print = max(1, int(round(10.0 / cfg.TS)))

    t_inicio = time.monotonic()

    try:
        for kk in range(nk + 1):
            t = kk * cfg.TS
            evento = ""

            # ------------------------------------------------------------------ 1. LEITURA DIRETA (1 s)
            # Mesmo se o OPC falhar num segundo, NAO interrompe o controle: avanca so com o modelo!
            leitura_ok = True
            try:
                bruto = planta.ler()
            except Exception as exc:
                leitura_ok = False
                evento = "aviso falha leitura OPC (seguindo com previsao EKF)"
                print("[t=%5.0fs] AVISO leitura OPC (%s) - seguindo com previsao do modelo" % (t, exc))
                h_med = np.full(6, np.nan)
                vaz = {p: np.nan for p in BOMBAS}
                q_med = np.full(2, np.nan)
                a_med = np.full(2, np.nan)

            if leitura_ok:
                h_med = conv.niveis_cm(bruto)
                vaz = conv.vazoes_cm3s(bruto)
                q_med = conv.q_virtual_medido(vaz)
                a_med = conv.alpha_medido(vaz)

            # ------------------------------------------------------------------ 2. ESTIMACAO (EKF)
            if kk == 0:
                x_hat = ekf.z[:6].copy()
                for idx_m in med_ekf:
                    if np.isfinite(h_med[idx_m]) and (1.0 <= h_med[idx_m] <= cfg.D - 1.0):
                        ekf.z[idx_m] = h_med[idx_m]
                        x_hat[idx_m] = h_med[idx_m]
                theta_hat = ekf.theta_completo()
                if leitura_ok and np.all(np.isfinite(q_med)):
                    u_cmd = np.clip(q_med, u_min, u_max)
                    u_aplicado = u_cmd.copy()
            else:
                x_hat, theta_hat = ekf.passo(h_med if leitura_ok else None, u_aplicado)

            th_est = (
                theta_hat[[NOMES_THETA.index(p) for p in par_ekf]]
                if par_ekf
                else np.array([], dtype=float)
            )

            # ------------------------------------------------------------------ 3. AVISO NIVEL ALTO
            # APENAS PRINT! Nunca para o sistema nem altera as bombas.
            aviso_alto = checar_aviso_nivel_alto(t, x_hat)
            if aviso_alto:
                evento = (evento + " | " if evento else "") + aviso_alto

            # ------------------------------------------------------------------ 4. CONTROLE IHMPC
            t0c = time.perf_counter()
            modo = "ihmpc"
            if sp_inicial is None:
                sp_inicial = (float(x_hat[i_a]), float(x_hat[i_b]))
                evento = (evento + " | " if evento else "") + "IHMPC + EKF iniciados (malha fechada)"
            sp_novo = sp_do_programa(t, sp_inicial)
            sp_novo, veio_arquivo = sp_do_arquivo(sp_novo)
            if sp_novo != sp:
                tag_sp = " (sp.txt)" if veio_arquivo else ""
                evento = (evento + " | " if evento else "") + "sp=%s%s" % (
                    np.round(sp_novo, 2).tolist(), tag_sp
                )
            sp = sp_novo
            u_cmd, info = ctrl.controle(x_hat, theta_hat, sp, u_cmd)
            if not np.all(np.isfinite(u_cmd)):
                u_cmd = u_aplicado.copy()
                evento = (evento + " | " if evento else "") + "solucao invalida: comando mantido"
            if not info["alcancavel"]:
                evento = (evento + " | " if evento else "") + "sp no limite das bombas"
            t_calc_ms = (time.perf_counter() - t0c) * 1e3

            # ------------------------------------------------------------------ 5. ESCRITA NAS BOMBAS
            fis = conv.virtual_para_fisicas(u_cmd)
            cmd = conv.comando(fis)
            try:
                planta.escrever(cmd)
                u_aplicado = u_cmd.copy()
            except Exception as exc:
                print("[t=%5.0fs] AVISO escrita OPC (%s) - mantendo ciclo" % (t, exc))

            # ------------------------------------------------------------------ 6. LOG E TERMINAL
            spv = sp if sp is not None else (np.nan, np.nan)
            xs_ctrl = np.asarray(info["x_s"])[idx_ctrl]
            log.writerow(
                ["%.1f" % t, modo, *np.round(spv, 3),
                 *np.round(h_med, 3),
                 *np.round(x_hat, 3),
                 *np.round(th_est, 4),
                 *np.round(q_med, 2), *np.round(u_cmd, 2),
                 *np.round(info["u_s"], 2), *np.round(xs_ctrl, 3),
                 *[round(vaz[p], 2) for p in BOMBAS],
                 *[round(cmd[p], 2) for p in BOMBAS],
                 *np.round(a_med, 3), int(info["alcancavel"]), int(info["otimo"]),
                 info["nit"], round(t_calc_ms, 1), evento]
            )
            flog.flush()

            if evento or kk % passo_print == 0:
                print(
                    "[t=%5.0fs %-5s] hhat(%s,%s)=(%5.2f,%5.2f) | lido=(%6.1f,%6.1f) | sp=%s "
                    "| q=(%5.1f,%5.1f) | a_med=(%.2f,%.2f) | cmd%%=(P1:%4.0f PA:%4.0f P2:%4.0f PB:%4.0f) | d=%s %s"
                    % (t, modo, tk_a, tk_b, x_hat[i_a], x_hat[i_b], h_med[i_a], h_med[i_b],
                       np.round(spv, 2).tolist(), u_cmd[0], u_cmd[1],
                       a_med[0], a_med[1],
                       cmd["P1"], cmd["PA"], cmd["P2"], cmd["PB"],
                       np.round(th_est, 2).tolist(), evento)
                )

            # ------------------------------------------------------------------ 7. SINCRONIA EM TEMPO REAL (1 s)
            if kk < nk:
                alvo_prox = t_inicio + (kk + 1) * cfg.TS
                espera = alvo_prox - time.monotonic()
                if espera > 0.0:
                    time.sleep(espera)
                else:
                    print("[t=%5.0fs] atencao: ciclo atrasado em %.2f s" % (t, -espera))

        # Fim normal: retorna suavemente para a vazao de referencia
        planta.escrever(conv.comando(conv.virtual_para_fisicas(u_ref_efetivo)))

    except KeyboardInterrupt:
        motivo_fim = "interrompido pelo usuario (Ctrl+C)"
        print("
*** %s -> ZERANDO AS 4 BOMBAS ***" % motivo_fim)
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception as exc2:
            print("!!! FALHA AO ZERAR BOMBAS PELO OPC (%s) -> DESLIGUE NO PAINEL !!!" % exc2)
    finally:
        flog.close()
        planta.fechar()
        print("Encerrado (%s). Log salvo em: %s" % (motivo_fim, cfg.ARQUIVO_LOG))


if __name__ == "__main__":
    main()
